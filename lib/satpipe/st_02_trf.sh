# st_02_trf.sh - stage 02_trf (run.py:344-410): TRF per scaffold in parallel, scaffolds above
# finalisation.large_scaffold_bp left to 02b; given TRF outputs (inputs.trf_dat) linked in.
. "$SATPIPE_LIB/st_common_wp6.sh"

plan_02_trf() {                                                                # run.py:405-410
    local -a k=()
    local c
    if [ "$(cfg_type inputs/trf_dat 2>/dev/null)" = map ]; then
        mapfile -t k < <(cfg_keys inputs/trf_dat)
        for c in "${k[@]}"; do emit_inputs "$(cfg "inputs/trf_dat/$c")"; done
    fi
    mapfile -t k < <(cfg_keys genomes)
    for c in "${k[@]}"; do emit_inputs "$(cfg "genomes/$c").fai"; done
    genome_files
    cfg_subtree discovery/trf trf
    cfg_subtree finalisation/large_scaffold_bp large                           # int(...) of an int field
    cfg_subtree genomes genomes
    if [ "$(cfg discovery/large_scaffolds)" = chunked ]; then                 # only then, so a default run's plan is unchanged
        cfg_subtree discovery/large_scaffolds large_scaffolds
        cfg_subtree finalisation/chunk_bp chunk_bp
        cfg_subtree finalisation/overlap_bp overlap_bp
        cfg_subtree finalisation/trf_timeout trf_timeout
        cfg_subtree finalisation/min_piece_bp min_piece_bp
    fi
}

# _02_chunked_part <code> <genome> <scaffold> <part>: discovery.large_scaffolds = chunked. TRF of one large scaffold in
# overlapping chunks (run_chunked.sh: timeout + bisection, pieces TRF cannot finish -> unscanned.tsv), work files in
# trf_chunked/<code>/<scaffold>/; its calls (scaffold coordinates) are written to <part> as a plain TRF -h block:
# "Sequence:" line + the first 15 fields of each row (run_chunked.sh runs TRF with -ngs, which appends flank fields).
_02_chunked_part() {
    local code=$1 genome=$2 scf=$3 part=$4 d n
    d=$(ctx_d trf_chunked "$code" "$scf")   # outside trf/: Step 3 reads every *.dat under trf/ recursively
    sh_run 02_trf "" log_name="02_trf_chunked_${code}_$scf" \
        CHUNK_BP="$(cfg finalisation/chunk_bp)" OVERLAP_BP="$(cfg finalisation/overlap_bp)" TRF_PARAMS="$(cfg discovery/trf)" \
        TRF_TIMEOUT="$(cfg finalisation/trf_timeout)" MIN_PIECE_BP="$(cfg finalisation/min_piece_bp)" JOBS="$(cfg expansion/jobs)" -- \
        bash "$SCRIPTS/06_catalogue_finalize/85mb_recovery/run_chunked.sh" "$genome" "$scf" "$d"
    [ -f "$d/trf_chunked.done" ] || stage_die "02_trf $code: chunked TRF of $scf did not finish (see $d)"
    S=$scf P="$(cfg discovery/trf)" "$GAWK" 'BEGIN { printf "Sequence: %s\n\n\n\nParameters: %s\n\n\n", ENVIRON["S"], ENVIRON["P"] }
        $1 ~ /^[0-9]+$/ && $2 ~ /^[0-9]+$/ {
            if (NF < 15) { print "02_trf: row with " NF " fields in " FILENAME > "/dev/stderr"; exit 3 }
            o = $1; for (i = 2; i <= 15; i++) o = o " " $i; print o }' "$d/scaf.trf.dedup.dat" > "$part" \
        || stage_die "02_trf $code: cannot convert $d/scaf.trf.dedup.dat"
    if [ -s "$d/unscanned.tsv" ]; then
        n=$(wp6_read_tsv "$d/unscanned.tsv" 3 | "$GAWK" 'END { print NR }')
        wp6_manifest_extend unscanned "$(wp6_read_tsv "$d/unscanned.tsv" 3 | C=$code S=$scf "$GAWK" -f "$PYJSON" -F '\t' -e '
            { o = o (NR > 1 ? ", " : "") sprintf("{\"code\": %s, \"scaffold\": %s, \"piece\": %s, \"start\": %d, \"end\": %d, \"note\": %s}",
                  json_str(ENVIRON["C"]), json_str(ENVIRON["S"]), json_str($1), $2, $3, json_str(NF > 4 ? $5 : "")) }
            END { printf "[%s]", o }')"
        say "  $code $scf: $n piece(s) TRF could not finish (listed in $d/unscanned.tsv)"
    fi
    say "  $code $scf: chunked TRF, $("$GAWK" '/^[0-9]/ { n++ } END { print n + 0 }' "$part") calls"
}

st_02_trf() {
    local trf_dir trfp thr jobs code genome dat split f b n rc cmd big msg
    local -a outs=() dats=() failed=()
    local -A given=() isg=()
    trf_dir=$(ctx_d trf)
    trfp=$(cfg discovery/trf)
    thr=$(cfg finalisation/large_scaffold_bp)
    jobs=$(cfg expansion/jobs)
    local chunked=0 chdone=$RUN_TMP/wp6_chunked_scaffolds suf scf
    [ "$(cfg discovery/large_scaffolds)" = chunked ] && chunked=1
    : > "$chdone"
    suf=".$(printf '%s' "$trfp" | tr ' ' '.').dat"
    wp6_codes
    if [ "$(cfg_type inputs/trf_dat 2>/dev/null)" = map ]; then
        local -a gk=()
        mapfile -t gk < <(cfg_keys inputs/trf_dat)
        for code in "${gk[@]}"; do given[$code]=$(cfg "inputs/trf_dat/$code"); done
    fi
    for code in "${WP6_CODES[@]}"; do isg[$code]=1; done
    # stale .dat of a genome no longer in the config (run.py:355-358), in os.listdir (= readdir, find) order like Python
    local old
    mapfile -d '' -t dats < <(find "$trf_dir" -mindepth 1 -maxdepth 1 -name '*.dat' -print0)
    for f in "${dats[@]}"; do
        b=${f##*/}; b=${b%.dat}
        if [ -z "$b" ] || [ -z "${isg[$b]:-}" ]; then
            rm -f -- "$f" || stage_die "cannot remove $f"
            say "  removed ${f##*/}: not a genome of this config"
        fi
    done
    big=$RUN_TMP/wp6_big_scaffolds
    : > "$big"
    for code in "${WP6_CODES[@]}"; do
        genome=$(cfg "genomes/$code")
        dat=$trf_dir/$code.dat
        # scaffolds longer than the threshold, from the .fai (run.py:349-352, 361-364)
        C=$code T=$thr "$GAWK" -F '\t' '{ if ($2 + 0 > ENVIRON["T"] + 0) printf "%s\t%s\t%d\n", ENVIRON["C"], $1, $2 }' "$genome.fai" >> "$big" \
            || stage_die "[Errno 2] No such file or directory: '$genome.fai'"
        if [ -n "${given[$code]+x}" ]; then                                    # run.py:365-371
            rm -f -- "$dat" || stage_die "cannot remove $dat"
            ln -s -- "$(F=${given[$code]} CWD=$(pwd -P) "$GAWK" -f "$SATPIPE_LIB/normpath.awk" -e 'BEGIN { printf "%s", py_abspath(ENVIRON["F"], ENVIRON["CWD"]) }')" "$dat" \
                || stage_die "cannot link $dat"
            say "  $code: using given TRF output ${given[$code]}"
            outs+=("$dat")
            continue
        fi
        split=$(ctx_d trf "$code.split")
        # split the genome per scaffold, large ones skipped; Python's text mode reads CRLF as LF (run.py:374-392)
        # jobs.txt = scaffolds TRF scans whole; order.txt = parts concatenated into the .dat, in genome order (the same
        # list unless discovery.large_scaffolds = chunked, which adds the large scaffolds at their place)
        n=$(C=$code BIG=$big D=$split CH=$chunked "$GAWK" '
            BEGIN { RS = "\n"; while ((getline l < ENVIRON["BIG"]) > 0) { split(l, p, "\t"); if (p[1] == ENVIRON["C"]) L[p[2]] = 1 }
                    close(ENVIRON["BIG"]); out = ""; nn = 0; no = 0 }
            /^>/ {
                h = substr($0, 2); sub(/^[ \t\n\r\f\v\034-\037]+/, "", h)
                if (h == "") { print "IndexError: list index out of range" > "/dev/stderr"; exit 3 }
                match(h, /[ \t\n\r\f\v\034-\037]/); name = RSTART ? substr(h, 1, RSTART - 1) : h
                skip = (name in L)
                if (out != "") close(out)
                out = ""
                if (!skip) { N[++nn] = name; O[++no] = name; out = ENVIRON["D"] "/" name ".fa"; printf ">%s\n", name > out }
                else if (ENVIRON["CH"] == "1") O[++no] = name
                next
            }
            out != "" { if (sub(/\r$/, "")) printf "%s\n", $0 > out; else printf "%s%s", $0, RT > out }
            END { if (out != "") close(out); j = ENVIRON["D"] "/jobs.txt"; printf "" > j
                  for (i = 1; i <= nn; i++) print N[i] ".fa" > j
                  close(j); j = ENVIRON["D"] "/order.txt"; printf "" > j
                  for (i = 1; i <= no; i++) print O[i] ".fa" > j
                  close(j); print nn }' "$genome") || stage_die "02_trf $code: cannot split $genome"
        # run.py:383-386: the identical parallel command string
        cmd=$(printf 'cat jobs.txt | %s --jobs %d "%s {} %s -h > /dev/null 2> {}.err; rc=\\$?; if [ \\$rc -ge 125 ]; then echo \\$rc > {}.failed; fi; exit 0"' \
              "$(tool parallel)" "$jobs" "$(tool trf)" "$trfp")
        sh_run 02_trf "$split" log_name="02_trf_$code" -- bash -c "$cmd"
        # crashed TRF runs (run.py:387-390), names sorted as Python strings
        old=$(shopt -p nullglob dotglob || true)
        shopt -s nullglob dotglob
        failed=("$split"/*.fa.failed)
        eval "$old"
        if [ ${#failed[@]} -gt 0 ]; then
            msg=$(for f in "${failed[@]}"; do b=${f##*/}; printf '%s\0' "${b%.fa.failed}"; done | "$GAWK" -f "$PYJSON" -e '
                BEGIN { RS = "\0" } { S[$0] = 1; n++ }
                END { PROCINFO["sorted_in"] = "@ind_str_asc"; for (k in S) if (++i <= 5) o = o (i > 1 ? ", " : "") py_repr_str(k)
                      printf "%d scaffolds (exit >= 125), e.g. [%s]", n, o }')
            stage_die "02_trf $code: TRF crashed on $msg; see $split/<scaffold>.fa.err"
        fi
        if [ $chunked = 1 ]; then                                              # large scaffolds of this genome, chunked
            local -a bigrows=()
            mapfile -t bigrows < "$big"                 # not a stdin loop: the TRF commands inside must not read it
            for f in "${bigrows[@]}"; do
                IFS=$'\t' read -r b scf _ <<< "$f"
                [ "$b" = "$code" ] || continue
                _02_chunked_part "$code" "$genome" "$scf" "$split/$scf.fa$suf"
                printf '%s\t%s\n' "$code" "$scf" >> "$chdone"
            done
        fi
        # concatenate the parts in genome order (order.txt; = jobs.txt unless chunked); missing parts fail the stage
        # after the others are written (run.py:391-401)
        rc=0
        msg=$(D=$split SUF=".$(printf '%s' "$trfp" | tr ' ' '.').dat" OUT=$dat "$GAWK" -f "$PYJSON" -e '
            BEGIN { RS = "\n"; out = ENVIRON["OUT"]; printf "" > out; j = ENVIRON["D"] "/order.txt"; nm = 0
                    while ((getline l < j) > 0) {
                        part = ENVIRON["D"] "/" l ENVIRON["SUF"]
                        r = (getline x < part)
                        if (r < 0) { if (++nm <= 5) ms = ms (nm > 1 ? ", " : "") py_repr_str(substr(l, 1, length(l) - 3)); continue }
                        while (r > 0) { if (sub(/\r$/, "", x)) printf "%s\n", x > out; else printf "%s%s", x, RT > out; r = (getline x < part) }
                        close(part)
                    }
                    close(out)
                    if (nm) { printf "%d scaffolds, e.g. [%s]", nm, ms; exit 3 } }') || rc=$?
        if [ $rc -ne 0 ]; then stage_die "02_trf $code: TRF produced no output for $msg"; fi
        rm -rf -- "$split" || true
        say "  $code: TRF on $n scaffolds -> $dat"
        outs+=("$dat")
    done
    {   if [ $chunked = 1 ]; then   # the ones stage 02 scanned itself are in trf/<code>.dat; left: genomes with a given TRF output
            printf '# scaffolds longer than finalisation.large_scaffold_bp=%d: chunked by stage 02 (discovery.large_scaffolds = chunked) into trf/<code>.dat; rows here = left to stage 02b (given TRF output)\n' "$thr"
            "$GAWK" -F '\t' 'ARGIND == 1 { D[$1 "\t" $2] = 1; next } !(($1 "\t" $2) in D)' "$chdone" "$big"
        else
            printf '# scaffolds longer than finalisation.large_scaffold_bp=%d; scanned in chunks by stage 02b\n' "$thr"
            cat -- "$big"
        fi
    } > "$trf_dir/large_scaffolds.tsv"
    emit_outputs "${outs[@]}" "$trf_dir/large_scaffolds.tsv"
}
