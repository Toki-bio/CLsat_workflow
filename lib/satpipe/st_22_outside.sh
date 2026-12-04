# st_22_outside.sh - stage 22_outside: copies of a family OUTSIDE the cataloged arrays (design: docs/stage22_outside_design.md).
# Contract: lib/satpipe/stages.sh header. New in the bash driver (no run.py counterpart). Off unless outside.enabled.
#
# Steps (scripts in satpipe/stages/08_outside/):
#   q        outside_queries.sh   doubled family consensuses + outside.control_shuffles dinucleotide-shuffled controls
#   search   outside_search.sh    per genome: catalogue loci (regions/locus_master.tsv) masked, `sear -m -k` per query
#   copies   outside_copies.sh    hits merged per set, clusters rescored with ssearch36 -z 3 (sub-subfamilies / shuffles)
#   classify outside_classify.sh  kept (>= outside.min_bits, above every control) -> hapdup_array / array_part / near /
#                                 dispersed; array_part = gap <= expansion.step_mono monomers of the copy's family
# Outputs in $RUN/outside/: q/, search/, copies/clusters_all.tsv, copies/control_counts.tsv, removed.bed, copies.tsv

# shellcheck source=subx.sh
. "$SATPIPE_LIB/subx.sh"

plan_22_outside() {
    emit_inputs "$RUN/tables/families.tsv" "$RUN/tables/genomes.tsv" "$RUN/regions/locus_master.tsv"
    genome_files
    subx_inputs
    cfg_subtree outside outside
    cfg_subtree expansion/step_mono step_mono
}

st_22_outside() {
    local out tables=$RUN/tables code g n f R=$RUN/regions
    if [ "$(cfg outside/enabled)" != True ]; then
        say '  outside.enabled is false: no search outside the catalogue'
        return 0
    fi
    out=$(ctx_d outside)
    # a rerun starts clean: outputs of an earlier run are named by its copy ids and would be read as this run's
    # (kept: search/, which resumes finished queries, and the BLAST databases)
    rm -rf -- "$out"/{q,copies,scan,strand,ortho,trace,junction_reads,readcheck,views}
    rm -f -- "$out"/*.tsv "$out"/*.bed "$out"/outside.json "$out"/strand.json "$out"/readcheck_ids.txt
    _py_need_file "$tables/families.tsv"; _py_need_file "$tables/genomes.tsv"; _py_need_file "$R/locus_master.tsv"
    subx_dir
    [ -n "$SUBX" ] || stage_die "22_outside: outside.enabled needs subfamily.consensuses (copies are scored against the sub-subfamily consensuses)"
    sh_run 22_outside "" log_name=queries SHUFFLES="$(cfg outside/control_shuffles)" SEED="$(cfg outside/seed)" -- \
        bash "$SCRIPTS/08_outside/outside_queries.sh" "$tables/families.tsv" "$out/q"
    while IFS=$'\t' read -r code g; do
        [ -n "$code" ] && [ "${code:0:1}" != "#" ] || continue
        sh_run 22_outside "" log_name="search_$code" SEAR="$(tool sear)" SEAR_ARGS="$(cfg outside/sear_args)" -- \
            bash "$SCRIPTS/08_outside/outside_search.sh" "$code" "$g" "$R/locus_master.tsv" "$out/q" "$out/search"
    done < "$tables/genomes.tsv"
    # genome-wide TRF calls of the run (stage 02 and the large-scaffold scan of 02b), for the trf_* columns
    : > "$out/trf_list.tsv"
    while IFS=$'\t' read -r code g; do
        [ -n "$code" ] && [ "${code:0:1}" != "#" ] || continue
        [ -f "$RUN/trf/$code.dat" ] && printf '%s\t%s\n' "$code" "$RUN/trf/$code.dat" >> "$out/trf_list.tsv"
        for f in "$RUN/large/$code"/*/scaf.trf.dedup.dat; do
            [ -f "$f" ] && printf '%s\t%s\n' "$code" "$f" >> "$out/trf_list.tsv"
        done
    done < "$tables/genomes.tsv"
    sh_run 22_outside "" log_name=copies SHUFFLES="$(cfg outside/control_shuffles)" MERGE_GAP="$(cfg outside/merge_gap)" \
        THREADS="$(cfg outside/threads)" -- bash "$SCRIPTS/08_outside/outside_copies.sh" "$tables/genomes.tsv" \
        "$tables/families.tsv" "$SUBX" "$out/search" "$out/q" "$out/trf_list.tsv" "$out/copies"
    # loci removed by the haplotype-duplicate rule of stage 16 (searched unmasked, so found again as copies)
    : > "$out/removed.bed"
    if [ -f "$R/hapdup.tsv" ] && [ -f "$R/locus_master.prehapdup.tsv" ]; then
        "$GAWK" -F'\t' -v OFS='\t' 'FNR == NR { if ($10 == "REMOVED") rm[$1] = 1; next }
            ($1 in rm) { print $2, $3, $4, $1, $5 }' "$R/hapdup.tsv" "$R/locus_master.prehapdup.tsv" \
            | LC_ALL=C sort -k1,1 -k2,2n > "$out/removed.bed"
    fi
    # threshold: fixed outside.min_bits when set, else the self-test (outside.control_rarity) -> outside/threshold.tsv
    local minb=""
    case $(cfg_type outside/min_bits 2>/dev/null) in int|float) minb=$(cfg outside/min_bits) ;; esac
    sh_run 22_outside "" log_name=classify GENOMES="$tables/genomes.tsv" MIN_BITS="$minb" RARITY="$(cfg outside/control_rarity)" BORDER="$(cfg outside/borderline_bits)" \
        TAIL_MONO="$(cfg expansion/step_mono)" NEAR_BP="$(cfg outside/near_bp)" -- bash "$SCRIPTS/08_outside/outside_classify.sh" \
        "$out/copies/clusters_all.tsv" "$out/removed.bed" "$out/copies.tsv"
    manifest_set outside_threshold "$("$GAWK" -F'\t' '$1 == "threshold" { print $2 }' "$out/threshold.tsv")"
    n=$(( $(wc -l < "$out/copies.tsv") - 1 ))
    manifest_set outside_copies "$n"
    say "  copies outside the catalogue above the control threshold: $n"
    # c. viewer tracks of the copies (classes array_part, near, dispersed): the stage-20 candidate scans, unchanged
    # (locus +- flank windows per family, +-5 kb flank track, sub-subfamily by the bin call) -> outside/scan/
    "$GAWK" -F'\t' -v OFS='\t' 'NR > 1 && $NF != "hapdup_array" { print $1, $3, $4, $5 + 1, $6 }' "$out/copies.tsv" > "$out/scan_in.tsv"
    if [ -s "$out/scan_in.tsv" ]; then
        mkdir -p -- "$out/scan"
        sh_run 22_outside "" log_name=scan -- python3 "$SCRIPTS/07_post_catalogue/candidate_scan.py" "$out/scan_in.tsv" \
            "$tables/genomes.tsv" "$tables/families.tsv" "$out/scan" --flank "$(cfg orthology/flank_bp)" --win-mono 1 --cover-end
        sh_run 22_outside "" log_name=scan_flank -- python3 "$SCRIPTS/07_post_catalogue/candidate_flank5k.py" "$out/scan" \
            "$tables/genomes.tsv" "$tables/families.tsv" --sat-bits "$(cfg expansion/min_bits)" --win-mono 1
        # family / sub-subfamily call from the stage's whole-copy rescoring (scan windows are one monomer: a longer copy is scored in parts)
        sh_run 22_outside "" log_name=scan_call -- python3 "$SCRIPTS/08_outside/outside_call.py" "$out/scan" "$out/copies" \
            "$tables/families.tsv" --confident-delta "$(_p8_confident_delta)" --ids "$out/copy_ids.tsv"
        # class of each copy, for the viewer flag (OUTSIDE_ARRAY_PART / OUTSIDE_NEAR / OUTSIDE_DISPERSED)
        "$GAWK" -F'\t' -v OFS='\t' 'NR > 1 && $NF != "hapdup_array" { print $1, "OUTSIDE_" toupper($NF) }' "$out/copies.tsv" > "$out/scan/flags.tsv"
    fi
    # d. strand along every catalogue locus and every near / dispersed copy
    "$GAWK" -F'\t' -v OFS='\t' '$1 != "" && $1 !~ /^#/ { print $1, $5, $2, $3, $4 }' "$R/locus_master.tsv" > "$out/catalogue_intervals.tsv"
    "$GAWK" -F'\t' -v OFS='\t' 'NR > 1 && ($NF == "near" || $NF == "dispersed") { print $1, $3, $4, $5, $6 }' \
        "$out/copies.tsv" > "$out/copy_intervals.tsv"
    cat "$out/catalogue_intervals.tsv" "$out/copy_intervals.tsv" > "$out/strand_intervals.tsv"
    sh_run 22_outside "" log_name=strand WIN_BITS="$(cfg outside/strand_win_bits)" MIN_RUN="$(cfg outside/junction_min_windows)" \
        THREADS="$(cfg outside/threads)" -- bash "$SCRIPTS/08_outside/outside_strand.sh" "$out/strand_intervals.tsv" \
        "$tables/genomes.tsv" "$out/q" "$tables/families.tsv" "$out/strand"
    local outs=("$out/copies.tsv" "$out/copy_ids.tsv" "$out/threshold.tsv" "$out/copies/clusters_all.tsv" "$out/copies/control_counts.tsv" "$out/strand/runs.tsv" "$out/strand/junctions.tsv")
    # e1. flank orthology of the near and dispersed copies (as the one-off; array parts lie on the arrays' own flanks,
    # which stage 19 tests): the unchanged stage-19 script with the run's orthology settings, then the positions
    # (connected components of the copy pairs)
    if [ -s "$out/copy_intervals.tsv" ]; then
        "$GAWK" -F'\t' -v OFS='\t' 'NR > 1 && ($NF == "near" || $NF == "dispersed") { print $1, $4, $5, $6, $3, $14, $20 }' \
            "$out/copies.tsv" > "$out/ortho_loci.tsv"
        "$GAWK" -F'\t' 'FNR == NR { ok[$5] = 1; next } ($1 in ok)' "$out/ortho_loci.tsv" "$tables/genomes.tsv" > "$out/ortho_genomes.tsv"
        local -a oargv=(python3 "$SCRIPTS/04_flank_orthology/rebuild_ortho_segmented.py"
            --loci "$out/ortho_loci.tsv" --genomes "$out/ortho_genomes.tsv" --families "$tables/families.tsv" --out "$out/ortho"
            --flank "$(cfg orthology/flank_bp)" --min-aln "$(cfg orthology/min_aln)" --min-pid "$(cfg orthology/min_pid)"
            --guard "$(cfg orthology/guard_bp)")
        local p steps
        if [ "$(cfg orthology/tandem_mask)" = True ]; then
            while IFS= read -r p; do
                "$GAWK" -F'\t' -v c="${p%%$'\t'*}" '$1 == c { f = 1 } END { exit !f }' "$out/ortho_genomes.tsv" \
                    && oargv+=(--trf-dat "${p%%$'\t'*}=${p#*$'\t'}")
            done < <(_orth_trf)
        fi
        if [ "$(cfg orthology/single_copy)" = True ]; then
            oargv+=(--single-copy --copy-min-pid "$(cfg orthology/copy_min_pid)" --copy-min-aln "$(cfg orthology/copy_min_aln)"
                    --threads "$(cfg expansion/jobs)")
        fi
        if _orth_float_gt0 "$(cfg orthology/clear_margin)"; then
            oargv+=(--clear-margin "$(cfg orthology/clear_margin)")
            [ "$(cfg orthology/reciprocal)" = True ] && oargv+=(--reciprocal)
        fi
        steps=$(cfg orthology/extend_steps); steps=${steps#[}; steps=${steps%]}; steps=${steps//, /,}
        if [ "$(cfg orthology/repeat_mask)" = True ]; then
            oargv+=(--repeat-mask --mask-min-aln "$(cfg orthology/mask_min_aln)")
            [ -z "$steps" ] || oargv+=(--extend-steps "$steps")
        fi
        sh_run 22_outside "" log_name=ortho -- "${oargv[@]}"
        sh_run 22_outside "" log_name=positions -- bash "$SCRIPTS/08_outside/outside_positions.sh" "$out/copies.tsv" \
            "$out/ortho/ortho_pairs.tsv" "$RUN/ortho/ortho_pairs.tsv" "$tables/genomes.tsv" "$out/positions.tsv"
        outs+=("$out/ortho/ortho_pairs.tsv" "$out/ortho/flank_class.tsv" "$out/positions.tsv")
    fi
    # e. trace of the near and dispersed copies (id code contig start1 end family subfamily)
    if [ "$(cfg outside/trace)" = True ] && [ -s "$out/copy_intervals.tsv" ]; then
        local db=$out/blastdb
        case $(cfg_type outside/blast_db_dir 2>/dev/null) in path|str) db=$(cfg outside/blast_db_dir) ;; esac
        "$GAWK" -F'\t' -v OFS='\t' 'NR > 1 && ($NF == "near" || $NF == "dispersed") { print $1, $3, $4, $5 + 1, $6, $14, $13 }' \
            "$out/copies.tsv" > "$out/trace_in.tsv"
        sh_run 22_outside "" log_name=trace THREADS="$(cfg outside/threads)" JOBS="$(cfg outside/trace_jobs)" -- bash "$SCRIPTS/08_outside/outside_trace.sh" \
            "$out/trace_in.tsv" "$tables/genomes.tsv" "$out/q" "$db" "$out/trace"
        outs+=("$out/trace/status.tsv" "$out/trace/flanks_used.tsv")
    fi
    # f. reads: junction and control points crossed; traced copies spanned (alleles)
    : > "$out/reads.tsv"
    local k i
    while IFS= read -r k; do
        while IFS= read -r i; do printf '%s\t%s\n' "$k" "$(cfg "outside/reads/$k/$i")" >> "$out/reads.tsv"; done < <(cfg_keys "outside/reads/$k")
    done < <(cfg_keys outside/reads 2>/dev/null || true)
    if [ -s "$out/reads.tsv" ]; then
        sh_run 22_outside "" log_name=points -- python3 "$SCRIPTS/08_outside/outside_points.py" "$out/strand/junctions.tsv" \
            "$out/catalogue_intervals.tsv" "$out/points.tsv" --seed "$(cfg outside/control_seed)" --n "$(cfg outside/control_points)"
        sh_run 22_outside "" log_name=junction_reads THREADS="$(cfg outside/threads)" -- bash "$SCRIPTS/08_outside/outside_junction_reads.sh" \
            "$out/points.tsv" "$tables/genomes.tsv" "$out/reads.tsv" "$out/junction_reads"
        outs+=("$out/junction_reads/crossing.tsv")
        if [ -f "$out/trace/flanks_used.tsv" ]; then
            "$GAWK" -F'\t' '$4 == "L_unique=1" && $5 == "R_unique=1" { print $1 }' "$out/trace/flanks_used.tsv" > "$out/readcheck_ids.txt"
            if [ -s "$out/readcheck_ids.txt" ]; then
                sh_run 22_outside "" log_name=readcheck WF_READS="$(cfg outside/repeat_sample_reads)" WF_MIN="$(cfg outside/repeat_min_count)" -- \
                    bash "$SCRIPTS/08_outside/outside_readcheck.sh" "$out/readcheck_ids.txt" "$out/trace_in.tsv" "$out/trace" \
                    "$out/q" "$tables/genomes.tsv" "$out/reads.tsv" "$out/readcheck"
                outs+=("$out/readcheck/reads.tsv")
            fi
        fi
    fi
    say "  strand junctions: $(wc -l < "$out/strand/junctions.tsv") in $(cut -f1 "$out/strand/junctions.tsv" | sort -u | wc -l) intervals"
    # g. alignment views (copy vs tiled consensus, stacked monomers, across assemblies, positions; BED marks, checks)
    if [ "$n" -gt 0 ] && [ -f "$out/trace/status.tsv" ] && [ -f "$out/positions.tsv" ]; then
        local vcons=$RUN/anchored/subfamilies.anchored.fa
        if [ ! -f "$vcons" ]; then
            case $(cfg_type subfamily/consensuses 2>/dev/null) in path|str) vcons=$(cfg subfamily/consensuses) ;; esac
        fi
        if [ -f "$vcons" ]; then
            sh_run 22_outside "" log_name=views -- python3 "$SCRIPTS/08_outside/outside_views.py" --copies "$out/copies.tsv" \
                --positions "$out/positions.tsv" --trace "$out/trace" --genomes "$tables/genomes.tsv" --subx "$vcons" \
                --families "$tables/families.tsv" --out "$out/views" --flank-class "$out/ortho/flank_class.tsv"
            outs+=("$out/views/views.tsv" "$out/views/copy_checks.tsv")
        else
            say "  no sub-subfamily consensus FASTA (anchored/subfamilies.anchored.fa or subfamily.consensuses as a file): no views"
        fi
    fi
    # h. viewer products (copied by `satpipe viewer` to <viewer>/outside/)
    sh_run 22_outside "" log_name=json -- python3 "$SCRIPTS/08_outside/outside_json.py" "$out" --min-cross "$(cfg outside/junction_min_reads)"
    outs+=("$out/outside.json" "$out/strand.json")
    emit_outputs "${outs[@]}"
}
