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
    sh_run 22_outside "" log_name=classify MIN_BITS="$(cfg outside/min_bits)" TAIL_MONO="$(cfg expansion/step_mono)" \
        NEAR_BP="$(cfg outside/near_bp)" -- bash "$SCRIPTS/08_outside/outside_classify.sh" \
        "$out/copies/clusters_all.tsv" "$out/removed.bed" "$out/copies.tsv"
    n=$(( $(wc -l < "$out/copies.tsv") - 1 ))
    manifest_set outside_copies "$n"
    say "  copies outside the catalogue above the control threshold: $n"
    emit_outputs "$out/copies.tsv" "$out/copies/clusters_all.tsv" "$out/copies/control_counts.tsv"
}
