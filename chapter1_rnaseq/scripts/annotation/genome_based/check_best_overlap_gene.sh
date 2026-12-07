#!/bin/bash
# ------------------------------------------------------------------
# Check for summarise_annotation_coverage.sh: is the genome gene assigned to each
# Trinity transcript the gene of its BEST-overlapping mRNA model?
#
# summarise_annotation_coverage.sh keeps the best coverage per Trinity transcript,
# but takes Gene_ID / GO / Dbxref / UniProt from the LAST overlapping mRNA line.
# This only matters when a transcript overlaps mRNA models of different genes.
#
# Usage: bash check_best_overlap_gene.sh transcriptome_annotation_intersection.bed.gz [out.tsv]
# Writes the affected transcripts to out.tsv and prints a summary.
# Read-only: does not change any existing file.
# ------------------------------------------------------------------
input="$1"
out="${2:-best_overlap_gene_mismatches.tsv}"

zcat -f "$input" | awk -v out="$out" '
BEGIN { FS = OFS = "\t" }
$15 == "mRNA" {
    t = $4
    tlen = $3 - $2 + 1
    os = ($2 > $16) ? $2 : $16
    oe = ($3 < $17) ? $3 : $17
    olen = oe - os + 1
    if (olen <= 0 || tlen <= 0) next
    cov = olen / tlen * 100
    g = $21; sub(/.*Parent=/, "", g); sub(/;.*/, "", g)
    if (!(t in best) || cov > best[t]) { best[t] = cov; bestg[t] = g }   # as in the original (first maximum kept)
    lastg[t] = g
    if (!((t SUBSEP g) in seen)) { seen[t, g] = 1; ngenes[t]++ }
}
END {
    print "Trinity_ID", "best_cov", "best_gene", "assigned_gene_last", "n_genes_overlapped" > out
    for (t in best) {
        n++
        if (ngenes[t] > 1) multi++
        if (lastg[t] != bestg[t]) {
            mis++
            if (best[t] >= 40) mis40++
            if (best[t] >= 70) mis70++
            print t, best[t], bestg[t], lastg[t], ngenes[t] > out
        }
    }
    printf "Trinity transcripts overlapping an mRNA model: %d\n", n
    printf "Overlapping mRNA models of >1 gene:            %d (%.2f%%)\n", multi, 100*multi/n
    printf "Assigned gene != best-overlap gene:            %d (%.2f%%)\n", mis, 100*mis/n
    printf "  of which best coverage >= 40%%:              %d\n", mis40
    printf "  of which best coverage >= 70%%:              %d\n", mis70
    printf "Details: %s\n", out
}'
