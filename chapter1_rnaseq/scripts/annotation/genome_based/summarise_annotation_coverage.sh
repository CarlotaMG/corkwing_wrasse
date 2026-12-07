#!/bin/bash
# ------------------------------------------------------------------
# Summarise transcript–annotation overlaps from transcriptome_annotation_intersect.sh.
#
# For each Trinity transcript, only genome-annotated mRNA models whose exons are
# overlapped by the transcript's ALIGNED BASES (BED12 blocks) are considered, so
# transcripts lying within introns (e.g. pre-mRNA fragments) are not assigned to
# the host gene. For these models, coverage is the percentage of the genomic span
# of the aligned transcript that lies within the span of the mRNA model (the
# genome models contain coding exons only, so an exon-based percentage would
# penalise transcripts with UTRs). The model with the highest coverage is
# retained, together with its gene ID, GO terms, Dbxref and UniProt ID; ties are
# resolved by the first model in the input. Transcripts that overlap no exon of
# any mRNA model are not reported. Overlaps are counted on both strands.
#
# History (7 Dec 2026): earlier versions did not require exon overlap, so
# transcripts lying within introns were assigned to the host gene; and the
# annotation fields were taken from the last overlapping mRNA line instead of
# the best-overlapping model.
#
# Usage: summarise_annotation_coverage.sh <input.bed> [output.tsv] [coverage_threshold]
# Requires GNU awk (gawk).
# ------------------------------------------------------------------

input="$1"
basename=$(basename "$input" .bed)
output="${2:-${basename}_summary.tsv}"
threshold="${3:-0}"

mkdir -p "$(dirname "$output")"

gawk -v threshold="$threshold" '
BEGIN {
    FS = OFS = "\t"
}
function attr(s, key,    a) {
    return match(s, key "=([^;]+)", a) ? a[1] : ""
}
{
    # one alignment of a Trinity transcript = name + coordinates
    aln = $4 SUBSEP $1 SUBSEP $2 SUBSEP $3
    if (!(aln in aln_start)) {
        aln_start[aln] = $2 + 0
        aln_sizes[aln] = $11
        aln_starts[aln] = $12
    }
    if ($15 == "exon") {
        k = aln SUBSEP attr($21, "Parent")
        exons[k] = exons[k] ($16 + 0) "-" ($17 + 0) ","
    } else if ($15 == "mRNA") {
        k = aln SUBSEP attr($21, "ID")
        if (!(k in model_order)) {
            model_order[k] = NR
            model_attr[k] = $21
            model_start[k] = $16 + 0
            model_end[k] = $17 + 0
        }
    }
}
END {
    for (k in model_order) {
        split(k, p, SUBSEP)                      # transcript, chrom, start, end, mRNA ID
        aln = p[1] SUBSEP p[2] SUBSEP p[3] SUBSEP p[4]
        nb = split(aln_sizes[aln], sz, ",")
        split(aln_starts[aln], st, ",")
        ne = split(exons[k], ex, ",")
        aligned = 0; on_exons = 0
        for (b = 1; b <= nb; b++) {
            if (sz[b] == "") continue
            bs = aln_start[aln] + st[b] + 1      # BED 0-based -> 1-based
            be = aln_start[aln] + st[b] + sz[b]
            aligned += be - bs + 1
            for (e = 1; e <= ne; e++) {
                if (ex[e] == "") continue
                split(ex[e], xy, "-")
                os = (bs > xy[1]) ? bs : xy[1]
                oe = (be < xy[2]) ? be : xy[2]
                if (oe >= os) on_exons += oe - os + 1
            }
        }
        if (aligned <= 0 || on_exons <= 0) continue   # no exon overlap: not assigned
        t_start = aln_start[aln] + 1; t_end = p[4] + 0
        os = (t_start > model_start[k]) ? t_start : model_start[k]
        oe = (t_end < model_end[k]) ? t_end : model_end[k]
        if (oe < os) continue
        cov = (oe - os + 1) / (t_end - t_start + 1) * 100
        t = p[1]
        if (!(t in best_cov) || cov > best_cov[t] ||
            (cov == best_cov[t] && model_order[k] < best_order[t])) {
            best_cov[t] = cov
            best_order[t] = model_order[k]
            a = model_attr[k]
            transcript_id[t] = attr(a, "ID")
            gene_id[t] = attr(a, "Parent")
            go_terms[t] = attr(a, "Ontology_term")
            dbxref[t] = attr(a, "Dbxref")
            uniprot[t] = attr(a, "uniprot_id")
        }
    }
    print "Trinity_ID", "GFF_Transcript", "Gene_ID", "Coverage_%", "GO_Terms", "Dbxref", "UniProt_ID"
    for (t in best_cov) {
        if (best_cov[t] >= threshold) {
            print t, (transcript_id[t] != "" ? transcript_id[t] : "NA"), (gene_id[t] != "" ? gene_id[t] : "NA"),
                  best_cov[t], (go_terms[t] != "" ? go_terms[t] : "NA"), (dbxref[t] != "" ? dbxref[t] : "NA"),
                  (uniprot[t] != "" ? uniprot[t] : "NA")
        }
    }
}
' "$input" > "$output"
