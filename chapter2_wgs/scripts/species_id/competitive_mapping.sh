#!/bin/bash
# ------------------------------------------------------------------
# Competitive mapping of a read subsample to the mitogenome panel.
# For every sample in a directory of paired FASTQ files (*_R1*.fastq.gz
# with a matching *_R2* file; sample name = file name up to the first "_"),
# the first <n_pairs> read pairs are mapped with bwa mem to the panel, and
# mapped reads are kept as a sorted, indexed BAM (<sample>.bam).
# Primary alignments with MAPQ >= 20 (reads that fit one species clearly)
# are then counted per reference, with their mismatch rate (NM / aligned
# bases), and all samples are written to <output_dir>/species_counts.tsv.
#
# Usage: competitive_mapping.sh <fastq_dir> <panel_fasta> <output_dir> [n_pairs] [threads]
# ------------------------------------------------------------------

# Check arguments
if [ "$#" -lt 3 ]; then
    echo "Usage: $0 <fastq_dir> <panel_fasta> <output_dir> [n_pairs] [threads]"
    exit 1
fi

FASTQ_DIR="$1"
PANEL="$2"
OUTPUT_DIR="$3"
N_PAIRS="${4:-2000000}"  # Default to 2M read pairs if not specified
THREADS="${5:-4}"        # Default to 4 threads if not specified
MIN_MAPQ=20

# Collect R1 files
shopt -s nullglob
R1_FILES=("$FASTQ_DIR"/*_R1*.fastq.gz "$FASTQ_DIR"/*_R1*.fq.gz)
if [ "${#R1_FILES[@]}" -eq 0 ]; then
    echo "No R1 FASTQ files found in $FASTQ_DIR"
    exit 1
fi

# Create output directory if it doesn't exist
mkdir -p "$OUTPUT_DIR"
SUMMARY="$OUTPUT_DIR/species_counts.tsv"
echo -e "sample\treference\treads_q${MIN_MAPQ}\tpct_reads_q${MIN_MAPQ}\tmismatch_pct" > "$SUMMARY"

N_LINES=$((N_PAIRS * 4))

for R1 in "${R1_FILES[@]}"; do
    R1_NAME=$(basename "$R1")
    R2="$FASTQ_DIR/${R1_NAME/_R1/_R2}"
    SAMPLE="${R1_NAME%%_*}"
    if [ ! -f "$R2" ]; then
        echo "No R2 file found for $R1_NAME, skipping"
        continue
    fi
    echo "Mapping $SAMPLE ($N_PAIRS read pairs)"

    # Map the first N_PAIRS read pairs, keep mapped reads only
    bwa mem -t "$THREADS" "$PANEL" \
        <(zcat "$R1" | head -n "$N_LINES") \
        <(zcat "$R2" | head -n "$N_LINES") 2> "$OUTPUT_DIR/${SAMPLE}.bwa.log" \
      | samtools view -b -F 4 - \
      | samtools sort -@ "$THREADS" -o "$OUTPUT_DIR/${SAMPLE}.bam" -
    samtools index "$OUTPUT_DIR/${SAMPLE}.bam"

    # Count primary alignments with MAPQ >= MIN_MAPQ per reference,
    # with mismatch rate = edit distance (NM) / aligned bases (M and I in CIGAR)
    samtools view -F 0x904 -q "$MIN_MAPQ" "$OUTPUT_DIR/${SAMPLE}.bam" \
      | awk -v s="$SAMPLE" '
          {
            ref = $3; n[ref]++; total++
            cig = $6; aln = 0
            while (match(cig, /[0-9]+[MIDNSHP=X]/)) {
                op = substr(cig, RSTART + RLENGTH - 1, 1)
                len = substr(cig, RSTART, RLENGTH - 1)
                if (op == "M" || op == "I" || op == "=" || op == "X") aln += len
                cig = substr(cig, RSTART + RLENGTH)
            }
            bases[ref] += aln
            for (i = 12; i <= NF; i++) if ($i ~ /^NM:i:/) nm[ref] += substr($i, 6)
          }
          END {
            for (ref in n)
                printf "%s\t%s\t%d\t%.2f\t%.2f\n", s, ref, n[ref], 100 * n[ref] / total, 100 * nm[ref] / bases[ref]
          }' \
      | sort -k3,3nr >> "$SUMMARY"
done

echo "Read counts per reference written to $SUMMARY"

