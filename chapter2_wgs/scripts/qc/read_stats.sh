#!/bin/bash
# ------------------------------------------------------------------
# Count reads and bases for every FASTQ file (*.fastq.gz, *.fq.gz) in a
# directory with SeqKit, and write one table (one row per file).
# Columns include num_seqs (reads), sum_len (bases), read length and
# Q20/Q30 percentages.
#
# Usage: read_stats.sh <input_dir> <output_tsv> [threads] [exclude_dir]
# An optional fourth argument skips subfolders whose name matches a pattern.
# ------------------------------------------------------------------

# Check arguments
if [ "$#" -lt 2 ]; then
    echo "Usage: $0 <input_dir> <output_tsv> [threads] [exclude_dir]"
    exit 1
fi

INPUT_DIR="$1"
OUTPUT_TSV="$2"
THREADS="${3:-4}"  # Default to 4 threads if not specified
EXCLUDE="${4:-}"   # Optional: skip subfolders whose name matches this pattern (e.g. "__*")

# Collect FASTQ files from the input directory and all its subdirectories
# (folder names may contain spaces), optionally skipping folders matching EXCLUDE
PRUNE=()
if [ -n "$EXCLUDE" ]; then
    PRUNE=(-type d -name "$EXCLUDE" -prune -o)
fi
mapfile -d '' FILES < <(find "$INPUT_DIR" "${PRUNE[@]}" -type f \( -name '*.fastq.gz' -o -name '*.fq.gz' \) -print0 | sort -z)
if [ "${#FILES[@]}" -eq 0 ]; then
    echo "No FASTQ files found in $INPUT_DIR"
    exit 1
fi

# Create output directory if it doesn't exist
mkdir -p "$(dirname "$OUTPUT_TSV")"

# Tabular output (-T) with all statistics (-a)
seqkit stats -T -a -j "$THREADS" "${FILES[@]}" > "$OUTPUT_TSV"
echo "Read statistics written to $OUTPUT_TSV"
