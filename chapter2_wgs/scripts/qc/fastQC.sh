#!/bin/bash
# ------------------------------------------------------------------
# Run FastQC on all FASTQ files (*.fastq.gz, *.fq.gz) in a directory and its subdirectories.
# All files are passed to FastQC in one call so that it processes
# <threads> files in parallel.
#
# Usage: fastQC.sh <input_dir> <output_dir> [threads] [exclude_dir]
# An optional fourth argument skips subfolders whose name matches a pattern.
# ------------------------------------------------------------------

# Check arguments
if [ "$#" -lt 2 ]; then
    echo "Usage: $0 <input_dir> <output_dir> [threads] [exclude_dir]"
    exit 1
fi

INPUT_DIR="$1"
OUTPUT_DIR="$2"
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
echo "Running FastQC on ${#FILES[@]} files with $THREADS threads"

# Create output directory if it doesn't exist
mkdir -p "$OUTPUT_DIR"

# Run FastQC
fastqc -t "$THREADS" -o "$OUTPUT_DIR" "${FILES[@]}"
