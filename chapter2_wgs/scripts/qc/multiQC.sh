#!/bin/bash
# ------------------------------------------------------------------
# Aggregate FastQC reports in a directory into one MultiQC report.
#
# Usage: multiQC.sh <input_dir> <output_dir>
# ------------------------------------------------------------------

# Check arguments
if [ "$#" -ne 2 ]; then
    echo "Usage: $0 <input_dir> <output_dir>"
    exit 1
fi

INPUT_DIR="$1"
OUTPUT_DIR="$2"

# Create output directory if it doesn't exist
mkdir -p "$OUTPUT_DIR"

# Run MultiQC on FastQC results
multiqc "$INPUT_DIR" -o "$OUTPUT_DIR"

