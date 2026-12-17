#!/bin/bash
# ------------------------------------------------------------------
# Build the mitogenome reference panel for competitive mapping.
# Takes the records chosen in a two-column table (name, accession) from
# the FASTA files downloaded by get_mitogenomes.sh, renames each sequence
# to its name (e.g. >Symphodus_melops OX393548.1), writes them to one
# FASTA and indexes it with samtools faidx and bwa index.
#
# Usage: build_mito_panel.sh <mitogenome_dir> <panel_tsv> <output_fasta>
# ------------------------------------------------------------------

# Check arguments
if [ "$#" -ne 3 ]; then
    echo "Usage: $0 <mitogenome_dir> <panel_tsv> <output_fasta>"
    exit 1
fi

MITO_DIR="$1"
PANEL_TSV="$2"
OUTPUT_FASTA="$3"

# Create output directory if it doesn't exist
mkdir -p "$(dirname "$OUTPUT_FASTA")"
> "$OUTPUT_FASTA"

while read -r NAME ACC; do
    [ -z "$NAME" ] && continue
    # Extract the record with this accession from the downloaded FASTA files
    awk -v acc="$ACC" -v name="$NAME" '
        /^>/ { keep = (substr($1, 2) == acc); if (keep) print ">" name " " acc; next }
        keep { print }
    ' "$MITO_DIR"/*.fasta > tmp_record.fasta
    if [ ! -s tmp_record.fasta ]; then
        echo "Accession $ACC ($NAME) not found in $MITO_DIR"
        rm -f tmp_record.fasta
        exit 1
    fi
    cat tmp_record.fasta >> "$OUTPUT_FASTA"
    rm tmp_record.fasta
done < "$PANEL_TSV"

# Index the panel
samtools faidx "$OUTPUT_FASTA"
bwa index "$OUTPUT_FASTA"

echo "Panel written to $OUTPUT_FASTA:"
cut -f1,2 "$OUTPUT_FASTA.fai"
