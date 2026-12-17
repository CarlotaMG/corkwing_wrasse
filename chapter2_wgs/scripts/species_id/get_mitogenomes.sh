#!/bin/bash
# ------------------------------------------------------------------
# Download candidate mitogenomes from NCBI nuccore for every species in a
# list (one species name per line). For each species, mitochondrial
# records of 14-20 kb (complete or near-complete mitogenomes, no single
# gene barcodes) are saved to <output_dir>/<Genus_species>.fasta, and all
# records are listed in <output_dir>/mitogenome_candidates.tsv
# (species, accession, length, title) so one per species can be chosen.
#
# Needs internet access (on Saga: run on a login node, not in a job).
#
# Usage: get_mitogenomes.sh <species_list> <output_dir> [max_per_species]
# ------------------------------------------------------------------

# Check arguments
if [ "$#" -lt 2 ]; then
    echo "Usage: $0 <species_list> <output_dir> [max_per_species]"
    exit 1
fi

SPECIES_LIST="$1"
OUTPUT_DIR="$2"
MAX_HITS="${3:-5}"  # Default to 5 records per species if not specified

EUTILS="https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

# Create output directory if it doesn't exist
mkdir -p "$OUTPUT_DIR"
SUMMARY="$OUTPUT_DIR/mitogenome_candidates.tsv"
echo -e "species\taccession\tlength_bp\ttitle" > "$SUMMARY"

while read -r SPECIES; do
    # Skip empty lines and comments
    [ -z "$SPECIES" ] && continue
    [[ "$SPECIES" == \#* ]] && continue
    NAME=$(echo "$SPECIES" | tr ' ' '_')
    echo "Searching: $SPECIES"

    # Mitochondrial records of mitogenome length for this species
    QUERY="\"${SPECIES}\"[Organism] AND mitochondrion[Filter] AND 14000:20000[SLEN]"
    IDS=$(curl -s -G "$EUTILS/esearch.fcgi" \
            --data-urlencode "db=nuccore" \
            --data-urlencode "term=$QUERY" \
            --data-urlencode "retmax=$MAX_HITS" \
          | grep -o '<Id>[0-9]*</Id>' | sed 's/<[^>]*>//g' | paste -sd, -)
    sleep 1  # NCBI allows max 3 requests per second without an API key

    if [ -z "$IDS" ]; then
        echo "  No mitogenome found"
        echo -e "$SPECIES\tNA\tNA\tno hit" >> "$SUMMARY"
        continue
    fi

    # Download the records as FASTA
    curl -s -G "$EUTILS/efetch.fcgi" \
        --data-urlencode "db=nuccore" \
        --data-urlencode "id=$IDS" \
        --data-urlencode "rettype=fasta" \
        --data-urlencode "retmode=text" > "$OUTPUT_DIR/${NAME}.fasta"
    sleep 1

    # Add accession, length and title of each record to the summary
    awk -v sp="$SPECIES" '
        /^>/ { if (acc) print sp "\t" acc "\t" len "\t" title
               acc = substr($1, 2); title = $0; sub(/^>[^ ]+ /, "", title); len = 0; next }
        { len += length($0) }
        END { if (acc) print sp "\t" acc "\t" len "\t" title }
    ' "$OUTPUT_DIR/${NAME}.fasta" >> "$SUMMARY"
done < "$SPECIES_LIST"

echo "Candidate mitogenomes listed in $SUMMARY"
