#!/bin/bash
# ------------------------------------------------------------------
# Index the reference genome for WGS mapping and variant calling.
# Creates, next to the FASTA:
#   <ref>.fai                              samtools faidx (used by GATK and the QC depth estimate)
#   <ref>.amb .ann .bwt .pac .sa           bwa index (used by bwa mem)
# The FASTA must be uncompressed (or bgzip-compressed) for samtools faidx.
#
# Usage: indexing.sh <reference.fasta>
# ------------------------------------------------------------------

# Check arguments
if [ "$#" -ne 1 ]; then
    echo "Usage: $0 <reference.fasta>"
    exit 1
fi

REF="$1"

if [ ! -s "$REF" ]; then
    echo "Reference not found or empty: $REF"
    exit 1
fi

# FASTA index
samtools faidx "$REF"
echo "Sequences: $(wc -l < "$REF.fai"), total length: $(awk '{s += $2} END {print s}' "$REF.fai") bp"

# BWA index (bwtsw algorithm, needed for genomes larger than 2 Gb and fine for smaller ones)
bwa index -a bwtsw "$REF"
