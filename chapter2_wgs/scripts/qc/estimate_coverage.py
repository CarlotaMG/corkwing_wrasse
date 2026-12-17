#!/usr/bin/env python3
"""Estimate raw sequencing depth per sample from the read_stats.sh table.

Raw depth = all sequenced bases of a sample (R1 + R2, all lanes) / genome size.
This is the depth before trimming, duplicate removal and mapping, so the depth
after mapping will be lower. It is meant to check a delivery, not to replace
depth calculated from the BAM files.

The sample name is the part of the FASTQ file name before the first underscore,
which works for all three datasets:
  SMMT01A_S134_L007_R1_001.fastq.gz  -> SMMT01A   (UM6P, 2026)
  AR64_GCCAAT_L007_R1_001.fastq.gz   -> AR64      (2015)
  M154_HWW2GDSX2_L2_1.fq.gz          -> M154      (2021, Novogene)
All files of a sample (R1 and R2, all lanes and flowcells) are summed.

Usage: estimate_coverage.py <read_stats.tsv> <genome> <output_tsv> [dataset]
  <genome> is the reference FASTA (.fasta/.fa, optionally .gz), its index (.fai),
  or the genome size in bp. A .fai is read instantly; a FASTA takes about a minute.
  [dataset] is an optional label (e.g. UM6P, 2015, 2021) written in the first
  column, so tables from several datasets can be combined.

Pure Python 3, no extra packages.
"""
import csv
import gzip
import os
import re
import sys

SAMPLE_REGEX = re.compile(r"^(?P<sample>[^_]+)_.*\.(fastq|fq)(\.gz)?$")


def genome_size(value):
    """Genome size in bp from a number, a .fai index or a FASTA file."""
    if value.isdigit():
        return int(value)
    if value.endswith(".fai"):
        with open(value) as fai:
            return sum(int(line.split("\t")[1]) for line in fai if line.strip())
    opener = gzip.open if value.endswith(".gz") else open
    with opener(value, "rt") as fasta:
        return sum(len(line.strip()) for line in fasta if not line.startswith(">"))


if len(sys.argv) not in (4, 5):
    sys.exit("Usage: estimate_coverage.py <read_stats.tsv> <genome.fasta | genome.fai | genome_size_bp> <output_tsv> [dataset]")

stats_tsv, genome, output_tsv = sys.argv[1:4]
dataset = sys.argv[4] if len(sys.argv) == 5 else "NA"
gsize = genome_size(genome)

# Sum reads and bases per sample
samples = {}
with open(stats_tsv) as f:
    for row in csv.DictReader(f, delimiter="\t"):
        name = os.path.basename(row["file"])
        match = SAMPLE_REGEX.match(name)
        if not match:
            sys.exit(f"Could not get a sample name from {name}")
        s = samples.setdefault(match.group("sample"), {"files": 0, "reads": 0, "bases": 0})
        s["files"] += 1
        s["reads"] += int(row["num_seqs"])
        s["bases"] += int(row["sum_len"])

# Write one row per sample
os.makedirs(os.path.dirname(os.path.abspath(output_tsv)), exist_ok=True)
with open(output_tsv, "w", newline="") as out:
    writer = csv.writer(out, delimiter="\t")
    writer.writerow(["dataset", "sample", "n_fastq", "reads", "bases", "genome_size_bp", "raw_depth"])
    for name in sorted(samples):
        s = samples[name]
        writer.writerow([dataset, name, s["files"], s["reads"], s["bases"], gsize, round(s["bases"] / gsize, 2)])
        print(f"{name}\t{s['reads']:,} reads\t{s['bases'] / gsize:.1f}x")

print(f"Genome size: {gsize:,} bp. Table written to {output_tsv}")
