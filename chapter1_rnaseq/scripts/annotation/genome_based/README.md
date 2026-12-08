# Transcriptome–Genome Intersection

This module describes the integration of the Trinity transcriptome with the genome-based annotation through coordinate-based intersection.

The Trinity transcriptome was first aligned to the reference genome to obtain genomic coordinates for each transcript. These alignments were then intersected with genome annotation features (GFF) to quantify the extent to which annotated mRNA gene models are recapitulated by assembled transcripts.

---

## Workflow

1. [Transcriptome Alignment to Genome](#1-transcriptome-alignment-to-genome)
2. [Intersection with Genome Annotation](#2-intersection-with-genome-annotation)
3. [Coverage-Based Summarisation](#3-coverage-based-summarisation)
4. [Comparison with the RefSeq annotation](#4-comparison-with-the-refseq-annotation)

---

## 1. Transcriptome Alignment to Genome

[align_transcriptome.sh](https://github.com/CarlotaMG/corkwing_wrasse/blob/main/chapter1_rnaseq/scripts/annotation/genome_based/align_transcriptome.sh)

Aligns the assembled transcriptome to the reference genome using minimap2 in splice-aware mode. The resulting alignments are converted to BAM format, sorted, and indexed using samtools.

This step assigns genomic coordinates to assembled transcripts, enabling downstream comparison with genome annotation features.

#### Inputs
- Transcriptome FASTA file (e.g. Trinity assembly)
- Reference genome FASTA file

#### Outputs
- SAM alignment file (`alignment.sam`)
- BAM alignment file (`alignment.bam`)
- Coordinate-sorted BAM file (`alignment.sorted.bam`)
- BAM index file (`alignment.sorted.bam.bai`)

#### Usage
```bash
bash scripts/annotation/genome_based/align_transcriptome.sh \
<transcriptome.fasta> \
<reference_genome.fasta> \
<output_dir> \
[threads]
```
#### Example
```bash
bash scripts/annotation/genome_based/align_transcriptome.sh \
results/assembly/trinity/Trinity-GG.fasta \
resources/genome/fSymMel2.fa \
results/annotation/genome_based/alignment \
8
```
> **Note:** Minimap2 is run in splice-aware mode (-ax splice) to account for exon–intron structure in transcript alignments. The number of threads can be adjusted via the optional argument and should typically match the number of CPUs allocated in an HPC job (e.g. $SLURM_CPUS_PER_TASK).

---

## 2. Intersection with Genome Annotation

[transcriptome_annotation_intersect.sh](https://github.com/CarlotaMG/corkwing_wrasse/blob/main/chapter1_rnaseq/scripts/annotation/genome_based/transcriptome_annotation_intersect.sh)

Intersects transcriptome alignments with genome annotation features using bedtools intersect.

Prior to intersection, sequence identifiers in the BAM file are simplified to match those used in the genome annotation (e.g. ENA|...|OX393525.1 → OX393525.1), ensuring compatibility between datasets.

#### Inputs
- Coordinate-sorted BAM file from transcriptome alignment
- Genome annotation file (GFF)

#### Outputs
- Intersected features in BED format (transcriptome_annotation_intersection.bed.gz; decompress with `gunzip` before the summarisation step)

#### Usage
```bash
bash scripts/annotation/genome_based/transcriptome_annotation_intersect.sh \
<alignment.sorted.bam> \
<annotation.gff> \
<output_dir>
```
#### Example
```bash
bash scripts/annotation/genome_based/transcriptome_annotation_intersect.sh \
results/annotation/genome_based/alignment/alignment.sorted.bam \
resources/genome_based_annotations/fSymMel2.gff.gz \
results/annotation/genome_based/intersection
```

---

## 3. Coverage-Based Summarisation

[summarise_annotation_coverage.sh](https://github.com/CarlotaMG/corkwing_wrasse/blob/main/chapter1_rnaseq/scripts/annotation/genome_based/summarise_annotation_coverage.sh)

Summarises transcript–annotation overlaps. Only mRNA models whose exons are overlapped by the aligned bases of a Trinity transcript are considered, so transcripts lying entirely within introns (e.g. pre-mRNA fragments) are not assigned to the host gene. For these models, coverage is the percentage of the genomic span of the aligned transcript that lies within the mRNA model. For each transcript, the best matching annotation (highest coverage) is retained.

Annotation metadata (e.g. transcript ID, gene ID, GO terms, and database cross-references) are extracted from the GFF attributes and reported alongside coverage values.

> **Note (7 December 2026):** two problems in an earlier version of this script were fixed. (1) Coverage was computed from the genomic spans of the transcript and the mRNA model, both including introns, without requiring overlap with exons, so transcripts lying within introns were assigned to the host gene (about 114,000 Trinity genes). (2) The gene ID, GO terms, Dbxref and UniProt ID were taken from the last overlapping mRNA line instead of the best-overlapping model (11% of transcripts). [check_best_overlap_gene.sh](https://github.com/CarlotaMG/corkwing_wrasse/blob/main/chapter1_rnaseq/scripts/annotation/genome_based/check_best_overlap_gene.sh) reports how many transcripts were affected by problem (2) for a given intersection file.

#### Inputs
- Intersected BED file from transcriptome–annotation overlap

#### Outputs
- Tab-delimited summary file

#### Usage
```bash
bash scripts/annotation/genome_based/summarise_annotation_coverage.sh \
<input.bed> \
[output.tsv] \
[coverage_threshold]
```
#### Example
```bash
bash scripts/annotation/genome_based/summarise_annotation_coverage.sh \
results/annotation/genome_based/intersection/transcriptome_annotation_intersection.bed \
results/annotation/genome_based/summary/annotation_coverage.tsv \
0
```

---

## 4. Comparison with the RefSeq annotation

[compare_refseq_annotation.py](https://github.com/CarlotaMG/corkwing_wrasse/blob/main/chapter1_rnaseq/scripts/annotation/genome_based/compare_refseq_annotation.py)

After our analyses, NCBI released a RefSeq annotation of the same assembly (GCF_947650265.1). This script compares it with the project annotation and with the Trinity transcriptome:

1. Protein-coding gene models of the two annotations are matched when their coding sequences overlap on the same strand (one-to-one matches, genes found by only one annotation).
2. Trinity transcript alignments are assigned to the gene models of each annotation using the same rule as the coverage-based summarisation (overlap with at least one exon; coverage = share of the aligned transcript's genomic span within the model), and the numbers of Trinity genes and genome genes recovered are reported, overall and for the DE gene sets.

The script reads the BAM alignment directly (pure Python 3, no extra packages). RefSeq sequence names (NC_/NW_) are converted to the GenBank names used in the alignment with the assembly report.

#### Inputs
- RefSeq annotation and assembly report, downloaded from the [NCBI RefSeq folder](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/947/650/265/GCF_947650265.1_fSymMel2.1/) into `resources/refseq/`:
  - `GCF_947650265.1_fSymMel2.1_genomic.gff.gz`
  - `GCF_947650265.1_fSymMel2.1_assembly_report.txt`
- Project genome annotation (`resources/genome_based_annotations/fSymMel2.gff.gz`)
- Transcriptome-to-genome alignment (`alignment.sorted.bam`, step 1)
- DE gene sets (`results/functional_enrichment/`, `results/DE/interaction_effects/`)

#### Outputs
- `results/annotation/refseq_comparison/refseq_comparison_summary.json`, summarised in the [annotation report](https://github.com/CarlotaMG/corkwing_wrasse/blob/main/chapter1_rnaseq/scripts/annotation/annotations.Rmd) (section "Comparison with the RefSeq annotation")

#### Usage
```bash
python3 scripts/annotation/genome_based/compare_refseq_annotation.py
```
Run from `chapter1_rnaseq/`.

---

## Execution environment

All steps in this workflow were executed using HPC modules available on the Saga (Sigma2) cluster, including minimap2 for transcriptome alignment, samtools for BAM processing, and bedtools for coordinate-based intersection.

A complete list of modules and versions used in Chapter 1 is provided in the [Chapter 1 README (HPC Modules section)](https://github.com/CarlotaMG/corkwing_wrasse/blob/main/chapter1_rnaseq/README.md#hpc-modules).
