# FOVI 16S rRNA Amplicon Analysis Pipeline

This repository contains a reproducible pipeline for processing 16S rRNA amplicon sequencing data (V4–V5 region) using the DADA2 workflow in R. The pipeline was developed for marine microbiome analyses within the FOVI project.

---

## Overview

This pipeline performs:

* Quality filtering and trimming of raw reads
* Primer removal
* Amplicon Sequence Variant (ASV) inference using DADA2
* Paired-end read merging
* Chimera removal
* Generation of ASV abundance tables
* Export of results for downstream analysis

---

## Input Data

* Paired-end FASTQ files (`.fastq.gz`)
* Illumina format (R1 and R2 reads)
* File naming should follow standard conventions (e.g., `SampleID_R1_001.fastq.gz`)

Example sample IDs:

```
H1.1, H1.2, H2.1, H2.2, H3.1, H3.2, Y3, Y4, Y5, Y6, Y6.2
```

---

## Pipeline Description

### 1. Quality Filtering and Trimming

Reads are filtered using the following parameters:

* Removal of primer sequences:

  * Forward: `GACTACHVGGGTATCTAATCC`
  * Reverse: `CCTACGGGNGGCWGCAG`

* Truncation lengths:

  * Forward reads: 200 bp
  * Reverse reads: 210 bp

* Quality filtering:

  * `maxN = 0` (no ambiguous bases allowed)
  * `maxEE = c(2,2)` (maximum expected errors)
  * `truncQ = 2`
  * PhiX removal enabled

---

### 2. Error Learning and Dereplication

* Error rates are learned from the data using DADA2
* Reads are dereplicated to reduce redundancy

---

### 3. ASV Inference

* Sequence variants are inferred using the DADA2 algorithm
* Forward and reverse reads are processed independently

---

### 4. Merging Paired-End Reads

* Forward and reverse reads are merged based on overlap
* Only successfully merged reads are retained

---

### 5. Chimera Removal

* Chimeric sequences are removed using the consensus method

---

### 6. Output Generation

The pipeline produces:

* `seqtab.rds` → ASV count table
* `seqtab_nochim.rds` → Non-chimeric ASV table
* `track.rds` → Processing statistics
* `track.tsv` → Read tracking summary

---

## Directory Structure

```
16S_seqs/
├── filtered/
├── results/
│   └── track.tsv
├── rds-files/
│   ├── seqtab.rds
│   ├── seqtab_nochim.rds
│   └── track.rds
```

---

## Requirements

### Software

* R (≥ 4.2)
* Conda (recommended)

### R Packages

* dada2
* ShortRead
* Biostrings
* dplyr
* stringr
* tibble

---

## Usage

Run the full pipeline:

```bash
bash run_FOVI.sh
```

---

## Optional: Generate Tables Separately

If needed, ASV and tracking tables can be generated from saved objects:

```bash
Rscript generate_tables.R
```

---

## Outputs

* ASV abundance table (`ASV_table.csv`)
* Read tracking summary (`track.tsv`)
* Intermediate R objects for reproducibility (`.rds`)

---

## Notes

* The pipeline uses ASVs instead of OTUs for higher resolution
* No rarefaction is applied
* Relative abundances can be calculated downstream
* Parameters may require adjustment depending on sequencing quality

---

## Reproducibility

All analyses can be reproduced using the provided scripts. Intermediate files (`.rds`) allow restarting the pipeline without reprocessing raw data.

---

## Contact

For questions or adaptations of this pipeline, please contact the repository author.
