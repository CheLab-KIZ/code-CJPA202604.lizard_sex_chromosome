# Lizard Sex Chromosome Evolution Analysis

This repository contains the analysis scripts for studying ZW sex chromosome origin and evolution in *Phrynocephalus* lizards (`PVL`, `PPU-N`, `PPU-S`, `PER`, and outgroup `PPR`), as well as embryonic single-nucleus RNA-seq (snRNA-seq) and ATAC-seq analyses for `PPU-N` and `PVL`.

> **Usage Note:** These scripts are provided as step-by-step analysis workflows rather than an automated end-to-end pipeline. Working directories, input/output file paths, filenames, and auxiliary files reflect the local environment where the analyses were performed. **Please update all paths, filenames, and software environment settings to match your actual setup before running.**

## Repository Structure

```text
.
├── 01.general_pipeline_sex_chromosome_evolutionary_analysis
│   ├── 00.sex_chr_evolution_pipeline.sh
│   ├── cs.01.filt_4d_alignments.py
│   ├── cs.02.sample_random100_loci.py
│   ├── cs.03.windowed_Identify_sex-specific_heterozygous_sites.py
│   ├── cs.04.filt_paf.pl
│   ├── cs.05.maf2tab.py
│   ├── cs.06.calculate_Genetic_Divergence.py
│   ├── cs.07.depth_norm_sex_stats_ZW_auto_ref.pl
│   ├── cs.08.depth_norm_sex_stats_Z_auto_ref.pl
│   ├── cs.09.maf2base_map.py
│   ├── cs.10.count_shared_heterozygous_snps.py
│   ├── cs.11.HaploExtrMRNA.py
│   ├── cs.12.cal_pdistance_MSDR.py
│   ├── cs.13.extract_SDR_haplo.PVL.pl
│   ├── cs.14.HaploSlidWind-v2.3.py
│   ├── sub_script.01.get_merged_vcf.sh
│   └── sub_script.02.Ancestral_state_reconstruction_analysis.R
├── 02.single-cell_RNA-seq_analysis
│   ├── PPUN
│   │   ├── 0.seeksoul_align_ppun.sh
│   │   ├── 1-1.qc_harmony_integration_ppun.py
│   │   ├── 1-2.cluster_annotation_ppun.py
│   │   ├── 2.plot_gene_ppun.py
│   │   ├── 3-1.subcluster_supporting_ppun.py
│   │   ├── 3-2.plot_subcluster_gene_ppun.py
│   │   ├── 4-1.export_monocle2_input_ppun.py
│   │   └── 4-2.monocle2_pseudotime_ppun.R
│   └── PVL
│       ├── 0.seeksoul_align_pvl.sh
│       ├── 1-1.qc_harmony_integration_pvl.py
│       ├── 1-2.cluster_annotation_pvl.py
│       ├── 2.plot_gene_pvl.py
│       ├── 3-1.subcluster_supporting_pvl.py
│       ├── 3-2.plot_subcluster_gene_pvl.py
│       ├── 4-1.export_monocle2_input_pvl.py
│       └── 4-2.monocle2_pseudotime_pvl.R
└── 03.ATAC-seq_analysis
    ├── script.ATAC-seq_analysis.PPUN.sh
    └── script.ATAC-seq_analysis.PVL.sh
```

## Overview

### 1. Sex Chromosome Evolution (`01.general_pipeline_sex_chromosome_evolutionary_analysis/`)

- `00.sex_chr_evolution_pipeline.sh`: Main step-by-step workflow.
- `cs.01` – `cs.14`: Custom scripts (`cs`) for 4D-site filtering/sampling, PAF/MAF processing, sex-specific SNP detection, divergence and depth calculations, MSDR/SDR extraction, and sliding-window splitting.
- `sub_script.01.get_merged_vcf.sh`: Liftover and merging of VCF files across species.
- `sub_script.02.Ancestral_state_reconstruction_analysis.R`: Ancestral climatic niche reconstruction.

### 2. Single-Nucleus RNA-seq (`02.single-cell_RNA-seq_analysis/`)

Parallel workflows for `PPUN/` and `PVL/`:

- `0`: Reference indexing and alignment (`SeekSoulTools`).
- `1-1`: QC, doublet removal (`Scrublet`), normalization, Harmony integration, and UMAP.
- `1-2`: Leiden clustering, marker testing, cell proportion export, and annotation.
- `2`: `NANOG` statistics and stage-specific gene visualization.
- `3-1` & `3-2`: Supporting-cell subclustering and visualization.
- `4-1` & `4-2`: Data export and pseudotime trajectory analysis (`Monocle 2`).

*Sample labels:* `PM`/`PF` (`PPUN`) and `VM`/`VF` (`PVL`) denote male/female samples across stages `30`, `32`, `34`, `36`, `37`, and `41` (`41` = Neonate).

### 3. ATAC-seq (`03.ATAC-seq_analysis/`)

Step-by-step chromatin accessibility workflows for stage S36 female gonad and mesonephros samples in `PPU-N` and `PVL`:

- `script.ATAC-seq_analysis.PPUN.sh`: ATAC-seq analysis workflow for `PPU-N`.
- `script.ATAC-seq_analysis.PVL.sh`: ATAC-seq analysis workflow for `PVL`.

Both scripts cover raw/clean read QC (`FastQC`), adapter and quality trimming (`Trimmomatic`), alignment to the phased reference genome (`autosomes + Z + W`; `Bowtie2`), mapping-quality filtering (`SAMtools`), PCR duplicate removal (`Picard MarkDuplicates`), Z/W chromosome separation and per-chromosome RPKM signal track generation (`bamCoverage`), and peak calling (`MACS2`).

*Notes:* `ChrZ` and `ChrW` denote the Z and W chromosome identifiers in each phased assembly and should be replaced with the actual sequence IDs before running. 

## Supporting Data

Intermediate and supporting data are available on Figshare:
https://doi.org/10.6084/m9.figshare.35443852
