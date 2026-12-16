# Perturb Seed Reproducibility

## Overview

This repository contains scripts and data to reproduce figures from the preprint: **"Systematic identification of seed-driven off-target effects in Perturb-seq experiments"**

## Repository Structure

- **`scripts/`** — Jupyter notebooks organized by associated figure
- **`data/`** — Gzipped outputs for analyzed GWPS datasets and Excel sheets with CRISPR screen results used in Extended Data Figure 4

## Installation

Clone the repository and create the conda environment from the provided `environment.yml`:

```bash
git clone https://github.com/AustinHartman/perturb_seed_reproduce.git
cd perturb_seed_reproduce

# Create and activate the conda environment
conda env create -f environment.yml
conda activate vcp
```

For regenerating the plots in extended data figure 1 and extended data figure 6, DESeq2 is required. R version 4.5.0 and DESeq2 version 1.50.2 were used.

All analyses were performed on a GCP machine with 256 GB of memory and 32 CPUs.

## Resources

- 📄 [Read the preprint](https://www.biorxiv.org/content/10.64898/2026.03.27.714658v2)
- 🔧 [GitHub repository for off-target candidate generation](https://github.com/AustinHartman/perturb_seed)
- 🌐 [Web-app to query guides for seed alignments near transcription start sites](https://crispr-seed-finder.vercel.app/)

## Data & Contact

Input data for each plot includes the AnnData object. See the preprint's data availability section for download links.

For additional output files or scripts feel free to email me at [hartmana@stanford.edu](mailto:hartmana@stanford.edu).
