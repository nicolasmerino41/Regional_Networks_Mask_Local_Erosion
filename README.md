# Regional Networks Mask Local Erosion 🕸️🗺️🐝

<!-- Before release: add the paper link and journal, and a Zenodo DOI badge once archived. -->
[![Paper](https://img.shields.io/badge/Paper-In_preparation-lightgrey)](link_to_paper)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)
[![Julia](https://img.shields.io/badge/Julia-1.12-9558B2.svg)](https://julialang.org)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.22704967.svg)](https://doi.org/10.5281/zenodo.22704967)

Official repository for the paper:
> **"Regional networks mask the local erosion of interactions under area loss"**  
> *Nicolàs Merino, Miguel B. Araújo, Núria Galiana*  
> Journal 2027

## 📌 Overview

This repository contains all the Julia code and data needed to reproduce the analyses, figures and tables of the article *Regional networks mask the local erosion of interactions under area loss*. Using ten multi-site plant–pollinator and host–parasitoid datasets, it measures the gap between regional and local interaction loss under random site removal, compares the observed local support of interactions with a null model built on co-occurrence, follows how species of different degree fare as sites are lost, and runs the co-occurrence models of Appendix 1.

## 📓 Instructions

We want this repository to be as easy to use and transparent as possible. Everything runs straight after cloning, as long as you set up the environment (see ⚙️ Installation), and a single script reproduces the whole article:

```bash
julia --project=. run_all.jl
```

`run_all.jl` runs every step in order. All randomness uses fixed seeds, so every run gives identical results.

The code is modular, so each part is easy to find. Shared functions live in `src/`: for instance, how the raw files are read is in `read_raw.jl`, the null model is in `known_link_null.jl`, and the degree-distribution fits are in `degree_families.jl`. Each analysis script in `analysis/` does one job, writes its outputs to its own folder in `results/`, and starts with a short header explaining what it does.

Every number quoted in the main text is recomputed in `results/reported_numbers.csv`, and every number in Appendix 1 in `results/appendix1/reported_numbers.csv`, each with the file it comes from.

The `data` folder holds the original files of the ten datasets, unchanged. `data/README.md` explains where each dataset comes from, how each raw file is read, and how a few inconsistencies in the original files are handled.

## ➡️ Running order

The scripts are numbered in the order they run. The only dependencies are:

1. `analysis/00_standardise.jl` builds the tables in `data/standardised/` that every other script reads.
2. `analysis/01_networks.jl` builds the networks used by everything after it.
3. `analysis/06_species_level.jl` and `analysis/07_degree_distributions.jl` use the removal orders from `analysis/05_removal_orders.jl`.
4. The `reported_numbers` scripts and `figures/build_figures.jl` read the results of the earlier steps.

All outputs are already supplied in the repository, so you can also run any single step directly.

## 🗂️ Repository structure

```text
Regional_Networks_Mask_Local_Erosion/
├── data/
│   ├── raw/                    # Original files of the ten datasets
│   ├── standardised/           # Tidy tables used by every analysis
│   ├── synonyms.csv            # Spelling variants merged into one species
│   ├── checksums.csv
│   └── README.md               # Sources and how each file is read
├── src/
│   ├── RegionalNetworks.jl     # Loads all shared functions
│   ├── read_raw.jl
│   ├── networks.jl
│   ├── known_link_null.jl
│   ├── degree_families.jl
│   └── support_models.jl
├── analysis/
│   ├── 00_standardise.jl
│   ├── 01_networks.jl
│   ├── 02_retention.jl         # Regional–local gap (Fig. 2)
│   ├── 03_skewness.jl          # Occupancy, co-occurrence and support (Fig. 3B)
│   ├── 04_known_link_null.jl   # Null model (Fig. 3C–D)
│   ├── 05_removal_orders.jl
│   ├── 06_species_level.jl     # Generalists vs specialists (Fig. 4B–C, Fig. S1)
│   ├── 07_degree_distributions.jl  # Degree families (Fig. 4A, Fig. S2, SI tables)
│   ├── 08_reported_numbers.jl
│   └── appendix1/              # Co-occurrence models of Appendix 1
├── figures/
│   ├── build_figures.jl        # Builds every figure and SI table
│   └── output/
├── results/                    # All outputs as CSV
├── run_all.jl                  # THIS IS THE ONLY SCRIPT YOU HAVE TO RUN
├── Manifest.toml
├── Project.toml
├── LICENSE
└── README.md
```

## ⚙️ Installation (you must have Julia installed)

To set up the environment and install all dependencies:

```bash
# Clone the repository
git clone https://github.com/nicolasmerino41/Regional_Networks_Mask_Local_Erosion.git
cd Regional_Networks_Mask_Local_Erosion

# Install the exact package versions in Manifest.toml
julia --project=. -e "using Pkg; Pkg.instantiate()"

# Reproduce everything
julia --project=. run_all.jl
```

The code was developed with Julia 1.12.5.

In case needed:

- See [Julia installation](https://julialang.org/downloads/)
- See [Git installation](https://git-scm.com/install/)

## 📄 License

The code is released under the MIT License (see [`LICENSE`](LICENSE)). The data remain under the terms of their original publications, cited in [`data/README.md`](data/README.md).
