# Regional networks mask local erosion

Code and data to reproduce every result, figure and table of the article by
Nicolàs Merino, Miguel B. Araújo and Núria Galiana.

Regional interaction networks pool interactions recorded across many sites. An interaction stays
in the regional network as long as it is recorded at least at one remaining site, so regional
networks can look intact while the local interactions that make them up are being lost. Using ten
multi-site plant–pollinator and host–parasitoid datasets, the analyses measure this
regional–local gap under random site removal and trace it to how unevenly interactions are
supported across sites.

> **Before release:** add the article citation, and remove `_verify/` (temporary checks against
> the earlier analysis code).

## Quick start

Requires Julia 1.12 (developed with 1.12.5). All package versions are pinned in `Manifest.toml`.

```
julia --project=. -e "using Pkg; Pkg.instantiate()"
julia --project=. run_all.jl
```

`run_all.jl` runs each step below in order, in its own Julia process, and stops at the first error.
A full run takes about 8 minutes on a desktop computer (the longest steps, about a minute each,
are the known-link null, the degree-distribution fits, the Appendix 1 total-support analysis and
the figures); per-step times are written to `results/run_all_log.csv`. To run only some steps, pass
part of their path, e.g. `julia --project=. run_all.jl appendix1` or `... run_all.jl figures`.
Every step can also be run on its own (`julia --project=. analysis/02_retention.jl`), provided the
steps it reads from have been run.

All randomness uses fixed seeds, so reruns give identical results. All paths are relative to the
repository root.

## Layout

```
data/
  raw/            original files of the ten datasets, unchanged (SHA-256 in data/checksums.csv)
  standardised/   five long tables used by every analysis (built by analysis/00_standardise.jl)
  README.md       sources, schema, and how each raw file is read
src/              shared code (module RegionalNetworks)
analysis/         numbered analysis scripts; each writes to results/<topic>/
analysis/appendix1/   Appendix 1
figures/          build_figures.jl → figures/output/
results/          all outputs as CSV (created by the scripts)
run_all.jl        runs everything in order
```

## Pipeline

| Step | Reads | Writes | Used for |
|---|---|---|---|
| `analysis/00_standardise.jl` | `data/raw/` | `data/standardised/` | all analyses |
| `analysis/01_networks.jl` | standardised tables | `results/networks/` | co-occurring pairs, local support K |
| `analysis/02_retention.jl` | networks | `results/retention/` | Fig. 1, Fig. 2 |
| `analysis/03_skewness.jl` | networks, occurrences | `results/skewness/` | Fig. 3B |
| `analysis/04_known_link_null.jl` | networks | `results/known_link_null/` | Fig. 3C–D |
| `analysis/05_removal_orders.jl` | sites | `results/removal/` | random removal orders for 06 and 07 |
| `analysis/06_species_level.jl` | networks, removal orders | `results/species/` | Fig. 4B–C, Fig. S1 |
| `analysis/07_degree_distributions.jl` | networks, removal orders | `results/degree/` | Fig. 4A, Fig. S2, SI tables |
| `analysis/08_reported_numbers.jl` | all of the above | `results/reported_numbers.csv` | numbers quoted in the main text |
| `analysis/appendix1/01_single_p.jl` | networks | `results/appendix1/single_p*.csv` | Appendix 1: single interaction probability |
| `analysis/appendix1/02_pair_variable.jl` | networks | `results/appendix1/pair_variable.csv` | Appendix 1: beta-binomial and two-class models |
| `analysis/appendix1/03_singleton_geometric.jl` | networks | `results/appendix1/singleton_geometric_*.csv` | Appendix 1: s, r fit and transfer |
| `analysis/appendix1/04_total_support.jl` | networks | `results/appendix1/total_support*.csv` | Appendix 1: observed vs estimated total support |
| `analysis/appendix1/05_support_families.jl` | networks | `results/appendix1/support_families.csv` | Appendix 1: distribution families of K |
| `analysis/appendix1/06_reported_numbers.jl` | appendix1 results | `results/appendix1/reported_numbers.csv` | numbers quoted in Appendix 1 |
| `figures/build_figures.jl` | results | `figures/output/` | all figures and SI tables |

Each script starts with a header describing its method and every output file.

## Figures and tables

| Output | Content | Data from |
|---|---|---|
| `Figure1.png` | Conceptual retention of species, regional links and local support | `results/retention/curves.csv` (equal-dataset means; curvature exaggerated for display) |
| `Figure2.png` | A retention curves; B distribution of K; C support classes; D mean gap | `results/retention/` |
| `Figure3.png` | A skewness cartoon; B skewness of occupancy, co-occurrence and K; C–D known-link null | `results/skewness/`, `results/known_link_null/summary.csv` |
| `Figure4.png` | A Garraf PP2 consumer degree CCDF; B partners lost; C composition of still-connected species | `results/degree/ccdf_garraf_pp2.csv`, `results/species/` |
| `FigureS1.png` | Mean local support vs number of regional partners | `results/species/support_vs_degree.csv` |
| `FigureS2.png` | Selected degree-distribution family at 0, 40, 80% removal | `results/degree/summary_proportions.csv` |
| `TableS_reference.png` | Selected family, parameters and KS test per dataset and removal level | `results/degree/selected.csv` |
| `TableS_AIC.png` | AIC of all four families per dataset and removal level | `results/degree/fits.csv` |

## Numbers in the text

Every number quoted in the main text is recomputed in `results/reported_numbers.csv`, and every
number in Appendix 1 in `results/appendix1/reported_numbers.csv`, each with the file it comes from.

## Methods in brief

- **Local support (K)** of a regional link: number of sites where the interaction was recorded.
  **Co-occurrence (n)**: number of sites where both species were recorded.
- **Retention under site removal** is computed exactly. A link with support K survives the random
  removal of m of N sites with probability 1 − C(m, K)/C(N, K); local support declines as 1 − m/N.
  The **gap** is regional minus local retention, averaged over m = 0…⌊0.8N⌋.
- **Known-link null model** (`src/known_link_null.jl`): the observed total support M is
  redistributed among the observed links, each link receiving between 1 and n sites, uniformly over
  all such allocations (exact conditional sampler; 5,000 draws per dataset).
- **Species-level and degree analyses** use 100 random removal orders per dataset
  (`results/removal/removal_orders.csv`). Degree distributions are fitted by maximum likelihood to
  four families and compared by AIC weights, with parametric-bootstrap KS tests
  (`src/degree_families.jl`).
- **Appendix 1** models are described in `src/support_models.jl` and the script headers.

## Licence

Code: MIT ([`LICENSE`](LICENSE)). Data: terms of the original publications, cited in
[`data/README.md`](data/README.md).

## Data

See [`data/README.md`](data/README.md) for the sources, the standardised schema, how each raw file
is read, and known issues in the original data.
