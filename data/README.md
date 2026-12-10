# Data

Ten bipartite interaction datasets, each recorded at multiple sites. Five are plant–pollinator
networks (Nahuel, Gottin PP, Garraf PP, Garraf PP2, Montseny) and five host–parasitoid networks
(Quercus, Salix–Galpar, Gottin HP, Garraf HP, Olot). Throughout, the two guilds are called
**consumers** (pollinators, parasitoids) and **resources** (plants, hosts).

The collection is the one analysed by Galiana et al. (2024), *Power laws in species' biotic
interaction networks can be inferred from co-occurrence data*, Nature Ecology & Evolution,
https://doi.org/10.1038/s41559-023-02254-y (data and code: https://doi.org/10.5281/zenodo.8402455).
Original sources of each dataset are cited there.

The repository licence (MIT) covers code only. The data remain under the terms of their original
publications; please cite the original sources below when using them.

> **Before public release:** confirm redistribution terms for the raw files with the data holders.

## Sources

Dataset assignments follow the Methods of Galiana et al. (2024). The two Garraf studies
([2], [3]) are cited there together for both the plant–pollinator (Garraf PP, Garraf PP2) and the
host–parasitoid (Garraf HP) data. Gottin HP has no separate citation there; it comes from the same
study as Gottin PP ([5]).

| Dataset | Interaction | Habitat and region (as in Galiana et al. 2024) | Source |
|---|---|---|---|
| Montseny | plant–pollinator | forests, Montseny Natural Park (Catalonia) | [1] |
| Garraf PP, Garraf PP2 | plant–pollinator | Mediterranean shrublands, Garraf (Catalonia) | [2], [3] |
| Garraf HP | host–parasitoid | Mediterranean shrublands, Garraf (Catalonia) | [2], [3] |
| Nahuel | plant–pollinator | temperate forest, Argentinian Patagonia | [4] |
| Gottin PP, Gottin HP | plant–pollinator, host–parasitoid | calcareous grasslands, central Germany | [5] |
| Olot | host–parasitoid | natural park of Olot (Catalonia) | [6] |
| Quercus | host–parasitoid (oak gallers) | temperate forest, Finland | [7] |
| Salix_Galpar | host–parasitoid (willow gallers) | latitudinal gradient, Italy to northern Norway | [8] |

1. Hernández-Castellano, C., Rodrigo, A., Gómez, J.M. et al. (2020). A new native plant in the
   neighborhood: effects on plant–pollinator networks, pollination, and plant reproductive success.
   *Ecology* 101, e03046. https://doi.org/10.1002/ecy.3046
2. Reverté, S., Bosch, J., Arnan, X. et al. (2019). Spatial variability in a plant–pollinator
   community across a continuous habitat: high heterogeneity in the face of apparent uniformity.
   *Ecography* 42, 1558–1568. https://doi.org/10.1111/ecog.04498
3. Torné-Noguera, A., Arnan, X., Rodrigo, A. et al. (2020). Spatial variability of hosts,
   parasitoids and their interactions across a homogeneous landscape. *Ecology and Evolution* 10,
   3696–3705. https://doi.org/10.1002/ece3.6158
4. Vázquez, D.P. & Simberloff, D. (2003). Changes in interaction biodiversity induced by an
   introduced ungulate. *Ecology Letters* 6, 1077–1083. https://doi.org/10.1046/j.1461-0248.2003.00534.x
5. Grass, I., Jauker, B., Steffan-Dewenter, I. et al. (2018). Past and potential future effects of
   habitat fragmentation on structure and stability of plant–pollinator and host–parasitoid
   networks. *Nature Ecology & Evolution* 2, 1408–1417. https://doi.org/10.1038/s41559-018-0631-2
6. Osorio, S., Arnan, X., Bassols, E. et al. (2015). Local and landscape effects in a
   host–parasitoid interaction network along a forest–cropland gradient. *Ecological Applications*
   25, 1869–1879. https://doi.org/10.1890/14-2476.1
7. Kaartinen, R. & Roslin, T. (2011). Shrinking by numbers: landscape context affects the species
   composition but not the quantitative structure of local food webs. *Journal of Animal Ecology*
   80, 622–631. https://doi.org/10.1111/j.1365-2656.2011.01811.x
8. Kopelke, J.-P., Nyman, T., Cazelles, K. et al. (2017). Food-web structure of willow-galling
   sawflies and their natural enemies across Europe. *Ecology* 98, 1730.
   https://doi.org/10.1002/ecy.1832

The ten datasets were compiled in Galiana, N., Lurgi, M., Bastazini, V.A.G. et al. (2022).
Ecological network complexity scales with area. *Nature Ecology & Evolution* 6, 307–314.
https://doi.org/10.1038/s41559-021-01644-4, and analysed together in Galiana et al. (2024),
*Nature Ecology & Evolution* 8, 209–217, https://doi.org/10.1038/s41559-023-02254-y.

## Layout

```
data/
├─ raw/            original files, unchanged (39 files, 3.3 MB)
├─ checksums.csv   SHA-256 of every file in raw/, checked on every run
├─ synonyms.csv    species labels merged as one taxon, with the reason for each
└─ standardised/   five tables used by all analyses, built by analysis/00_standardise.jl
```

`analysis/00_standardise.jl` is the only script that reads `raw/`. Rerunning it rewrites
`standardised/` byte for byte.

## Standardised tables

All five tables are long-format CSVs covering all ten datasets; filter by `dataset`.

| File | One row is | Columns |
|---|---|---|
| `datasets.csv` | a dataset | `dataset`, `system`, `consumer_guild`, `resource_guild`, `region`, `n_sites`, `n_consumers`, `n_resources`, `n_links`, `raw_files` |
| `sites.csv` | a sampled site | `dataset`, `site`, `site_original` |
| `species.csv` | a species in one guild of a dataset | `dataset`, `species`, `guild`, `species_original`, `synonyms` |
| `occurrences.csv` | a species recorded at a site | `dataset`, `site`, `species`, `guild`, `evidence`, `uncertain`, `source` |
| `interactions.csv` | an interaction recorded at a site | `dataset`, `site`, `consumer`, `resource` |

- Records are binary: an interaction either was or was not recorded at a site. Counts in the raw
  files (visits, nest cells, galls) are not used.
- Counts in `datasets.csv` exclude uncertain occurrences. `n_links` is the number of distinct
  consumer–resource pairs (regional links).
- **Co-occurrences are not stored.** A consumer and a resource co-occur at a site when both have
  an occurrence there; analyses derive them from `occurrences.csv`.
- A species identifier is unique within a dataset and guild. The same identifier in the two guilds,
  or in two datasets, is not assumed to be the same species.

### Occurrence evidence

| `evidence` | Meaning | `uncertain` | Rows |
|---|---|---|---:|
| `interaction` | the species has at least one recorded interaction at the site | false | 9,263 |
| `unparasitised_host` | host recorded at the site without parasitism (Quercus `Unpar` column; Garraf HP and Olot host rows with no parasitoid) | false | 321 |
| `host_in_trap_nest` | host with occupied trap-nest cells at the site (Gottin HP) | false | 308 |
| `reared_gall` | galler reared at a site where at least one parasitoid was reared (Salix–Galpar) | false | 171 |
| `insect_without_plant` | insect recorded without a plant identity (Gottin PP) | **true** | 474 |
| `plant_without_visits` | plant listed in a site sheet with no recorded visit (Garraf PP2, Montseny) | **true** | 5 |

When a species has several kinds of record at a site, the table keeps the first applicable row
above. **All analyses use only occurrences with `uncertain == false`.** Uncertain records are kept
so that this decision is visible and can be reversed.

Occurrences come from interaction records and from explicit non-interaction records. They are not
independent presence surveys: a species that was present but neither interacted nor was listed is
absent from the data.

## How the raw files are read

| Dataset | Raw file(s) | Site | Reading |
|---|---|---|---|
| Quercus | `Quercus/Web<tree> 2006 Kaartinen.xlsx`, sheet `Sheet1`; trees from `metadata.csv` (first 22) | oak tree | hosts in rows, parasitoids in columns; the `Unpar` column gives unparasitised hosts |
| Nahuel | `Nahuel/vaz_*_matr_f.txt` (8 files) | file | tab-separated matrix, pollinators in rows; species are named `Plant<i>`, `Pol<j>` by position |
| Salix–Galpar | `Salix/Salix_webs.csv` | `site` column | one row per gall sample; columns 25 onwards give reared parasitoids (codes in the `RPAR` row) |
| Gottin HP | `Gottin/host_para_all_interactions.csv` | `Site` | host `Genus.Species` × each named parasitoid (`P1`, `P2`, `P3.Species.Genus`), interaction when its `cells` > 0 |
| Gottin PP | `Gottin/plant_poll_all_interactions.csv` | `Site` | plant `P.Genus.Species` × insect `Genus.Species` |
| Garraf HP, Garraf PP, Olot, Montseny | `Garraf-Montseny-Olot/<name>.xlsx` | sheet (the first and last sheets are not sites) | resources in rows, consumers in columns; Montseny codes are prefixed `Plant-` / `Pol-` |
| Garraf PP2 | `Garraf-Montseny-Olot/garraf-pp-2.xlsx` | sheet (all) | pollinators in rows, plants in columns |

Common rules: any non-zero, non-missing cell is an interaction; unnamed rows and columns are
dropped; sites with no interaction are not sampled sites.

**Identifiers.** Spreadsheet column headers are converted as R's `make.names` does (characters
other than letters, digits, `.` and `_` become `.`; duplicate headers get `.1`, `.2`). This
is how the identifiers used by Galiana et al. (2024) and in this article were created, so the
conversion is kept for reproducibility. The label as written in the file is in
`species.csv:species_original` (310 identifiers differ from their label).

## Data issues and how they are handled

1. **Duplicate species labels (merged).** In Garraf HP and Olot the same taxon is sometimes written
   differently on different site sheets: spacing or underscores (`Anthrax anthrax` /
   `Anthrax_anthrax`), a missing dot (`Dipogon sp.1` / `Dipogon sp1`), capitalisation
   (`Hy. Communis` / `Hy. communis`), misspellings (`Chrisis_ignita`, `Coelyoxis echinata`,
   `Hy. Taenoliatus`), or annotations (`Trypoxylon figulus (suma 2)`). The labels occur at different
   sites, and the Olot `INFO` sheet maps several of them to one species. The 25 merges are listed
   with their reasons in `synonyms.csv` and applied by `analysis/00_standardise.jl`;
   `species.csv:synonyms` lists the labels merged into each species. Similar labels that are
   distinct taxa are not merged: numbered morphospecies (`Omalus sp.1` / `Omalus sp.2`), different
   species (`Osmia bicornis` / `Osmia tricornis`, `Fumana laevipes` / `Fumana laevis`), Olot
   `diptergr` / `dipterpt` (two Sarcophagidae in the `INFO` sheet), and Garraf PP `Mosca_1` /
   `Musca_1` (each at one site; no evidence they are the same). Merging reduces Garraf HP from 89 to
   73 regional links (38 to 26 consumers, 49 to 42 hosts) and Olot from 92 to 82 links (39 to 33
   hosts).
2. **Second and third parasitoids in Gottin HP (now read).** A trap nest can contain up to three
   parasitoid species. All three columns are read (64 records name a second parasitoid, 1 a third),
   adding two regional links (108 to 110).
3. **One extra link in Galiana et al. (2024) for Garraf HP and Olot (resolved).** Their degree
   tables have one more link in each dataset (*Sapyga quinquepunctata* × *Ancistrocerus
   longispinosus*; *Trichrysis cyanea* × *Passaloecus* spp.). In both cases the cell is empty in one
   site sheet (Garraf HP `plot19`, Olot `plot421`) and 0 in every other sheet, including the
   workbook's own `metaweb` sheet. Empty cells are read here as no interaction.
4. **Parasitised nests without a parasitoid name (Gottin HP).** 23 records have parasitised cells
   but no parasitoid name. They cannot be assigned to a consumer and are not interactions; the host
   is still recorded as present (`host_in_trap_nest`). An earlier loader turned them into a
   fictitious consumer `V1`.

Because of 1 and 2, results for Garraf HP, Olot and Gottin HP differ slightly from those of the
earlier analysis code, which read the labels as distinct species and only the first Gottin HP
parasitoid.
