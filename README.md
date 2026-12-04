# Fertilization intensifies the microbial ecological loop across grassland trophic compartments

All analyses are in `analysis.R` and are run top to bottom. Later sections reuse objects from
earlier ones; see "Section dependencies" below.

## Folder structure

```
.
├── analysis.R
├── README.md
├── data/
│   ├── physeq2492.RDS
│   ├── soilNutrient_sgm.csv
│   ├── pca_export.csv                      (optional, see below)
│   ├── drep2602_relAb.csv
│   └── kegg2492_out70/
│       ├── MAG_completeness_thresholded.tsv
│       ├── Ecosystem_Level2_functional_profile.tsv
│       ├── Ecosystem_Level3_functional_profile.tsv
│       ├── MAG_Level3_relative_abundance.tsv
│       ├── MAG_Level3_counts_completeness_thresholded.tsv
│       └── kegg70_corrected/
│           ├── MAG_module_completeness_PRIMARY.tsv
│           ├── MAG_module_completeness_SECONDARY.tsv
│           └── MAG_KO_trait_fraction.tsv
└── output/                                 (created by the script)
```

## Required input files

| File | Content / required columns | Used in section |
|---|---|---|
| `physeq2492.RDS` | phyloseq object. `otu_table`: MAG relative abundance. `tax_table`: must contain `phylum`, `family`, `genus`, `species`; **column 8 must be the MAG ID** (identical to `taxa_names`). `phy_tree`: MAG tree (needed for weighted UniFrac and the tree figure). `sample_data`: `SampleID`, `plot`, `treatment` (Control, Biogas, Cow, Pig), `type` (Soil, Rhizosphere, Endosphere, Earthworm, Vole, Flower, Bumblebee), `sampling_round`, `seqDepth`, `nMAGs` | all |
| `soilNutrient_sgm.csv` | One row per plot (or plot × round) with `plot`, `Nitrate_NO3`, `P`, `K`, `orgNitrogen` | 5 (only if `pca_export.csv` is missing) |
| `pca_export.csv` | `pair_id` (= `plot_samplingRound`), `plot`, `treatment`, `nutrient_PC1_macro` | 5, 9, 10, 11 |
| `drep2602_relAb.csv` | MAG × sample relative abundance (rows = MAGs, columns = SampleIDs) | 6 (RLQ, pathway MAG counts) |
| `kegg2492_out70/MAG_completeness_thresholded.tsv` | First column = MAG IDs with ≥70% completeness | 6 |
| `kegg2492_out70/Ecosystem_Level2_functional_profile.tsv` | Sample × KEGG Level2 abundance, rownames = SampleID | 6–9 |
| `kegg2492_out70/Ecosystem_Level3_functional_profile.tsv` | Sample × KEGG Level3 abundance | 6 |
| `kegg2492_out70/MAG_Level3_relative_abundance.tsv` | MAG × KEGG Level3 | 6 (RLQ) |
| `kegg2492_out70/MAG_Level3_counts_completeness_thresholded.tsv` | MAG × KEGG Level3 counts | 6 (pathway MAG counts) |
| `kegg70_corrected/MAG_module_completeness_PRIMARY.tsv` | MAG × 23 primary modules (% completeness), ordered as 6 Carbon, 7 Nitrogen, 6 Sulfur, 4 DMSP | 10, 11 |
| `kegg70_corrected/MAG_module_completeness_SECONDARY.tsv` | MAG × secondary-metabolism modules (%) | 10, 11 |
| `kegg70_corrected/MAG_KO_trait_fraction.tsv` | MAG × KO-based trait fractions (0–1) | 10, 11 |

## Data frames that were missing or undefined in the original scripts

These objects were used but never created. Please check that the replacements match what you used
for the published figures.

| Object | Needed for | What to provide / check |
|---|---|---|
| `colors_fer` | almost all treatment-coloured plots | Defined in Section 0 with placeholder hex codes; replace with your palette (names: Control, Biogas, Cow, Pig) |
| `colors_ftc` | Procrustes overlays, ordination plots | Defined as `c(colors_fer, colors_tc)` (treatment + compartment colours) |
| `pca_export` | Community SEM, functional SEM, CWM/FR/DRQ models with `nutrient_PC1_macro` | Provide `data/pca_export.csv`. The fallback build from `soilNutrient_sgm.csv` assigns the same PC1 to all rounds of a plot; only use it if that is intended |
| `soil_axis1`, `rhizosphere_axis1`, … (community-only SEM table) | Section 5 SEM | No builder existed in the original. `build_axis_table_taxo()` now builds them from per-compartment PCoA (Bray–Curtis, unfiltered MAG set). If your published SEM used Aitchison or the completeness-filtered set, change it there |
| `sem_table[-(34:39), ]` | Sections 5 and 9 | Hard-coded row removal from the original. Row positions depend on join order, so confirm the same `pair_id`s are being dropped (better: replace with a filter on `pair_id`) |
| `physeq_list_paired` for taxonomic Procrustes | Section 4 | Originally only defined later (from the completeness-filtered object). Section 4 now builds it from the **unfiltered** `physeq2492`; Section 6 rebuilds it from the filtered object. Swap if your published Procrustes used the filtered set |
| `processing_order` | Section 3 MaAsLin3 | Set to `sample_types` |
| `rlq_res` | Section 10 RLQ/fourth-corner (optional) | Was used before being defined; now built first |
| `maaslin3_combined_abundance.csv` | Section 3 onward (optional) | Written to `output/`; reload it to skip re-running MaAsLin3 |

## Section dependencies

| Section | Needs objects from |
|---|---|
| 3 MaAsLin3 → `top25_plot_df` | 0 |
| 4 Taxonomic Procrustes | 2 (`compute_distances`) |
| 5 Community SEM | 4 (`physeq_list_paired`), `pca_export` |
| 7 Taxo → function Procrustes | 5 (`pick_taxo_distance`), 6 |
| 8 Functional cross-compartment | 6, 7 (`plot_procrustes_overlay`) |
| 9 Functional SEM | 5 (`pca_export`), 6 |
| 10 Functional redundancy | 3 (`family_guide`), 5 (`pca_export`) |
| 11 MaAsLin3 + FR | 3 (`top25_plot_df`), 10 (`Q_traits`, `L`, `meta`, `FR_primary`, `FR_effective`) |

## Packages

CRAN: phyloseq (Bioconductor), vegan, ape, ade4, lme4, lmerTest, emmeans, piecewiseSEM,
tidyverse, broom, broom.mixed, ggrepel, ggpubr, patchwork, ggnewscale, RColorBrewer, scales,
cluster, compositions, ggtern.
Bioconductor: phyloseq, ggtree, maaslin3.

Notes:
- `ggtern` masks several ggplot2 functions and needs a compatible ggplot2 version. It is loaded
  only in Section 10, just before the ternary plot. If later plots fail, restart R and run
  Section 11 without loading ggtern.
- MaAsLin3 is run with `cores = 48`; lower this on smaller machines (results do not change).
- `sessionInfo()` is printed at the end of the script; save it as `sessionInfo.txt` in the repo.
