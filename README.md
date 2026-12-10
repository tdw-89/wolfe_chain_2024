# Epigenetic components of paralog evolution in *D. discoideum*

Analysis code for the *D. discoideum* / human paralog manuscript. Data are read from and written to
`../../dicty_data` (relative to this directory).

## Running

```sh
./run_analysis.sh
```

runs everything from the TE annotations to the statistics and figures, in dependency order. Set up the
Julia environment once with `julia --project=. -e 'using Pkg; Pkg.instantiate()'` (exact versions in
`Manifest.toml`; `setup_environment.jl` shows how it was built). It needs Julia (the project in this directory), R with `dunn.test`, `jsonlite`, `ComplexUpset`, `ggplot2` and
`karyoploteR`, Python 3, bedtools (`$BEDTOOLS`, then `PATH`, then `~/Documents/bedtools2/bin`) and Quarto.
The versions used for the manuscript are in `software_versions.txt`.

Scripts can also be run one at a time with `julia --project=. <script>.jl [stage] [--yn00]`:

- `stage`: life-cycle stage, `All` (default), `V`, `M` or `F`. `All` averages the vegetative, mound and
  fruiting-body samples (ChIP-seq) and the streaming, mound and fruiting-body samples (ATAC-seq).
- `--yn00`: order pairs within an LCA level by YN00 dS (`old_pairs_with_new_ds_{dicty,human}.csv`) instead of
  Ensembl Compara dS, for the comparison of the two estimates; pairs without a YN00 estimate are left out. Output files get a `_yn00` (stats) or `_newds` / `_new_ds` (intermediate
  files) suffix. The manuscript uses Ensembl Compara dS.

Permutation tests use a fixed seed (set in `prelude.jl`).

## Duplicate age

Paralog pairs (one reciprocal best hit per gene, from `paralog_filt.jl` / `human_paralog_filt.jl`) are grouped
by duplicate age rather than by raw dS (`duplicate_age.jl`). Each pair is ordered, youngest first, by

1. the depth of its Ensembl "last common ancestor" (LCA) along the species' lineage, most recent first
   (*D. discoideum*: 7 levels, Eukaryota to *D. discoideum* AX4; human: 22 levels, Opisthokonta to *Homo sapiens*),
2. Ensembl Compara dS within an LCA level, then dN.

This is the ordering used for the zebrafish/stickleback and primate analyses (BioinfoTools2 `rank_by_age`), with
the Ensembl LCA in place of the OrthoFinder species-tree node. Saturated dS only orders pairs within one LCA
level, so every pair is analysed (no dS cutoff). The rank has no ties, so deciles of it (`AgeDecile`, 1 = youngest)
are always equal-sized; the regressions use the rank scaled to 0–1 (`AgeScaled`). Because old pairs are many and
young ones few, deciles cover very unequal spans of time (in human, deciles 4–10 all predate jawed vertebrates);
`figS13` shows how the deciles are made up and `figS_age_lca` shows signal by LCA level.

## Statistics

Every statistic reported in the manuscript is written to `../../dicty_data/stats/`:

| File | Contents | Produced by |
|---|---|---|
| `gene_counts.csv`, `genes_overlapping_te.csv` | Gene counts and genes overlapping a TE (Table 1) | `gene_counts.jl` |
| `te_genome_fraction.csv` | Non-redundant TE bases by class (Table 1) | `te_genome_fraction.sh` |
| `te_coverage_human_annotations.csv` | Summed human TE annotation lengths (overlaps counted twice) | `te_distance_human.jl` |
| `h3k9me3_te_overlap.csv` | H3K9me3 / TE overlap and permutation test | `h3k9me3_te_dist.py` |
| `te_gene_expression.csv` | TE vs non-TE gene expression (Fig S2) | `gene_type_expression.jl` |
| `enrichment_vs_expression_<stage>.csv` | Correlations and Kruskal–Wallis tests, expression (Table 2) | `enrichment_vs_expression.jl` |
| `enrichment_vs_ds_<stage>[_yn00].csv` | Spearman correlation with age rank and Kruskal–Wallis tests across age deciles (Table 2) | `enrichment_vs_ds.jl` |
| `enrichment_by_lca_dicty.csv` | Kruskal–Wallis tests across LCA groups | `enrichment_vs_ds.jl` |
| `enrichment_vs_ds_human[_yn00].csv`, `enrichment_by_lca_human.csv` | Human H3K9me3 vs duplicate age | `enrichment_vs_ds_human.jl` |
| `kruskal_wallis_by_ds.csv`, `*_dunn.csv` | Kruskal–Wallis and Dunn's tests by age decile (Fig 3, Table S1) | `dunns_test.R` |
| `expression_vs_ds*[_yn00].csv` | Expression vs duplicate age: tests (including the trend after decile 1), decile summaries, paralogs vs singletons (Fig 3) | `expression_vs_ds.jl` |
| `low_ds_paralogs*.csv` | Youngest paralogs (age deciles 1–2) with vs without H3K9me3 (Fig 4) | `low_ds_paralogs.jl` |
| `te_density_tests.csv` | TE density by paralog and H3K9me3 status | `enrichment_vs_te_dist.jl` |
| `te_tests_human_TE.csv` | Human TE distance, overlap and triplosensitivity tests (Table 4) | `enrichment_vs_te_dist_human.jl` |
| `dosage_vs_age_human.csv`, `ptriplo_k9_by_age_decile_human.csv` | pTriplo vs duplicate age, and pTriplo by H3K9me3 status adjusted for and within age deciles | `enrichment_vs_te_dist_human.jl` |
| `mlr_<stage>_<ensembl\|yn00>[_model\|_vif].csv` | Regression of duplicate age (scaled age rank) on chromatin features (Table 3, VIF table, per-stage tables) | `mlr_dicty.jl` |
| `pca_regression_<stage>[_model].csv` | Principal component regression of duplicate age | `pca_dicty.jl` |

`latex_tables.jl` turns these into LaTeX table rows (Tables 2, 3, S1 and the VIF, per-stage regression and
PC regression tables) in `../../dicty_data/stats/latex/`.

## Figures

Manuscript figures are written as vector PDF to `../../dicty_data/figures/`, named as in the manuscript
(`fig1.pdf` … `figS17.pdf`):

| Figures | Produced by |
|---|---|
| 1, 2, 3, 5, S3–S5, S7–S9, S13, `figS_age_lca` (signal by LCA level; not yet numbered) | `make_figures.jl` |
| 4 | `low_ds_upset.R` |
| S1 | `karyoplot_dicty.R` |
| S2 | `gene_type_expression.jl` |
| S6, S11 | `enrichment_vs_te_dist.jl` |
| S10 | `expression_vs_ds.jl` |
| S12 | `enrichment_vs_te_dist_human.jl` |
| S14 | `mlr_dicty.jl` |
| S15–S17 | `pca_dicty.jl` |

The shared style (fonts, colours, sizes) is in `figure_style.jl`. Exploratory HTML plots are also written
to `../../dicty_data/` and `../../dicty_data/saved_figures/`.

## Data

All scripts read from and write to `../../dicty_data`. Its contents come from three places.

**Public sources** (paths relative to `dicty_data`):

| Data | Source | Path |
|---|---|---|
| *D. discoideum* AX4 genome, GFF3, CDS | Ensembl Protists release 52 | `AX4/genome_ver_2_7/ensembl_52/` |
| *D. discoideum* paralogs (BioMart export) | Ensembl Protists release 52 | `AX4/genome_ver_2_7/biomart/genes_v52/d_disc_paralogs_biomart_ensembl_protist_ver_52.txt` |
| Annotated TE genes | dictyBase | `blacklists/` in this repository |
| Raw ChIP-seq, ATAC-seq and RNA-seq reads | BioProject PRJNA565988 (Wang et al. 2021; GEO accessions in Table S6) | processed below |
| Human genome annotation, CDS, paralogs (BioMart export) | Ensembl 99 (GRCh38) | `mammals/primates/h_sapiens/Ensembl_99/` |
| Human H3K9me3 peaks (EN-TEx) | ENCODE, 16 files listed in Table S6 | `mammals/primates/h_sapiens/ENCODE_histone_mods/` |
| Human repeats | UCSC RepeatMasker track, GRCh38 | `mammals/primates/h_sapiens/GRCh38_UCSC_rmsk.tsv.gz` |
| Dosage-sensitivity predictions | Collins et al. 2022, supplementary table | `mammals/primates/h_sapiens/NIHMS1819123-supplement-14-dosage-sensitivity-predictions.csv` |
| GENCODE v19 GTF, GRCh37 to GRCh38 chain | GENCODE, Ensembl | `mammals/primates/h_sapiens/` (for `grch37_lift_over.R`) |

**Processed data** (not in this repository; available from the authors on request):

- Peak calls: `wang_et_al/processed/run_1_ensembl52/idr_filt_*.narrowPeak` (ChIP-seq) and
  `wang_et_al/processed/run_2_ensembl52/idr_filt_*_ATAC.narrowPeak` (ATAC-seq, with `run_notes.txt`).
- Expression (kallisto, normalized TPM): `wang_et_al/RNA/kallisto_output_ensembl52/normalized_tpm_gene_names.tsv`
  and `wang_et_al/RNA/kallisto_output_2/normalized_tpm_gene_names_old.tsv`.
- TE annotation: `rm_genomes/ensembl_52/full/results_v3/onecodetofindthemall/`.
- Copy-number-adjusted expression: `filtered/expr_data_filt_adj.tsv`, made by `cnv_adj.jl` from the input-DNA
  coverage computed by `counts_per_base.jl` (set `INPUT_BAM_DIR`); the input-DNA BAM files are available on request.
- YN00 dS for the comparison with Ensembl Compara dS (`--yn00` runs only): `old_pairs_with_new_ds_dicty.csv`,
  `old_pairs_with_new_ds_human.csv`.
- For convenience: the gene ID lists and chromosome lengths derived from the references, `blacklist_with_tes.csv`,
  the outputs of the filtering scripts below (`filtered/`) and of `grch37_lift_over.R` (`lift_over_data_*.csv`).

**Made by this repository** when `run_analysis.sh` runs: everything else (TE densities and distances, cached
enrichment results in `julia_serialized/`, statistics, figures).

## Upstream processing

| Step | Code |
|---|---|
| ChIP-seq and ATAC-seq trimming, alignment, de-duplication, MACS3 peak calls and IDR filtering | https://github.com/tdw-89/ChIPseqPipeline (ATAC-seq parameters in `run_notes.txt`, see above) |
| RNA-seq trimming (Trim Galore) and quantification (kallisto) | default settings, as described in the Methods |
| TE annotation (RepeatModeler2, RepeatMasker, One Code to Find Them All) | https://github.com/tdw-89/te_pipeline |
| YN00 dS (comparison only) | https://github.com/tdw-89/divergence |

Inputs prepared by scripts in this repository but not run by `run_analysis.sh`: the paralog and singleton
lists (`paralog_filt.jl`, `human_paralog_filt.jl`), filtered expression (`expr_data_filt.jl`), the lifted-over
dosage-sensitivity predictions (`grch37_lift_over.R`), the copy-number adjustment (`counts_per_base.jl`,
`cnv_adj.jl`) and the YN00 dS tables (`ds_dist_comparison.qmd`).

## Other scripts

- `enrichment_exons.jl`, `h3k9me3_dist_humans.jl`: human H3K9me3 coverage of TEs, genes and exons (Results,
  human H3K9me3 paragraph).
- Exploratory analyses not reported in the manuscript: `average_peaks_human.jl`, `dup_encode_blacklist_overlap.R`,
  `karyoplot_human.R`, `low_ds_paralogs_humans.jl`, `te_dist_humans_model.R`, `te_type_enrichment_human.jl`,
  `welchs_anova.R`.
