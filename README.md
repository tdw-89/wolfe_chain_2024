# Epigenetic components of paralog evolution in *D. discoideum*

Analysis code for the *D. discoideum* / human paralog manuscript. Data are read from and written to
`../../dicty_data` (relative to this directory).

## Running

```sh
./run_analysis.sh
```

runs everything from the TE annotations to the statistics and figures, in dependency order. Set up the
Julia environment once with `julia --project=. -e 'using Pkg; Pkg.instantiate()'` (exact versions in
`Manifest.toml`; `setup_environment.jl` shows how it was built). It needs Julia (the project in this
directory), R with `dunn.test`, `jsonlite`, `ComplexUpset`, `ggplot2` and `karyoploteR`, Python 3 and bedtools
(`$BEDTOOLS`, then `PATH`, then `~/Documents/bedtools2/bin`). The versions used for the manuscript are in
`software_versions.txt`.

Julia scripts can also be run one at a time, from any directory, with
`julia --project=<repo> <repo>/<folder>/<script>.jl [stage]`, where `stage` is the life-cycle stage: `All`
(default), `V`, `M` or `F`. `All` averages the vegetative, mound and fruiting-body samples (ChIP-seq) and the
streaming, mound and fruiting-body samples (ATAC-seq). R scripts must be run from the repository root.

Permutation tests use a fixed seed (set in `prelude.jl`).

## Layout

| Folder | Contents |
|---|---|
| `prelude.jl` | Included by every Julia script: activates the project, makes the repository root the working directory, loads the common packages and the code in `src/` |
| `src/` | Shared code: data paths (`paths.jl`), loading genomes, peaks and gene lists (`loading.jl`), enrichment helpers (`enrichment.jl`), regression helpers (`regression.jl`), duplicate-age ranking (`duplicate_age.jl`) and figure style (`figure_style.jl`) |
| `preprocessing/` | Filtered paralog pairs, singletons and expression, the dosage-sensitivity lift-over and the copy-number adjustment (not run by `run_analysis.sh`) |
| `te/` | TE distances and densities, H3K9me3 / TE overlap, human H3K9me3 coverage of repeats and the genome |
| `enrichment/` | Chromatin features by expression, by duplicate age, by TE density and in the youngest paralogs; human H3K9me3 in 2R ohnologs vs small-scale duplicates; human exon coverage |
| `expression/` | Expression by duplicate age, TE vs non-TE gene expression |
| `regression/` | Regression and principal component regression of duplicate age on chromatin features |
| `reporting/` | Gene counts, Dunn's tests, LaTeX table rows and the composite figures |
| `blacklists/` | The TE and blacklisted gene lists, and the scripts that made them (separate Julia project) |
| `exploratory/` | Analyses not reported in the manuscript |

## Duplicate age

Paralog pairs (one reciprocal best hit per gene, from `paralog_filt.jl` / `human_paralog_filt.jl`) are grouped
by duplicate age rather than by raw dS (`src/duplicate_age.jl`). Each pair is ordered, youngest first, by

1. the depth of its Ensembl "last common ancestor" (LCA) along the species' lineage, most recent first
   (*D. discoideum*: 7 levels, Eukaryota to *D. discoideum* AX4; human: 22 levels, Opisthokonta to *Homo sapiens*),
2. Ensembl Compara dS within an LCA level, then dN.

This is the ordering used for the zebrafish/stickleback and primate analyses (BioinfoTools2 `rank_by_age`), with
the Ensembl LCA in place of the OrthoFinder species-tree node. Saturated dS only orders pairs within one LCA
level, so every pair is analysed (no dS cutoff). The rank has no ties, so deciles of it (`AgeDecile`, 1 = youngest)
are always equal-sized; the regressions use the rank scaled to 0–1 (`AgeScaled`). Because old pairs are many and
young ones few, deciles cover very unequal spans of time (in human, deciles 4–10 all predate jawed vertebrates);
`figS13` shows how the deciles are made up and `figS_age_lca` shows signal by LCA level.

Ensembl dates most human 2R ohnolog pairs (OHNOLOGS v2) older than 2R, mostly Bilateria and Opisthokonta, so
they fill the old end of the human age rank, where dS is also saturated. `enrichment/ohnologs_human.jl` therefore
puts every pair at Gnathostomata or older in one "Ancient" bin (the younger pairs keep their deciles) and compares
the classes there; it reads the outputs of `enrichment_vs_age_human.jl` and leaves Figure 5 unchanged.

## Statistics

Every statistic reported in the manuscript is written to `../../dicty_data/stats/`:

| File | Contents | Produced by |
|---|---|---|
| `gene_counts.csv`, `genes_overlapping_te.csv` | Gene counts and genes overlapping a TE (Table 1) | `reporting/gene_counts.jl` |
| `te_genome_fraction.csv` | Non-redundant TE bases by class (Table 1) | `te/te_genome_fraction.sh` |
| `te_coverage_human_annotations.csv` | Summed human TE annotation lengths (overlaps counted twice) | `te/te_distance_human.jl` |
| `h3k9me3_te_overlap.csv` | H3K9me3 / TE overlap and permutation test | `te/h3k9me3_te_dist.py` |
| `h3k9me3_distribution_human.csv` | Fractions of human H3K9me3 bases in exons, TEs, other repeats and coding genes | `te/h3k9me3_dist_humans.jl` |
| `te_gene_expression.csv` | TE vs non-TE gene expression (Fig S2) | `expression/gene_type_expression.jl` |
| `enrichment_vs_expression_<stage>.csv` | Correlations and Kruskal–Wallis tests, expression (Table 2) | `enrichment/enrichment_vs_expression.jl` |
| `enrichment_vs_age_<stage>.csv` | Spearman correlation with age rank and Kruskal–Wallis tests across age deciles (Table 2) | `enrichment/enrichment_vs_age.jl` |
| `enrichment_by_lca_dicty.csv` | Kruskal–Wallis tests across LCA groups | `enrichment/enrichment_vs_age.jl` |
| `enrichment_vs_age_human.csv`, `enrichment_by_lca_human.csv` | Human H3K9me3 vs duplicate age | `enrichment/enrichment_vs_age_human.jl` |
| `kruskal_wallis_by_age.csv`, `*_by_age*_dunn.csv` | Kruskal–Wallis and Dunn's tests by age decile (Fig 3, Table S1) | `reporting/dunns_test.R` |
| `expression_vs_age*.csv` | Expression vs duplicate age: tests (including the trend after decile 1), decile summaries, paralogs vs singletons (Fig 3) | `expression/expression_vs_age.jl` |
| `youngest_paralogs*.csv` | Youngest paralogs (age deciles 1–2) with vs without H3K9me3 (Fig 4) | `enrichment/youngest_paralogs.jl` |
| `te_density_tests.csv` | TE density by paralog and H3K9me3 status | `enrichment/enrichment_vs_te_dist.jl` |
| `te_tests_human_TE.csv` | Human TE distance, overlap and triplosensitivity tests (Table 4) | `enrichment/enrichment_vs_te_dist_human.jl` |
| `h3k9me3_ohnologs_trend_human.csv`, `h3k9me3_ohnologs_ancient_human.csv`, `h3k9me3_ohnologs_bins_human.csv` | Human H3K9me3 by ohnolog class (ohnolog pair / SSD of an ohnolog / no ohnolog) with Gnathostomata and older collapsed into one ancient bin: trend per class, class comparisons within the ancient bin, fraction of pairs with coverage per bin | `enrichment/ohnologs_human.jl` |
| `enrichment_vs_age_human_no_ohnologs.csv` | Human H3K9me3 vs duplicate age, pairs with no ohnolog gene (deciles of that subset) | `enrichment/no_ohnologs_human.jl` |
| `ptriplo_ohnologs_human.csv`, `ptriplo_tests_human_no_ohnologs.csv` | pTriplo of ohnolog vs non-ohnolog paralog genes; the pTriplo tests of `te_tests_human_TE.csv` and `dosage_vs_age_human.csv` for all paralog genes and for non-ohnolog paralog genes | `enrichment/no_ohnologs_human.jl` |
| `dosage_vs_age_human.csv`, `ptriplo_k9_by_age_decile_human.csv` | pTriplo vs duplicate age, and pTriplo by H3K9me3 status adjusted for and within age deciles | `enrichment/enrichment_vs_te_dist_human.jl` |
| `mlr_<stage>[_model\|_vif].csv` | Regression of duplicate age (scaled age rank) on chromatin features (Table 3, VIF table, per-stage tables) | `regression/mlr_dicty.jl` |
| `pca_regression_<stage>[_model].csv` | Principal component regression of duplicate age | `regression/pca_dicty.jl` |

`reporting/latex_tables.jl` turns these into LaTeX table rows (Tables 2, 3, S1 and the VIF, per-stage regression and
PC regression tables) in `../../dicty_data/stats/latex/`.

## Figures

Manuscript figures are written as vector PDF to `../../dicty_data/figures/`, named as in the manuscript
(`fig1.pdf` … `figS17.pdf`):

| Figures | Produced by |
|---|---|
| 1, 2, 3, 5, S3–S5, S7–S9, S13, `figS_age_lca` (signal by LCA level; not yet numbered), `figS_age_no_ohnologs` (Figure 5 without ohnolog pairs; not yet numbered) | `reporting/make_figures.jl` |
| 4 | `reporting/youngest_paralogs_upset.R` |
| S1 | `reporting/karyoplot_dicty.R` |
| S2 | `expression/gene_type_expression.jl` |
| S6, S11 | `enrichment/enrichment_vs_te_dist.jl` |
| S10 | `expression/expression_vs_age.jl` |
| S12 | `enrichment/enrichment_vs_te_dist_human.jl` |
| S14 | `regression/mlr_dicty.jl` |
| S15–S17 | `regression/pca_dicty.jl` |
| `figS_ohnologs` (human H3K9me3 by ohnolog class; not yet numbered) | `enrichment/ohnologs_human.jl` |
| `figS_ptriplo_ohnologs` (pTriplo by H3K9me3 status, ohnolog and non-ohnolog genes; not yet numbered) | `enrichment/no_ohnologs_human.jl` |

The shared style (fonts, colours, sizes) is in `src/figure_style.jl`. Exploratory HTML plots are also written
to `../../dicty_data/saved_figures/`.

## Data

All scripts read from and write to `../../dicty_data` (paths in `src/paths.jl`). Its contents come from three
places.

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
| 2R ohnolog pairs, human, intermediate confidence | OHNOLOGS v2 (Singh & Isambert 2020), `hsapiens.Pairs.Intermediate.2R.txt` | `mammals/primates/h_sapiens/ohnologs/` |
| GENCODE v19 GTF, GRCh37 to GRCh38 chain | GENCODE, Ensembl | `mammals/primates/h_sapiens/` (for `preprocessing/grch37_lift_over.R`) |

**Processed data** (not in this repository; available from the authors on request):

- Peak calls: `wang_et_al/processed/run_1_ensembl52/idr_filt_*.narrowPeak` (ChIP-seq) and
  `wang_et_al/processed/run_2_ensembl52/idr_filt_*_ATAC.narrowPeak` (ATAC-seq, with `run_notes.txt`).
- Expression (kallisto, normalized TPM): `wang_et_al/RNA/kallisto_output_ensembl52/normalized_tpm_gene_names.tsv`
  and `wang_et_al/RNA/kallisto_output_2/normalized_tpm_gene_names_old.tsv`.
- TE annotation: `rm_genomes/ensembl_52/full/results_v3/onecodetofindthemall/`.
- Copy-number-adjusted expression: `filtered/expr_data_filt_adj.tsv`, made by `preprocessing/cnv_adj.jl` from
  the input-DNA coverage computed by `preprocessing/counts_per_base.jl` (set `INPUT_BAM_DIR`); the input-DNA BAM
  files are available on request.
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

Inputs prepared by the scripts in `preprocessing/` but not run by `run_analysis.sh`: the paralog and singleton
lists (`paralog_filt.jl`, `human_paralog_filt.jl`), filtered expression (`expr_data_filt.jl`), the lifted-over
dosage-sensitivity predictions (`grch37_lift_over.R`) and the copy-number adjustment (`counts_per_base.jl`,
`cnv_adj.jl`).

## Exploratory scripts

`exploratory/` holds analyses not reported in the manuscript and not run by `run_analysis.sh`:
`average_peaks_human.jl`, `dup_encode_blacklist_overlap.R`, `karyoplot_human.R` and `te_dist_humans_model.R`.
