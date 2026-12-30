#!/usr/bin/env bash
# Run the analysis from the TE annotations to the statistics and figures, in dependency order.
#
# Statistics are written to ../../dicty_data/stats and manuscript figures to ../../dicty_data/figures.
# Paralog pairs are grouped by duplicate age (src/duplicate_age.jl): the Ensembl last-common-ancestor level
# first, then Ensembl Compara dS within a level.
#
# Upstream inputs that are not rebuilt here: the paralog and singleton lists (preprocessing/paralog_filt.jl,
# preprocessing/human_paralog_filt.jl), filtered expression (preprocessing/expr_data_filt.jl), the
# dosage-sensitivity lift-over (preprocessing/grch37_lift_over.R), the peak files, and the copy-number-adjusted
# expression (preprocessing/cnv_adj.jl, whose serialized input-DNA coverage was written by an older version of
# BioinfoTools and no longer deserializes).
set -euo pipefail
cd "$(dirname "$0")"

jl() { echo "== $*"; julia --project=. --threads=auto "$@"; }

# TE distance, TE density and the H3K9me3 / TE overlap test
jl te/te_distance.jl
jl te/te_distance_human.jl
jl te/h3k9me3_dist_dicty.jl
./te/te_windows.sh
./te/te_genome_fraction.sh
jl reporting/gene_counts.jl
jl te/te_density.jl
python3 te/h3k9me3_te_dist.py

# Chromatin features vs expression (writes filtered/final_gene_list.txt, read by later scripts)
for stage in All V M F; do jl enrichment/enrichment_vs_expression.jl "$stage"; done

# Chromatin features vs duplicate age
for stage in All V M F; do jl enrichment/enrichment_vs_age.jl "$stage"; done

# Human: TE and triplosensitivity tests (also rebuilds the H3K9me3 peak cache the later human scripts read),
# H3K9me3 vs duplicate age (all pairs, then 2R ohnologs vs small-scale duplicates), and where the H3K9me3 peaks lie (repeat families, exons, genome)
jl enrichment/enrichment_vs_te_dist_human.jl
jl enrichment/enrichment_vs_age_human.jl
jl enrichment/ohnologs_human.jl
jl enrichment/no_ohnologs_human.jl
jl te/te_type_enrichment_human.jl
jl enrichment/enrichment_exons.jl
jl te/h3k9me3_dist_humans.jl

# Expression vs duplicate age, then Kruskal–Wallis / Dunn's tests on the decile vectors written above
jl expression/expression_vs_age.jl
Rscript reporting/dunns_test.R

# Youngest paralogs (Figure 4), TE density tests, TE gene expression
jl enrichment/youngest_paralogs.jl
jl enrichment/enrichment_vs_te_dist.jl
jl expression/gene_type_expression.jl

# Regression of duplicate age (scaled age rank) on chromatin features
for stage in All V M F; do jl regression/mlr_dicty.jl "$stage"; done
for stage in All M F; do jl regression/pca_dicty.jl "$stage"; done

# LaTeX rows for the manuscript tables (../../dicty_data/stats/latex)
jl reporting/latex_tables.jl

# Figures (PDF, in ../../dicty_data/figures)
jl reporting/make_figures.jl
Rscript reporting/youngest_paralogs_upset.R
Rscript reporting/karyoplot_dicty.R
