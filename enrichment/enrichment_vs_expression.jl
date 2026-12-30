# Chromatin features of D. discoideum genes by expression (Figure 1, S3–S5; Table 2 expression rows).
#
# Genes are binned into expression deciles. For each mark: heatmaps of the z-scored peak frequency around
# the TSS, over the gene body and around the TES, box plots of coverage over the gene ± 500 bp by decile with
# a Kruskal–Wallis test, and a permutation test of the correlation of coverage with expression. Also writes
# filtered/final_gene_list.txt (genes with expression data and the gene ± 500 bp inside the chromosome), which
# later scripts read.
#
# Usage: julia --project=. enrichment/enrichment_vs_expression.jl [stage]   (stage: All, V, M or F)
include("../prelude.jl")

STAGE = stage_arg()

# Load genome and peak data
ref_genome = load_dicty_genome()
peak_data = load_dicty_peaks(STAGE)
addtogenes!(ref_genome, peak_data)

# Expression, log2(TPM + 0.5): the stage's, or for "All" of the mean over V, M and F
expr_data = load_dicty_expression(STAGE)
addexpression!(ref_genome, expr_data)

# Genes with expression data and the gene ± 500 bp inside the chromosome
filtered_gene_list = [gene for gene in ref_genome.genes[2] if has_expr(gene) && siginrange(gene, GENE_WINDOW, peak_data=true)]
open(FINAL_GENE_LIST, "w") do file
    foreach(gene -> println(file, gene.id), filtered_gene_list)
end

# z-scores are relative to the coverage distribution of all filtered genes
sample_inds_vec = mark_sample_inds(STAGE)
mark_names = MARKS[eachindex(sample_inds_vec)]
global_means_vec = [signal_distribution(filtered_gene_list, GENE_WINDOW, inds) for inds in sample_inds_vec]

tss_enrich = plot_enrich_expr_region(expr_data, filtered_gene_list, sample_inds_vec,
                                     fill(TSS_WINDOW, length(sample_inds_vec)),
                                     fold_change_over_mean=false, global_means=global_means_vec,
                                     z_min=z_min, z_max=z_max, return_figs=true)
serialize(joinpath(SER_DIR, "tss_enrich_plots_expr_$STAGE.jls"), tss_enrich)

body_enrich = plot_enrich_expr_percent(expr_data, filtered_gene_list, sample_inds_vec,
                                       fold_change_over_mean=false, global_means=global_means_vec,
                                       z_min=z_min, z_max=z_max, return_figs=true)
serialize(joinpath(SER_DIR, "body_enrich_plots_expr_$STAGE.jls"), body_enrich)

tes_enrich = plot_enrich_expr_region(expr_data, filtered_gene_list, sample_inds_vec,
                                     fill(TES_WINDOW, length(sample_inds_vec)),
                                     fold_change_over_mean=false, global_means=global_means_vec,
                                     z_min=z_min, z_max=z_max, return_figs=true)
serialize(joinpath(SER_DIR, "tes_enrich_plots_expr_$STAGE.jls"), tes_enrich)

# Box plots of coverage over the gene ± 500 bp by expression decile, with Kruskal–Wallis tests
bar_plots, kw_tests, means_vecs = plot_bar_expr(expr_data, filtered_gene_list, sample_inds_vec,
                                                fill(GENE_WINDOW, length(sample_inds_vec)), global_means_vec, [z_min, z_max];
                                                fold_change_over_mean=false, return_figs=true, horizontal=false)
cor_tests = [get_cor_expr(expr_data, GENE_WINDOW, inds, ref_genome) for inds in sample_inds_vec]
serialize(joinpath(SER_DIR, "bar_plots_expr_$STAGE.jls"), bar_plots)
write_mark_json(joinpath(SER_DIR, "means_vecs_expr_$STAGE.json"), means_vecs)

# Table 2 (expression rows): permutation test of the correlation between per-gene coverage and expression,
# and Kruskal–Wallis test across expression deciles; BH-adjusted across marks
write_stats("enrichment_vs_expression_$STAGE", mark_tests_table(mark_names, kw_tests, cor_tests))
