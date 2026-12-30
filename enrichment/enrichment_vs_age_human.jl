# H3K9me3 of human paralog pairs by duplicate age (Figure 5, Table S1).
#
# As enrichment_vs_age.jl, for the human H3K9me3 peaks (EN-TEx, averaged over all samples). Reads the peak
# cache written by enrichment_vs_te_dist_human.jl.
include("../prelude.jl")

# Load the reference and the H3K9me3 peaks
human_ref = load_human_genome()
addtogenes!(human_ref, load_human_k9_peaks())
GC.gc()

# Paralog pairs ranked by duplicate age: Ensembl LCA level first, then dS within a level. Every pair is kept;
# no dS cutoff.
paralog_data = load_age_ranked_pairs("human")
CSV.write(data_path("paralog_data_human.csv"), paralog_data)
ranked_pairs = copy(paralog_data)
# Column 3 is the grouping variable of the BioinfoTools plotting functions: age rank, binned into deciles
select!(paralog_data, ["GeneID", "ParalogID", "AgeRank"])

# z-scores are relative to the coverage distribution of the coding genes (NMD candidates excluded)
sample_inds = collect(eachindex(human_ref.genes[2][1].samples))
cds_ids = Set(String.(CSV.read(HUMAN_CDS_IDS, DataFrame, header=false)[!, 1]))
nmd_ids = Set(String.(CSV.read(HUMAN_NMD_IDS, DataFrame, header=false)[!, 1]))
filtered_coding_genes = [gene for gene in human_ref.genes[2] if gene.id in cds_ids && gene.id ∉ nmd_ids]
global_dist = signal_distribution(filtered_coding_genes, GENE_WINDOW, sample_inds)

tss_enrich = plot_enrich_region(paralog_data, human_ref.genes[2], [sample_inds], [TSS_WINDOW],
                                fold_change_over_mean=false, global_means=[global_dist],
                                z_min=z_min, z_max=z_max, return_figs=true)
serialize(joinpath(SER_DIR, "human_tss_enrich_plots_age.jls"), tss_enrich)

body_enrich = plot_enrich_percent(paralog_data, human_ref.genes[2], [sample_inds],
                                  fold_change_over_mean=false, global_means=[global_dist],
                                  z_min=z_min, z_max=z_max, return_figs=true)
serialize(joinpath(SER_DIR, "human_body_enrich_plots_age.jls"), body_enrich)

tes_enrich = plot_enrich_region(paralog_data, human_ref.genes[2], [sample_inds], [TES_WINDOW],
                                fold_change_over_mean=false, global_means=[global_dist],
                                z_min=z_min, z_max=z_max, return_figs=true)
serialize(joinpath(SER_DIR, "human_tes_enrich_plots_age.jls"), tes_enrich)

bar_plots, kw_test, means_vecs = plot_bar(paralog_data, human_ref.genes[2], [sample_inds], [GENE_WINDOW],
                                          [global_dist], [z_min, z_max],
                                          fold_change_over_mean=false, return_figs=true, horizontal=false)
cor_test = age_cor(paralog_data, GENE_WINDOW, sample_inds, human_ref, global_dist.mean)
serialize(joinpath(SER_DIR, "human_bar_plots_age.jls"), bar_plots)
write_mark_json(joinpath(SER_DIR, "means_vecs_age_human.json"), means_vecs; marks=["K9me3"])

# H3K9me3 vs duplicate age: Kruskal–Wallis across age deciles and permutation test of the Spearman
# correlation between pair-average coverage and age rank
write_stats("enrichment_vs_age_human", mark_tests_table(["H3K9me3"], kw_test, [cor_test]))

# H3K9me3 by LCA level: each pair's average coverage over the gene ± 500 bp, z-scored against all coding
# genes as in the box plots, with the pair's LCA group (levels with < 20 pairs merged). Read by
# make_figures.jl (figS_age_lca); Kruskal–Wallis across LCA groups.
ranked_pairs.LCAGroup, lca_group_order = lca_groups(ranked_pairs)
by_lca = select(ranked_pairs, :GeneID, :ParalogID, :LCA, :LCAGroup, :AgeRank, :AgeDecile)
by_lca.LCAGroupIndex = indexin(by_lca.LCAGroup, lca_group_order)
coverage, rows = pair_average_coverage(by_lca, GENE_WINDOW, sample_inds, human_ref, 1.0)
z = fill(NaN, nrow(by_lca))
z[rows] = (coverage .- global_dist.mean) ./ global_dist.std_dev
by_lca.H3K9me3 = z
CSV.write(data_path("pair_coverage_by_age_human.csv"), by_lca)
groups = [z[rows][by_lca.LCAGroupIndex[rows] .== g] for g in eachindex(lca_group_order)]
lca_stats = DataFrame([kw_row("H3K9me3", KruskalWallisTest(filter(!isempty, groups)...))])
lca_stats.Groups .= join(lca_group_order, "; ")
lca_stats.Medians .= join([isempty(g) ? "NA" : string(round(median(g), digits=3)) for g in groups], "; ")
write_stats("enrichment_by_lca_human", lca_stats)
