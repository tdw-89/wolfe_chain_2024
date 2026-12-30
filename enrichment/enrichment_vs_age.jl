# Chromatin features of D. discoideum paralog pairs by duplicate age (Figure 2, S7–S9; Table 2 age rows).
#
# Pairs are ranked by age (src/duplicate_age.jl) and binned into age deciles. For each mark: heatmaps of the
# z-scored peak frequency around the TSS, over the gene body and around the TES, box plots of pair coverage
# over the gene ± 500 bp by decile with a Kruskal–Wallis test, and a permutation test of the Spearman
# correlation of pair-average coverage with age rank.
#
# Usage: julia --project=. enrichment/enrichment_vs_age.jl [stage]   (stage: All, V, M or F)
include("../prelude.jl")

STAGE = stage_arg()

# Load genome and peak data
ref_genome = load_dicty_genome()
addtogenes!(ref_genome, load_dicty_peaks(STAGE))
final_gene_list = Set(read_ids(FINAL_GENE_LIST))

# Paralog pairs ranked by duplicate age: LCA level first, then dS within a level. Every pair is kept; no dS
# cutoff.
paralog_data = load_age_ranked_pairs("dicty")
fig = plot(histogram(x=paralog_data.LCA), Layout(title="Paralog pairs by last common ancestor", xaxis_title="LCA", yaxis_title="Count"))
savefig(fig, joinpath(HTML_DIR, "paralog_lca_hist.html"))
ranked_pairs = copy(paralog_data)
# Column 3 is the grouping variable of the BioinfoTools plotting functions: age rank, binned into deciles
select!(paralog_data, ["GeneID", "ParalogID", "AgeRank"])
paralog_ids = vcat(paralog_data.GeneID, paralog_data.ParalogID)

# Genes with the gene ± 500 bp inside the chromosome (final_gene_list.txt, from enrichment_vs_expression.jl)
filtered_gene_list = [gene for gene in ref_genome.genes[2] if gene.id in final_gene_list]
filtered_paralog_list = [gene for gene in filtered_gene_list if gene.id in paralog_ids]

# z-scores are relative to the coverage distribution of all filtered genes
sample_inds_vec = mark_sample_inds(STAGE)
mark_names = MARKS[eachindex(sample_inds_vec)]
global_means_vec = [signal_distribution(filtered_gene_list, GENE_WINDOW, inds) for inds in sample_inds_vec]

tss_enrich = plot_enrich_region(paralog_data, filtered_paralog_list, sample_inds_vec,
                                fill(TSS_WINDOW, length(sample_inds_vec)),
                                fold_change_over_mean=false, global_means=global_means_vec,
                                z_min=z_min, z_max=z_max, return_figs=true)
serialize(joinpath(SER_DIR, "tss_enrich_plots_age_$STAGE.jls"), tss_enrich)

body_enrich = plot_enrich_percent(paralog_data, filtered_paralog_list, sample_inds_vec,
                                  fold_change_over_mean=false, global_means=global_means_vec,
                                  z_min=z_min, z_max=z_max, return_figs=true)
serialize(joinpath(SER_DIR, "body_enrich_plots_age_$STAGE.jls"), body_enrich)

tes_enrich = plot_enrich_region(paralog_data, filtered_paralog_list, sample_inds_vec,
                                fill(TES_WINDOW, length(sample_inds_vec)),
                                fold_change_over_mean=false, global_means=global_means_vec,
                                z_min=z_min, z_max=z_max, return_figs=true)
serialize(joinpath(SER_DIR, "tes_enrich_plots_age_$STAGE.jls"), tes_enrich)

# Box plots of coverage over the gene ± 500 bp by age decile, with Kruskal–Wallis tests
bar_plots, kw_tests, means_vecs = plot_bar(paralog_data, filtered_paralog_list, sample_inds_vec,
                                           fill(GENE_WINDOW, length(sample_inds_vec)), global_means_vec, [z_min, z_max],
                                           fold_change_over_mean=false, return_figs=true, horizontal=false, box_plots=true)
cor_tests = [age_cor(paralog_data, GENE_WINDOW, inds, ref_genome, dist.mean)
             for (inds, dist) in zip(sample_inds_vec, global_means_vec)]
serialize(joinpath(SER_DIR, "bar_plots_age_$STAGE.jls"), bar_plots)
write_mark_json(joinpath(SER_DIR, "means_vecs_age_$STAGE.json"), means_vecs)

# Table 2 (age rows): permutation test of the Spearman correlation between pair-average coverage and age
# rank, and Kruskal–Wallis test across age deciles; BH-adjusted across marks
write_stats("enrichment_vs_age_$STAGE", mark_tests_table(mark_names, kw_tests, cor_tests))

# Coverage by LCA level (all stages): each pair's average coverage over the gene ± 500 bp, z-scored against
# all filtered genes as in the box plots, with the pair's LCA group (levels with < 20 pairs merged). Read by
# make_figures.jl (figS_age_lca); Kruskal–Wallis across LCA groups, BH-adjusted across marks.
if STAGE == "All"
    ranked_pairs.LCAGroup, lca_group_order = lca_groups(ranked_pairs)
    by_lca = select(ranked_pairs, :GeneID, :ParalogID, :LCA, :LCAGroup, :AgeRank, :AgeDecile)
    by_lca.LCAGroupIndex = indexin(by_lca.LCAGroup, lca_group_order)
    lca_tests = []
    for (mark, sample_inds, dist) in zip(mark_names, sample_inds_vec, global_means_vec)
        coverage, rows = pair_average_coverage(by_lca, GENE_WINDOW, sample_inds, ref_genome, 1.0)
        z = fill(NaN, nrow(by_lca))
        z[rows] = (coverage .- dist.mean) ./ dist.std_dev
        by_lca[!, mark] = z
        groups = [z[rows][by_lca.LCAGroupIndex[rows] .== g] for g in eachindex(lca_group_order)]
        push!(lca_tests, kw_row(mark, KruskalWallisTest(filter(!isempty, groups)...)))
    end
    CSV.write(data_path("pair_coverage_by_age_dicty.csv"), by_lca)
    lca_stats = DataFrame(lca_tests)
    lca_stats.p_adj = adjust(lca_stats.p, BenjaminiHochberg())
    lca_stats.Groups .= join(lca_group_order, "; ")
    write_stats("enrichment_by_lca_dicty", lca_stats)
end
