# The human H3K9me3 and triplosensitivity analyses without 2R ohnologs (Figure S_age_no_ohnologs).
#
# A separate analysis: it repeats parts of enrichment_vs_age_human.jl and enrichment_vs_te_dist_human.jl on a
# subset, writes its own outputs and changes none of theirs.
#   1. H3K9me3 vs duplicate age (the Figure 5 heatmaps, box plots and tests) for the pairs with no ohnolog
#      gene. The plotting functions bin the age rank of the pairs given, so the deciles are those of the subset.
#   2. The triplosensitivity (pTriplo) tests of Table 4 / Figure S12 and of dosage_vs_age_human.csv, for all
#      paralog genes (a check: the statistics must match the original tables) and for the paralog genes that
#      are not ohnologs. Ohnologs are retained after 2R largely because they are dosage-sensitive, so pTriplo
#      and ohnolog status are confounded; the pTriplo of ohnolog vs non-ohnolog genes is tested too. Age deciles
#      are those of all pairs, as in the original analysis.
# Reads the H3K9me3 peak cache written by enrichment_vs_te_dist_human.jl.
include("../prelude.jl")

using GLM
using StatsModels

const SUFFIX = "_no_ohnologs"

# Load the reference and the H3K9me3 peaks
human_ref = load_human_genome()
addtogenes!(human_ref, load_human_k9_peaks())
GC.gc()
sample_inds = collect(eachindex(human_ref.genes[2][1].samples))

ohno_pairs, ohno_genes = load_ohnolog_pairs()
paralog_data = load_age_ranked_pairs("human")
paralog_data.Class = [ohnolog_class(g, p, ohno_pairs, ohno_genes) for (g, p) in zip(paralog_data.GeneID, paralog_data.ParalogID)]

#---------------- 1. H3K9me3 vs duplicate age, pairs with no ohnolog gene ----------------#

# Column 3 is the grouping variable of the BioinfoTools plotting functions: age rank, binned into deciles
no_ohno_pairs = select(filter(:Class => ==("No ohnolog"), paralog_data), ["GeneID", "ParalogID", "AgeRank"])

# z-scores are relative to the coverage distribution of all coding genes (NMD candidates excluded), as in
# Figure 5
cds_ids = Set(read_ids(HUMAN_CDS_IDS))
nmd_ids = Set(read_ids(HUMAN_NMD_IDS))
filtered_coding_genes = [gene for gene in human_ref.genes[2] if gene.id in cds_ids && gene.id ∉ nmd_ids]
global_dist = signal_distribution(filtered_coding_genes, GENE_WINDOW, sample_inds)

tss_enrich = plot_enrich_region(no_ohno_pairs, human_ref.genes[2], [sample_inds], [TSS_WINDOW],
                                fold_change_over_mean=false, global_means=[global_dist],
                                z_min=z_min, z_max=z_max, return_figs=true)
serialize(joinpath(SER_DIR, "human_tss_enrich_plots_age$SUFFIX.jls"), tss_enrich)

body_enrich = plot_enrich_percent(no_ohno_pairs, human_ref.genes[2], [sample_inds],
                                  fold_change_over_mean=false, global_means=[global_dist],
                                  z_min=z_min, z_max=z_max, return_figs=true)
serialize(joinpath(SER_DIR, "human_body_enrich_plots_age$SUFFIX.jls"), body_enrich)

tes_enrich = plot_enrich_region(no_ohno_pairs, human_ref.genes[2], [sample_inds], [TES_WINDOW],
                                fold_change_over_mean=false, global_means=[global_dist],
                                z_min=z_min, z_max=z_max, return_figs=true)
serialize(joinpath(SER_DIR, "human_tes_enrich_plots_age$SUFFIX.jls"), tes_enrich)

bar_plots, kw_test, means_vecs = plot_bar(no_ohno_pairs, human_ref.genes[2], [sample_inds], [GENE_WINDOW],
                                          [global_dist], [z_min, z_max],
                                          fold_change_over_mean=false, return_figs=true, horizontal=false)
serialize(joinpath(SER_DIR, "human_bar_plots_age$SUFFIX.jls"), bar_plots)
cor_test = age_cor(no_ohno_pairs, GENE_WINDOW, sample_inds, human_ref, global_dist.mean)
write_stats("enrichment_vs_age_human$SUFFIX", mark_tests_table(["H3K9me3"], kw_test, [cor_test]))

#---------------- 2. Triplosensitivity, all paralog genes and non-ohnolog genes ----------------#

# One row per paralog gene with a pTriplo score, built as in enrichment_vs_te_dist_human.jl: H3K9me3 presence
# (a peak within the gene ± 500 bp in any sample), TE density and the age of the gene's pair
dosage = CSV.read(HUMAN_DOSAGE, DataFrame)
select!(dosage, "gene_id_GRCh38" => :GeneID, "pTriplo_liftover_GRCh37" => :pTriplo)
genes = innerjoin(DataFrame(:GeneID => vcat(paralog_data.GeneID, paralog_data.ParalogID)), dosage, on = :GeneID)
genes.HasK9me3 = [(gene = get(human_ref, id); has_signal(gene, eachindex(gene.samples))) for id in genes.GeneID]
genes = innerjoin(genes, CSV.read(HUMAN_TE_DENSITY, DataFrame), on = :GeneID)
gene_age = Dict(id => (row.AgeRank, row.AgeDecile) for row in eachrow(paralog_data) for id in (row.GeneID, row.ParalogID))
genes.AgeRank = [gene_age[id][1] for id in genes.GeneID]
genes.AgeDecile = [gene_age[id][2] for id in genes.GeneID]
genes.Ohnolog = [id in ohno_genes for id in genes.GeneID]
CSV.write(data_path("ptriplo_paralog_genes_human.csv"), genes)

# The confound: pTriplo of ohnolog vs non-ohnolog paralog genes
write_stats("ptriplo_ohnologs_human", DataFrame([mwu_row("pTriplo, ohnolog vs non-ohnolog paralog genes",
                                                         genes.pTriplo[genes.Ohnolog], genes.pTriplo[.!genes.Ohnolog])]))

# The pTriplo tests of the original analysis on a set of genes; BH-adjusted within the set as in the original
# tables (TE and H3K9me3 tests together; age tests together)
function dosage_tests(label, df)
    te_k9 = DataFrame([
        mwu_row("pTriplo, with vs without H3K9me3", df.pTriplo[df.HasK9me3], df.pTriplo[.!df.HasK9me3]),
        mwu_row("pTriplo, internal TE density > 0 vs = 0", df.pTriplo[df.Internal .> 0], df.pTriplo[df.Internal .<= 0])])
    te_k9 = select(te_k9, :Test, :n1, :n2, :r => :Value, :p)
    te_k9.Statistic .= "r"
    for region in [:Internal, :Upstream, :Downstream]
        p, rho = spearman_perm(df.pTriplo, df[!, region])
        push!(te_k9, (Test = "Spearman, pTriplo vs $(lowercase(String(region))) TE density", n1 = nrow(df), n2 = 0,
                      Value = rho, p = p, Statistic = "rho"))
    end
    te_k9.p_adj = adjust(te_k9.p, BenjaminiHochberg())

    deciles = sort(unique(df.AgeDecile))
    kw = KruskalWallisTest([df.pTriplo[df.AgeDecile .== d] for d in deciles]...)
    p_rho, rho = spearman_perm(df.pTriplo, df.AgeRank)
    model = lm(@formula(pTriploRank ~ HasK9me3 + AgeDecile),
               DataFrame(pTriploRank = tiedrank(df.pTriplo), HasK9me3 = df.HasK9me3, AgeDecile = string.(df.AgeDecile)),
               contrasts = Dict(:AgeDecile => DummyCoding(base = "1")))
    coefs = coeftable(model)
    k9 = findfirst(==("HasK9me3"), coefs.rownms)
    age = DataFrame(Test = ["Kruskal-Wallis, pTriplo across age deciles", "Spearman, pTriplo vs age rank",
                            "OLS rank(pTriplo) ~ HasK9me3 + age decile: HasK9me3"],
                    n1 = [nrow(df), nrow(df), Int(nobs(model))], n2 = 0,
                    Value = [kw.H, rho, coef(model)[k9]], p = [pvalue(kw), p_rho, coefs.cols[coefs.pvalcol][k9]],
                    Statistic = ["H", "rho", "beta"])
    age.p_adj = adjust(age.p, BenjaminiHochberg())
    out = vcat(te_k9, age)
    insertcols!(out, 1, :Genes => label)
    return out
end
write_stats("ptriplo_tests_human$SUFFIX", vcat(dosage_tests("All paralog genes", genes),
                                               dosage_tests("Non-ohnolog paralog genes", genes[.!genes.Ohnolog, :])))

# Figure S12 counterpart: pTriplo by H3K9me3 status, ohnolog and non-ohnolog paralog genes
fig = plot([fig_violin(genes.pTriplo[genes.Ohnolog .& genes.HasK9me3], "Ohnologs<br>with H3K9me3", BLUE),
            fig_violin(genes.pTriplo[genes.Ohnolog .& .!genes.HasK9me3], "Ohnologs<br>without H3K9me3", RED),
            fig_violin(genes.pTriplo[.!genes.Ohnolog .& genes.HasK9me3], "Non-ohnologs<br>with H3K9me3", BLUE),
            fig_violin(genes.pTriplo[.!genes.Ohnolog .& .!genes.HasK9me3], "Non-ohnologs<br>without H3K9me3", RED)],
           fig_layout(yaxis = fig_axis(title = "pTriplo", range = [0, 1.02]), xaxis = fig_axis(showgrid = false)))
savefig(fig, joinpath(HTML_DIR, "ptriplo_k9_ohnologs_human.html"))
save_figure(fig, "figS_ptriplo_ohnologs"; width = 900, height = 500)
