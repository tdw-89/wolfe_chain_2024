# Expression of D. discoideum paralog pairs by duplicate age (Figure 3, S10): pair-average expression by age
# decile, tests of the trend, paralogs vs singletons, and the expression difference within pairs.
include("../prelude.jl")

# Expression of each gene, log2(mean TPM over V, M and F + 0.5)
expr_data = load_dicty_expression()
gene_expr = Dict(zip(expr_data.GeneID, expr_data.Avg))

# Per-stage log2(TPM + 0.5), for the expression difference between the genes of a pair
stage_expr = rename!(CSV.read(DICTY_EXPR, DataFrame), ["GeneID", "V", "S", "M", "F"])
stage_profile = Dict(row.GeneID => log2.([row.V, row.M, row.F] .+ 0.5) for row in eachrow(stage_expr))
euclid_dist(u, v) = sqrt(sum((u .- v) .^ 2))

# Copy-number-adjusted expression (TPM), Inf for genes without it
ref_genome_adj = load_dicty_genome()
addexpression!(ref_genome_adj, filter(row -> !ismissing(row.Avg), CSV.read(DICTY_EXPR_ADJ, DataFrame)))
adjusted_expr(id) = (gene = get(ref_genome_adj, id); isempty(gene.rnas) ? Inf : gene.rnas[1].expression[1])

# Paralog pairs ranked by duplicate age, with expression data for both genes, and singletons with expression data
paralog_data = load_age_ranked_pairs("dicty")
select!(paralog_data, ["GeneID", "ParalogID", "dS", "LCA", "AgeRank"])
filter!(row -> haskey(gene_expr, row.GeneID) && haskey(gene_expr, row.ParalogID), paralog_data)
singleton_ids = filter(id -> haskey(gene_expr, id) && !ismissing(get(ref_genome_adj, id)),
                       String.(CSV.read(DICTY_SINGLETONS, DataFrame).GeneID))
singleton_expr_vals = [gene_expr[id] for id in singleton_ids]

# Pair-average expression, pair-average adjusted expression and the expression difference within the pair
pairs = collect(zip(paralog_data.GeneID, paralog_data.ParalogID))
paralog_data.AvgExpr = [mean([gene_expr[g], gene_expr[p]]) for (g, p) in pairs]
paralog_data.AvgExprAdj = [mean([adjusted_expr(g), adjusted_expr(p)]) for (g, p) in pairs]
paralog_data.Diff = [euclid_dist(stage_profile[g], stage_profile[p]) for (g, p) in pairs]

sort!(paralog_data, :AgeRank)
# Spearman correlation of pair-average expression with age rank (permutation test on ranks)
cor_test = spearman_perm(paralog_data.AvgExpr, paralog_data.AgeRank)

# Age deciles (1 = youngest) of the pairs with expression data
quantile_vals = age_bins(paralog_data.AgeRank)
paralog_data.AgeDecile = quantile_vals
deciles = sort(unique(quantile_vals))
expression_deciles = [paralog_data.AvgExpr[quantile_vals .== q] for q in deciles]

open(joinpath(SER_DIR, "expression_age_deciles.json"), "w") do file
    JSON.print(file, Dict([["$i" => decile for (i, decile) in enumerate(expression_deciles)]...; "singleton" => singleton_expr_vals]))
end

kw_test = KruskalWallisTest(expression_deciles...)

# Fig 3 statistics. Dunn's post-hoc tests between deciles are run by dunns_test.R.
tests = DataFrame(Test = String[], Statistic = String[], Value = Float64[], N = Int[], p = Float64[])
push!(tests, ("Kruskal-Wallis, pair-average expression across age deciles", "H", kw_test.H, sum(kw_test.n_i), pvalue(kw_test)))
push!(tests, ("Permutation test, Spearman correlation of pair-average expression with age rank", "rho", cor_test[2], nrow(paralog_data), cor_test[1]))

# Trend after the first decile: Spearman correlation of pair-average expression with age rank over deciles
# 2-10 (permutation test on ranks), and deciles 8-10 vs deciles 2-7
later = quantile_vals .>= 2
trend_test = spearman_perm(paralog_data.AvgExpr[later], paralog_data.AgeRank[later])
push!(tests, ("Permutation test, Spearman correlation of pair-average expression with age rank, deciles 2-10", "rho", trend_test[2], sum(later), trend_test[1]))
high_vs_mid = MannWhitneyUTest(paralog_data.AvgExpr[quantile_vals .>= 8], paralog_data.AvgExpr[2 .<= quantile_vals .<= 7])
push!(tests, ("Mann-Whitney U, pair-average expression, deciles 8-10 vs 2-7", "r", mwu_r(high_vs_mid), sum(quantile_vals .>= 2), pvalue(high_vs_mid)))
write_stats("expression_vs_age", tests)

# All paralog pairs vs singletons
write_stats("expression_vs_age_singletons",
    DataFrame([mwu_row("Pair-average expression of paralogs vs singleton expression", paralog_data.AvgExpr, singleton_expr_vals)]))

write_stats("expression_vs_age_deciles", DataFrame(
    Decile = eachindex(expression_deciles),
    N = length.(expression_deciles),
    dS_min = [minimum(paralog_data.dS[quantile_vals .== q]) for q in eachindex(expression_deciles)],
    dS_max = [maximum(paralog_data.dS[quantile_vals .== q]) for q in eachindex(expression_deciles)],
    LCA = [join(unique(paralog_data.LCA[quantile_vals .== q]), "; ") for q in eachindex(expression_deciles)],
    MedianExpr = median.(expression_deciles)))
CSV.write(joinpath(FILTERED_DIR, "paralog_expr_age.csv"), paralog_data)

# Exploratory HTML plots: expression and expression difference by age decile (Figure 3 itself is drawn by
# make_figures.jl, with the Dunn's tests)
age_axis = fig_axis(title="Age decile (1 = youngest)", showgrid=false)
savefig(plot([fig_box(paralog_data.AvgExpr[quantile_vals .== q], "$q", BLUE) for q in deciles],
             fig_layout(xaxis=age_axis, yaxis=fig_axis(title="log<sub>2</sub>(TPM + 0.5)"))),
        joinpath(HTML_DIR, "expression_vs_age.html"))
savefig(plot([fig_box(paralog_data.Diff[quantile_vals .== q], "$q", BLUE) for q in deciles],
             fig_layout(xaxis=age_axis, yaxis=fig_axis(title="Expression difference (Euclidean, log<sub>2</sub>)"))),
        joinpath(HTML_DIR, "expression_difference_vs_age.html"))

# Figure S10: copy-number-adjusted pair-average expression by age decile
has_adj = paralog_data.AvgExprAdj .!= Inf
adj_deciles = [log2.(paralog_data.AvgExprAdj[has_adj .& (quantile_vals .== q)] .+ 0.5) for q in deciles]
save_figure(plot([fig_box(adj_deciles[i], "$q", BLUE) for (i, q) in enumerate(deciles)],
                 fig_layout(xaxis=age_axis, yaxis=fig_axis(title="Adjusted log<sub>2</sub>(TPM + 0.5)"))), "figS10"; width=800, height=550)
