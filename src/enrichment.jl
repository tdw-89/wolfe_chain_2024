# Shared pieces of the enrichment analyses (included by prelude.jl).

# Regions: the gene with 500 bp either side (box plots, correlations and "has a peak"), and 500 bp upstream
# of the TSS and downstream of the TES (heatmaps)
const GENE_WINDOW = GeneRange(TSS(), TES(), -500, 500)
const TSS_WINDOW = GeneRange(TSS(), TSS(), -500, -1)
const TES_WINDOW = GeneRange(TES(), TES(), 1, 500)

"""Mean coverage of `gene` in `range`, averaged over the samples `inds`."""
mean_signal(gene, range, inds) = mean([mean(getsiginrange(gene, range, ind)) for ind in inds])

"""
    signal_distribution(genes, range, inds)

Mean and standard deviation of `mean_signal` over `genes`: the reference distribution the heatmap and box
plot z-scores are computed against.
"""
function signal_distribution(genes, range, inds)
    signals = [mean_signal(gene, range, inds) for gene in genes]
    return EnrichmentUtils.SignalDistribution(mean(signals), std(signals))
end

"""Write one vector of per-bin values per mark to JSON, keyed by mark, for dunns_test.R."""
function write_mark_json(path, vecs; marks = ["K27ac", "K4me3", "K9me3", "ATAC"])
    open(path, "w") do io
        JSON.print(io, Dict([mark => v for (mark, v) in zip(marks, vecs)]), 4)
    end
end

"""
    mark_tests_table(marks, kw_tests, cor_tests)

One row per mark (Table 2): the Kruskal–Wallis test across bins and the permutation test of the correlation
(`cor_tests` holds `(p, r)` pairs, as `get_cor` and `age_cor` return them). Both p-values are also
BH-adjusted across marks.
"""
function mark_tests_table(marks, kw_tests, cor_tests)
    stats = DataFrame([kw_row(mark, test) for (mark, test) in zip(marks, kw_tests)])
    rename!(stats, :Test => :Mark, :H => :KW_H, :df => :KW_df, :N => :KW_N, :p => :KW_p)
    stats.KW_p_adj = adjust(stats.KW_p, BenjaminiHochberg())
    stats.r = [test[2] for test in cor_tests]
    stats.r_p = [test[1] for test in cor_tests]
    stats.r_p_adj = adjust(stats.r_p, BenjaminiHochberg())
    return stats
end

"""
    spearman_perm(x, y)

Spearman correlation of `x` and `y` with a two-sided permutation test (`perm_cor_2side` on tied ranks, 9! - 1
permutations), returned as `(p, rho)`.
"""
spearman_perm(x, y) = perm_cor_2side(Float64.(tiedrank(x)), Float64.(tiedrank(y)))
