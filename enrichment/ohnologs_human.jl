# H3K9me3 of human paralog pairs by duplicate age, 2R ohnolog pairs vs small-scale duplicates (Figure
# S_ohnologs). A separate analysis: it reads the outputs of enrichment_vs_age_human.jl and changes none of them.
#
# Each pair is classed as an ohnolog pair (the two genes are 2R ohnologs of each other, OHNOLOGS v2), an SSD of
# an ohnolog (either gene is an ohnolog, but not of the other) or no ohnolog.
#
# Age: below Gnathostomata the Ensembl LCA level and dS give a usable order. From Gnathostomata on they do
# not: Ensembl dates most ohnolog pairs older than 2R (Bilateria, Opisthokonta), and dS within those levels is
# saturated. Here, every pair at Gnathostomata or older therefore goes in one "Ancient" bin, and the younger
# pairs keep the age deciles of Figure 5 (1, 2 and the younger part of 3). How to order the ancient pairs is
# left open.
#
# H3K9me3 is the pair-average coverage z-score of Figure 5 / figS_age_lca, read from
# pair_coverage_by_age_human.csv, so no genome or peaks are loaded here.
include("../prelude.jl")

const MIN_PAIRS = 20  # smallest group (age bin of one class) that is tested
const ANCIENT_FROM = "Gnathostomata"  # this LCA level and every older one form the ancient bin
const CLASS_COLORS = Dict("Ohnolog pair" => BLUE, "SSD of ohnolog" => PURPLE, "No ohnolog" => RED)

# Pairs with their H3K9me3 z-score and age, classed by ohnolog status
pairs = CSV.read(data_path("pair_coverage_by_age_human.csv"), DataFrame)
filter!(row -> !isnan(row.H3K9me3), pairs)
sort!(pairs, :AgeRank)
ohno_pairs, ohno_genes = load_ohnolog_pairs()
pairs.Class = [ohnolog_class(g, p, ohno_pairs, ohno_genes) for (g, p) in zip(pairs.GeneID, pairs.ParalogID)]

# Age bins: the Figure 5 decile for pairs younger than Gnathostomata, "Ancient" for the rest
pairs.Ancient = [lca_depth(lca, LCA_DEPTH_HUMAN) <= LCA_DEPTH_HUMAN[ANCIENT_FROM] for lca in pairs.LCA]
pairs.AgeBin = [ancient ? "Ancient" : string(d) for (ancient, d) in zip(pairs.Ancient, pairs.AgeDecile)]
age_bins_order = [string.(sort(unique(pairs.AgeDecile[.!pairs.Ancient]))); "Ancient"]
CSV.write(data_path("pair_coverage_by_age_human_ohnologs.csv"), pairs)

# Pairs with no H3K9me3 coverage share the lowest z-score
zero_cov_z = minimum(pairs.H3K9me3)
covered(z) = z > zero_cov_z + 1e-9

# Per age bin and class: pairs, median z and the fraction with any H3K9me3 coverage
bin_rows = [begin
                z = pairs.H3K9me3[(pairs.AgeBin .== b) .& (pairs.Class .== class)]
                (AgeBin = b, Class = class, N = length(z), MedianZ = isempty(z) ? NaN : median(z),
                 FracCovered = isempty(z) ? NaN : mean(covered.(z)))
            end for b in age_bins_order for class in OHNOLOG_CLASSES]
bin_stats = DataFrame(bin_rows)
write_stats("h3k9me3_ohnologs_bins_human", bin_stats)

# Trend of H3K9me3 with age in a subset of pairs: Kruskal–Wallis across the age bins holding at least
# MIN_PAIRS of its pairs, and the Spearman correlation (permutation test) with age rank over its pairs younger
# than Gnathostomata, the only ones the rank orders
function trend_row(label, rows)
    z, bins = pairs.H3K9me3[rows], pairs.AgeBin[rows]
    used = [b for b in age_bins_order if count(==(b), bins) >= MIN_PAIRS]
    kw = length(used) >= 2 ? KruskalWallisTest([z[bins .== b] for b in used]...) : nothing
    young = rows .& .!pairs.Ancient
    rho_p, rho = count(young) >= MIN_PAIRS ? spearman_perm(pairs.H3K9me3[young], pairs.AgeRank[young]) : (NaN, NaN)
    return (Subset = label, N = count(rows), N_ancient = count(rows .& pairs.Ancient),
            KW_H = isnothing(kw) ? NaN : kw.H, KW_df = isnothing(kw) ? 0 : kw.df, KW_p = isnothing(kw) ? NaN : pvalue(kw),
            Bins = join(used, ";"), N_young = count(young), rho_young = rho, rho_young_p = rho_p)
end
trend = DataFrame([
    trend_row("All pairs", trues(nrow(pairs)));
    [trend_row(class, pairs.Class .== class) for class in OHNOLOG_CLASSES];
    trend_row("All except ohnolog pairs", pairs.Class .!= "Ohnolog pair")])
write_stats("h3k9me3_ohnologs_trend_human", trend)

# Within the ancient bin: each pair of classes compared (Mann–Whitney U), BH-adjusted
ancient_z(class) = pairs.H3K9me3[pairs.Ancient .& (pairs.Class .== class)]
comparisons = [("Ohnolog pair", "No ohnolog"), ("Ohnolog pair", "SSD of ohnolog"), ("SSD of ohnolog", "No ohnolog")]
ancient = DataFrame([merge(mwu_row("$a vs $b (ancient bin)", ancient_z(a), ancient_z(b)),
                           (frac_covered1 = mean(covered.(ancient_z(a))), frac_covered2 = mean(covered.(ancient_z(b)))))
                     for (a, b) in comparisons])
ancient.p_adj = adjust(ancient.p, BenjaminiHochberg())
write_stats("h3k9me3_ohnologs_ancient_human", ancient)

# Figure: fraction of pairs with any H3K9me3 coverage by age bin and class (top; bins where the class has fewer
# than MIN_PAIRS pairs are left out), and pairs of each class per bin (bottom). The z-scores themselves are
# zero-inflated (about half the pairs have no coverage), so box plots of them show little but outliers.
data = GenericTrace[]
for class in OHNOLOG_CLASSES
    rows = (bin_stats.Class .== class) .& (bin_stats.N .>= MIN_PAIRS)
    push!(data, scatter(x = bin_stats.AgeBin[rows], y = bin_stats.FracCovered[rows], name = class,
                        mode = "lines+markers", line = attr(color = CLASS_COLORS[class], width = 2),
                        marker = attr(color = CLASS_COLORS[class], size = 8),
                        xaxis = "x1", yaxis = "y1", legendgroup = class, showlegend = false))
end
for class in OHNOLOG_CLASSES
    counts = [count((pairs.AgeBin .== b) .& (pairs.Class .== class)) for b in age_bins_order]
    push!(data, bar(x = age_bins_order, y = counts, name = class, marker_color = CLASS_COLORS[class],
                    xaxis = "x2", yaxis = "y2", legendgroup = class, marker_line = attr(color = "white", width = 0.5)))
end
bin_axis(; kwargs...) = fig_axis(; domain = [0, 1], showgrid = false, categoryorder = "array", categoryarray = age_bins_order, kwargs...)
layout = fig_layout(barmode = "stack", showlegend = true,
                    legend = attr(orientation = "h", x = 0, y = 1.08, xanchor = "left"),
                    margin = attr(l = 70, r = 20, t = 60, b = 70),
                    xaxis1 = bin_axis(anchor = "y1"),
                    yaxis1 = fig_axis(anchor = "x1", domain = [0.40, 1], range = [0, 1], title = "Pairs with H3K9me3 (fraction)"),
                    xaxis2 = bin_axis(anchor = "y2", title = "Age decile (1 = youngest; Ancient = $ANCIENT_FROM and older)"),
                    yaxis2 = fig_axis(anchor = "x2", domain = [0, 0.28], title = "Pairs"),
                    annotations = [attr(text = "<b>A</b>", x = -0.07, y = 1, xref = "paper", yref = "paper", showarrow = false),
                                   attr(text = "<b>B</b>", x = -0.07, y = 0.28, xref = "paper", yref = "paper", showarrow = false)])
fig = plot(data, layout)
savefig(fig, joinpath(HTML_DIR, "h3k9me3_ohnologs_human.html"))
save_figure(fig, "figS_ohnologs"; width = 800, height = 800)
