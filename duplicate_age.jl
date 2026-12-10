# Duplicate age: rank paralog pairs by the node their duplication dates to, then by dS.
#
# The Ensembl paralog exports give each pair a "last common ancestor" (LCA): the taxon at which the
# duplication is placed. Pairs are ordered youngest first by
#   1. LCA depth, deepest (most recent node) first,
#   2. dS within an LCA level, lowest first (missing dS last),
#   3. dN, then the gene IDs, so the order is total and reproducible.
# This is the order BioinfoTools2's `rank_by_age` uses in the zebrafish/stickleback and primates
# projects, applied to pairs as in the primates `load_primate`. Saturated dS therefore only orders pairs
# within one LCA level, and no dS cutoff is needed. Ranks have no ties, so deciles of the rank are
# always equal-sized.
#
# Include after prelude.jl.

using CategoricalArrays

# Depth of each Ensembl LCA label along the species' own lineage, root = 1 (Ensembl Protists 52)
const LCA_DEPTH_DICTY = Dict(
    "Eukaryota" => 1,
    "Amoebozoa" => 2,
    "Mycetozoa" => 3,
    "Dictyostelids" => 4,
    "Dictyosteliales" => 5,
    "Dictyostelium" => 6,
    "Dictyostelium discoideum AX4" => 7,
)

# Depth of each Ensembl LCA label along the human lineage, root = 1 (Ensembl 99)
const LCA_DEPTH_HUMAN = Dict(
    label => depth for (depth, label) in enumerate([
        "Opisthokonta", "Bilateria", "Chordata", "Vertebrata", "Gnathostomata", "Euteleostomi",
        "Sarcopterygii", "Tetrapoda", "Amniota", "Mammalia", "Theria", "Eutheria", "Boreoeutheria",
        "Euarchontoglires", "Primates", "Haplorrhini", "Simiiformes", "Catarrhini", "Hominoidea",
        "Hominidae", "Homininae", "Homo sapiens",
    ])
)

# Filtered pair files (one reciprocal-best-hit pair per gene) and their YN00 counterparts
const PAIR_FILES = Dict(
    "dicty" => "../../dicty_data/filtered/paralog_filt.tsv",
    "human" => "../../dicty_data/filtered/human_paralog_info_filt.csv",
)
const YN00_FILES = Dict(
    "dicty" => "../../dicty_data/old_pairs_with_new_ds_dicty.csv",
    "human" => "../../dicty_data/old_pairs_with_new_ds_human.csv",
)
const LCA_DEPTHS = Dict("dicty" => LCA_DEPTH_DICTY, "human" => LCA_DEPTH_HUMAN)

const N_AGE_BINS = 10

"""
    lca_depth(label, depth_map)

The depth of an Ensembl LCA label; throws on a label the map does not know.
"""
function lca_depth(label, depth_map)
    haskey(depth_map, label) || error("Unknown LCA label \"$label\"; add it to the depth map in duplicate_age.jl")
    return depth_map[label]
end

"""
    rank_pairs_by_age(pairs, depth_map; ds_col = :dS)

Given pairs with `GeneID`, `ParalogID`, `LCA`, `dN` and `ds_col`, return a copy sorted youngest first
with `LCADepth`, `AgeRank` (1 = youngest), `AgeScaled` ((rank - 1) / (N - 1), 0 = youngest, 1 = oldest)
and `AgeDecile` (1 = youngest, equal-sized bins of the rank).
"""
function rank_pairs_by_age(pairs::DataFrame, depth_map; ds_col = :dS)
    ranked = copy(pairs)
    ranked.LCADepth = [lca_depth(label, depth_map) for label in ranked.LCA]
    missing_last(x) = ismissing(x) ? (1, 0.0) : (0, Float64(x))
    order = sortperm(
        collect(zip(-ranked.LCADepth, missing_last.(ranked[!, ds_col]), missing_last.(ranked.dN),
                    String.(ranked.GeneID), String.(ranked.ParalogID))))
    ranked = ranked[order, :]
    n = nrow(ranked)
    ranked.AgeRank = 1:n
    ranked.AgeScaled = n > 1 ? (ranked.AgeRank .- 1) ./ (n - 1) : zeros(n)
    ranked.AgeDecile = age_bins(ranked.AgeRank)
    return ranked
end

"""Equal-sized bins (1 = youngest) of age ranks 1..N, as `cut(rank, n_bins)` makes them."""
age_bins(ranks, n_bins = N_AGE_BINS) = levelcode.(cut(ranks, n_bins))

"""
    load_age_ranked_pairs(species; yn00 = use_yn00())

The filtered pairs of `species` ("dicty" or "human"), ranked by age. With `yn00`, pairs are ordered
within an LCA level by YN00 dS (`New_dS`) instead of Ensembl dS, and pairs without YN00 dS are dropped.
"""
function load_age_ranked_pairs(species; yn00 = use_yn00())
    pairs = CSV.read(PAIR_FILES[species], DataFrame)
    hasproperty(pairs, :LCA) || error("$(PAIR_FILES[species]) has no LCA column; rerun the pair filter script")
    if yn00
        new_ds = CSV.read(YN00_FILES[species], DataFrame)
        pairs = innerjoin(pairs, select(new_ds, :GeneID, :ParalogID, :New_dS), on = [:GeneID, :ParalogID])
        filter!(row -> !ismissing(row.New_dS), pairs)
        return rank_pairs_by_age(pairs, LCA_DEPTHS[species]; ds_col = :New_dS)
    end
    return rank_pairs_by_age(pairs, LCA_DEPTHS[species])
end

"""Where the LCA level changes along the age rank: (positions half a rank past each block, LCA labels)."""
function lca_block_marks(ranked::DataFrame)
    ends = [i for i in 1:(nrow(ranked) - 1) if ranked.LCADepth[i] != ranked.LCADepth[i + 1]]
    return ranked.AgeRank[ends] .+ 0.5, ranked.LCA[ends]
end

"""Number of pairs per (AgeDecile, LCA), for figure strips and checks."""
decile_lca_composition(ranked::DataFrame) =
    sort!(DataFrames.combine(groupby(ranked, [:AgeDecile, :LCADepth, :LCA]), nrow => :n), [:AgeDecile, order(:LCADepth, rev = true)])

"""
    pair_average_coverage(pairs, gene_range, sample_inds, genome, global_mean)

Each pair's coverage in `gene_range`, averaged over `sample_inds`, over its two genes, and divided by
`global_mean` (the measure BioinfoTools' `get_cor` correlates with dS). Returns the coverages and the
rows of `pairs` they belong to.
"""
function pair_average_coverage(pairs::DataFrame, gene_range, sample_inds, genome, global_mean)
    genes = GenomeTypes.get(genome, collect(pairs.GeneID))
    paralogs = GenomeTypes.get(genome, collect(pairs.ParalogID))
    gene_cov(gene, s) = siginrange(gene, gene_range) ? mean(getsiginrange(gene, gene_range, s)) : missing
    coverage = [mean(mean([gene_cov(g, s), gene_cov(p, s)]) for s in sample_inds) / global_mean
                for (g, p) in zip(genes, paralogs)]
    rows = findall(!ismissing, coverage)
    return Float64.(coverage[rows]), rows
end

"""
    age_cor(pairs, gene_range, sample_inds, genome, global_mean)

Spearman correlation between pair-average coverage and age rank, with a two-sided permutation p-value
(BioinfoTools' `perm_cor_2side` on the ranks). Returns `(p, ρ)`, like `get_cor`.
"""
function age_cor(pairs::DataFrame, gene_range, sample_inds, genome, global_mean)
    coverage, rows = pair_average_coverage(pairs, gene_range, sample_inds, genome, global_mean)
    return EnrichmentUtils.perm_cor_2side(Float64.(tiedrank(coverage)), Float64.(tiedrank(pairs.AgeRank[rows])))
end

"""
    lca_groups(ranked; min_n = 20)

Group consecutive LCA levels of an age-ranked pair table, youngest first, so every group holds at least
`min_n` pairs: a level with fewer pairs is merged with the next older levels until the group is large
enough, and a small remainder at the old end joins the group before it. Returns one label per row
("Homo sapiens", or "Homininae–Euarchontoglires" for a merged span) and the labels in age order.
"""
function lca_groups(ranked::DataFrame; min_n = 20)
    levels = DataFrames.combine(groupby(ranked, [:LCADepth, :LCA]), nrow => :n)
    sort!(levels, :LCADepth, rev = true)
    spans = Vector{Vector{Int}}()  # row indices of `levels` in each group
    current = Int[]
    for i in 1:nrow(levels)
        push!(current, i)
        if sum(levels.n[current]) >= min_n
            push!(spans, current)
            current = Int[]
        end
    end
    if !isempty(current)
        isempty(spans) ? push!(spans, current) : append!(spans[end], current)
    end
    span_label(span) = length(span) == 1 ? levels.LCA[only(span)] :
        "$(levels.LCA[first(span)])–$(levels.LCA[last(span)])"
    label_of_depth = Dict(levels.LCADepth[i] => span_label(span) for span in spans for i in span)
    return [label_of_depth[d] for d in ranked.LCADepth], span_label.(spans)
end
