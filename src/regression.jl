# Shared pieces of the regressions of duplicate age on chromatin features, mlr_dicty.jl and pca_dicty.jl
# (included by prelude.jl).

const LOGIT_EPS = 0.001

"""Log-odds, with values clamped to [ϵ, 1 - ϵ] so that 0 and 1 stay finite."""
function logit(v::Vector{Float64})
    v = clamp.(v, LOGIT_EPS, 1 - LOGIT_EPS)
    return log.(v ./ (1 .- v))
end

logit_z(v::Vector{Float64}) = zscore(logit(v))

"""Bases between two genes (0 if they overlap), or Inf if they are on different chromosomes."""
function gene_distance(a::Gene, b::Gene)
    ismissing(a.scaffold) && error("Gene $(a.id) is missing scaffold information")
    ismissing(b.scaffold) && error("Gene $(b.id) is missing scaffold information")
    a.scaffold.name != b.scaffold.name && return Inf
    a.gene_end < b.gene_start && return b.gene_start - a.gene_end
    b.gene_end < a.gene_start && return a.gene_start - b.gene_end
    return 0
end

# Pair averages over the two genes of a pair
pair_mean_expression(genome, gid, pid) = mean([only(getexpression(get(genome, gid))), only(getexpression(get(genome, pid)))])
pair_mean_signal(genome, gid, pid, inds; range = GENE_WINDOW) =
    mean([mean_signal(get(genome, gid), range, inds), mean_signal(get(genome, pid), range, inds)])

"""
    pair_features(pairs, genome, stage)

The predictors of each pair, before transformation: pair-average expression (as added to `genome`),
pair-average coverage of each mark over the gene ± 500 bp (no ATAC for the vegetative stage) and the distance
between the two genes (Inf on different chromosomes). Columns follow those of `pairs`.
"""
function pair_features(pairs::DataFrame, genome, stage)
    df = copy(pairs)
    df.AvgExpr = [pair_mean_expression(genome, g, p) for (g, p) in zip(df.GeneID, df.ParalogID)]
    for (mark, inds) in zip(MARKS, mark_sample_inds(stage))
        df[!, mark] = [pair_mean_signal(genome, g, p, inds) for (g, p) in zip(df.GeneID, df.ParalogID)]
    end
    df.ParalogDist = [Float64(gene_distance(get(genome, g), get(genome, p))) for (g, p) in zip(df.GeneID, df.ParalogID)]
    return df
end

"""
    prepare_predictors!(df, marks; standardize_all = false)

Turn the output of `pair_features` into regression predictors, in place:
- `Has<mark>`: 1 if the pair has any coverage of the mark, else 0; `SameChrom`: 1 if the genes share a chromosome;
- `AvgExpr` (log2 expression): z-scored;
- coverage: logit then z-score of the non-zero values, 0 otherwise (the indicator carries the zeros);
- `ParalogDist`: log10(distance + 1) then z-score over pairs on one chromosome, 0 otherwise.
With `standardize_all` (for the PCA) every predictor column, indicators included, is then z-scored.
Predictors are the columns after `GeneID`, `ParalogID` and the response.
"""
function prepare_predictors!(df::DataFrame, marks; standardize_all = false)
    for mark in marks
        df[!, "Has$mark"] = ifelse.(df[!, mark] .> 0, 1, 0)
    end
    same_chrom = isfinite.(df.ParalogDist)
    df.SameChrom = ifelse.(same_chrom, 1, 0)
    df.AvgExpr = zscore(df.AvgExpr)
    for mark in marks
        covered = df[!, mark] .> 0
        df[covered, mark] = logit_z(df[covered, mark])
    end
    df.ParalogDist[same_chrom] = zscore(log10.(df.ParalogDist[same_chrom] .+ 1))
    df.ParalogDist[.!same_chrom] .= 0
    if standardize_all
        for col in names(df)[4:end]
            df[!, col] = zscore(Float64.(df[!, col]))
        end
    end
    return df
end

# Labels of the predictors in tables and figures
const PREDICTOR_LABELS = Dict(
    "AvgExpr" => "Expression (pair average)",
    "H3K27ac" => "H3K27ac (coverage)",
    "H3K4me3" => "H3K4me3 (coverage)",
    "H3K9me3" => "H3K9me3 (coverage)",
    "ATAC" => "ATAC (coverage)",
    "ParalogDist" => "Paralog pair distance",
    "HasH3K27ac" => "H3K27ac (presence)",
    "HasH3K4me3" => "H3K4me3 (presence)",
    "HasH3K9me3" => "H3K9me3 (presence)",
    "HasATAC" => "ATAC (presence)",
    "SameChrom" => "Same chromosome",
)
