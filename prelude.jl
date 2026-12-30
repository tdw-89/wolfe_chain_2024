# Shared setup for every Julia script, included as include("../prelude.jl") from the script folders.
#
# It makes the repository root the working directory, so data paths (src/paths.jl) resolve wherever a
# script is run from, activates the project, loads the packages every script uses, and includes the shared
# code in src/.
using Pkg
cd(@__DIR__)
Pkg.activate(".")

# Custom library
using BioinfoTools
using .LoadGFF
using .GenomicData
using .GenomeTypes
using .EnrichmentUtils

# Common packages
using CSV
using CategoricalArrays
using DataFrames
using HypothesisTests
using JSON
using MultipleTesting
using PlotlyJS
using Random
using Serialization
using StatsBase
using Statistics

# Colour range of the z-scored heatmaps
const z_min = -1
const z_max = 1

# Fixed seed so permutation-test p-values are reproducible
Random.seed!(1)

# First positional command-line argument: life-cycle stage ("All", "V", "M" or "F")
stage_arg(default="All") = (pos = filter(a -> !startswith(a, "--"), ARGS); isempty(pos) ? default : pos[1])

include("src/paths.jl")
include("src/figure_style.jl")
include("src/loading.jl")
include("src/enrichment.jl")
include("src/regression.jl")
include("src/duplicate_age.jl")

# Statistical results are written to STATS_DIR as CSV files
write_stats(name, df) = CSV.write(joinpath(STATS_DIR, "$name.csv"), df)

# Effect size r = |Z| / √N for a Mann–Whitney U test (normal approximation; for the exact test, σ is
# computed without a tie correction).
function mwu_r(test)
    nx, ny = test.nx, test.ny
    σ = hasproperty(test, :sigma) ? test.sigma : sqrt(nx * ny * (nx + ny + 1) / 12)
    return abs(test.U - nx * ny / 2) / σ / √(nx + ny)
end

# One row summarising a Mann–Whitney U test of x vs y
mwu_row(label, x, y) = (test = MannWhitneyUTest(x, y);
    (Test = label, n1 = length(x), n2 = length(y), median1 = median(x), median2 = median(y),
     U = test.U, r = mwu_r(test), p = pvalue(test)))

# One row summarising a Kruskal–Wallis test, with η² = (H - k + 1) / (N - k)
function kw_row(label, test::KruskalWallisTest)
    k, N = length(test.n_i), sum(test.n_i)
    return (Test = label, H = test.H, df = test.df, N = N, eta2 = (test.H - k + 1) / (N - k), p = pvalue(test))
end
