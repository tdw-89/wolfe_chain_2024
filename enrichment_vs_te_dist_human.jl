include("prelude.jl")
include("duplicate_age.jl")

using GaussianMixtures
using GLM
using StatsModels
using MultipleTesting
using Random
using Serialization

using .EnrichmentUtils
using .RepeatUtils

function perm_test(
    stat_func::F,
    group1::Vector{M},
    group2::Vector{N}; n_permutations=10_000
    ) where { F <: Function, M <: Number, N <: Number }
    group2_copy = copy(group2) # To avoid modifying the original group2 during shuffling
    observed_stat = stat_func(group1, group2)
    count_extreme = 0
    for _ in 1:n_permutations
        shuffle!(group2_copy)
        perm_stat = stat_func(group1, group2_copy)
        if abs(perm_stat) >= abs(observed_stat)
            count_extreme += 1
        end
    end
    p_value = (count_extreme + 1) / (n_permutations + 1) # Add 1 to numerator and denominator for continuity correction
    return observed_stat, p_value
end

function get_statistic(test)
    if hasproperty(test, :U)
        return (Float64(getproperty(test, :U)), "U")
    elseif hasproperty(test, :ω)
        return (Float64(getproperty(test, :ω)), "ω")  # odds ratio parameter
    else
        error("Unsupported test type for statistic extraction: $(typeof(test))")
    end
end

# Group sizes; the Fisher tables below have one column per group
group_sizes(test) = hasproperty(test, :nx) ? (test.nx, test.ny) : (test.a + test.c, test.b + test.d)

function record_test!(results::DataFrame, label::AbstractString, test, description::AbstractString)
    stat_val, stat_sym = get_statistic(test)
    n1, n2 = group_sizes(test)
    push!(results, (String(label), Float64(pvalue(test)), stat_val, stat_sym, n1, n2, String(description)))
    return test
end

reload_peak_data = true
te_type = "TE"

# Peak files
# chip_peak_file_dir = "../../dicty_data/wang_et_al/processed/run_1_ensembl52/"
chip_peak_file_dir = "../../dicty_data/mammals/primates/h_sapiens/ENCODE_histone_mods/"

# Genome data
gff_source = "../../dicty_data/mammals/primates/h_sapiens/Ensembl_99/Homo_sapiens.GRCh38.99.gff3"
chrom_lengths_file = "../../dicty_data/mammals/primates/h_sapiens/Ensembl_99/chromosome_lengths.txt"
te_dist_file = "../../dicty_data/te_distance_human_$te_type.csv"
te_density_file = "../../dicty_data/te_density/te_density_human.csv"

# Dosage sensitivity data:
te_predictions_file = "../../dicty_data/lift_over_data_filtered.csv"
mismatch_file = "../../dicty_data/lift_over_data_mismatches.csv"

# Load the genome data:
ref_genome = loadgenome(gff_source, chrom_lengths_file)

# Load the TE distance data:
te_dist_df = CSV.read(te_dist_file, DataFrame)

# Load the paralog data, ranked by duplication age (duplicate_age.jl). Every pair is kept; no dS cutoff.
paralog_data = load_age_ranked_pairs("human"; yn00=false)
select!(paralog_data, ["GeneID", "ParalogID", "dS", "LCA", "AgeRank", "AgeDecile"])

fig = plot(histogram(x=paralog_data.LCA), Layout(title="Paralog pairs by last common ancestor", xaxis=attr(title="LCA")))
savefig(fig, "../../dicty_data/paralog_dS_histogram.html")

# Load peak data
if reload_peak_data
    peak_files = reduce(vcat, [map(fn -> joinpath(root, fn), files) for (root, dir, files) in walkdir(chip_peak_file_dir)])
    peak_files = filter(fn -> endswith(fn, ".bed") || endswith(fn, ".bed.gz"), peak_files)
    peak_files = filter(fn -> contains(fn, "k9me3"), peak_files)
    peak_data = binpeaks(peak_files, chrom_lengths_file)
    serialize("../../dicty_data/julia_serialized/human_h3k9me3_exper.jls", peak_data)
else
    peak_data = deserialize("../../dicty_data/julia_serialized/human_h3k9me3_exper.jls")
end

addtogenes!(ref_genome, peak_data)

# Which genes have K9me3?
ids_with_k9me3 = []

for id in te_dist_df.GeneID

    gene = get(ref_genome, id)
    
    has_k9 = any([
        any(sum(getsiginrange(gene, GeneRange(TSS(), TES(), -500, 500), ind)) > 0) for ind in eachindex(gene.samples)
    ])
    if has_k9
        push!(ids_with_k9me3, id)
    end
end

# Collect test results per group for within-group BH adjustment
new_results_table() = DataFrame(
    Test=String[],
    PValue=Float64[],
    TestStatistic=Float64[],
    StatisticSymbol=String[],
    N1=Int[],
    N2=Union{Missing, Int}[],
    Description=String[]
)
group_a_results = new_results_table()
group_b_results = new_results_table()
# BEGIN GROUP A

# TE distance distribution among filtered coding genes vs paralogs without H3K9me3:
paralog_ids = vcat(paralog_data.GeneID, paralog_data.ParalogID)
te_distances = te_dist_df.Distance[te_dist_df.Distance .!= Inf .&& map(id -> id ∉ paralog_ids && id ∉ ids_with_k9me3, te_dist_df.GeneID)]
te_distances_dups = te_dist_df.Distance[te_dist_df.Distance .!= Inf .&& map(id -> id ∈ paralog_ids && id ∉ ids_with_k9me3, te_dist_df.GeneID)]

# What proportion of non-paralog genes overlap a TE vs. paralog genes?
cont_table = [count(d -> d == 0, te_distances) count(d -> d == 0, te_distances_dups);
              count(d -> d > 0, te_distances) count(d -> d > 0, te_distances_dups)]

# Are the two distributions significantly different? (A: Yes - All TEs) <- 0.0010287722758197094
record_test!(group_a_results,
    "MannWhitneyUTest (TE distance; non-paralog vs paralog; excluding H3K9me3)",
    MannWhitneyUTest(te_distances, te_distances_dups),
    "Mann–Whitney U test: compares TE-distance distributions between non-paralog and paralog genes (excluding genes with H3K9me3); U is the rank-sum-based test statistic.")

# Are the proportions of genes overlapping a TE significantly different between paralogs and non-paralogs? (A: Yes - All TEs) -> 0.0021563409800988667
record_test!(group_a_results,
    "FisherExactTest (TE overlap vs no overlap; non-paralog vs paralog; excluding H3K9me3)",
    FisherExactTest(cont_table[1, 1], cont_table[1, 2], cont_table[2, 1], cont_table[2, 2]),
    "Fisher's exact test on a 2×2 table: tests whether the TE-overlap proportion (Distance==0) differs between non-paralog and paralog genes (excluding genes with H3K9me3).")

# What is the distribution of TE distances among coding genes w/ vs. w/o H3K9me3?
# What about among just the filtered paralogs?
te_distances_k9me3 = te_dist_df.Distance[te_dist_df.Distance .!= Inf .&& map(id -> id ∈ ids_with_k9me3 && id ∉ paralog_ids, te_dist_df.GeneID)]
te_distances_no_k9me3 = te_dist_df.Distance[te_dist_df.Distance .!= Inf .&& map(id -> id ∉ ids_with_k9me3 && id ∉ paralog_ids, te_dist_df.GeneID)]

# Is the distribution of TE distances significantly different between genes with and without K9me3? (A: Yes - All TEs) -> 2.6419280524529124e-78
plot([box(y=te_distances_k9me3, name="TE Distance w/ K9me3", marker_color="blue"), 
      box(y=te_distances, name="TE Distance w/o k9me3", marker_color="red")])
record_test!(group_a_results,
    "MannWhitneyUTest (TE distance; with vs without H3K9me3; non-paralogs)",
    MannWhitneyUTest(te_distances_k9me3, te_distances_no_k9me3),
    "Mann–Whitney U test: compares TE-distance distributions between non-paralog genes with H3K9me3 vs without.")
cont_table = [count(d -> d == 0, te_distances_k9me3) count(d -> d == 0, te_distances_no_k9me3); 
              count(d -> d > 0, te_distances_k9me3) count(d -> d > 0, te_distances_no_k9me3)]

# Are the proportions of all genes overlapping a TE significantly different between genes with and without K9me3? (A: Yes - All TEs) -> 0.0021563409800988667
record_test!(group_a_results,
    "FisherExactTest (TE overlap vs no overlap; with vs without H3K9me3; non-paralogs)",
    FisherExactTest(cont_table[1, 1], cont_table[1, 2], cont_table[2, 1], cont_table[2, 2]),
    "Fisher's exact test on a 2×2 table: tests whether the TE-overlap proportion (Distance==0) differs between non-paralog genes with H3K9me3 vs without.")

# Are the distributions of TE distances significantly different between paralogs with and without K9me3? (A: Yes - All TEs) -> 1.9360047325770461e-59
te_distances_k9me3_dups = te_dist_df.Distance[te_dist_df.Distance .!= Inf .&& map(id -> id ∈ ids_with_k9me3 && id ∈ paralog_ids, te_dist_df.GeneID)]
te_distances_no_k9me3_dups = te_dist_df.Distance[te_dist_df.Distance .!= Inf .&& map(id -> !(id ∈ ids_with_k9me3) && id ∈ paralog_ids, te_dist_df.GeneID)]
fig = plot([box(y=log10.(te_distances_k9me3_dups .+ 1), name="TE Distance w/ K9me3 (Paralogs)", marker_color="blue"), 
      box(y=log10.(te_distances_no_k9me3_dups .+ 1), name="TE Distance w/o k9me3 (Paralogs)", marker_color="red")],
      Layout(yaxis=attr(title="log10(TE Distance)"), plot_bgcolor="rgba(0,0,0,0)"))
record_test!(group_a_results,
    "MannWhitneyUTest (TE distance; paralogs with vs without H3K9me3)",
    MannWhitneyUTest(te_distances_k9me3_dups, te_distances_no_k9me3_dups),
    "Mann–Whitney U test: compares TE-distance distributions between paralogs with H3K9me3 vs without.")
savefig(fig, joinpath(@__DIR__, "../../dicty_data", "te_distance_by_k9me3_status_paralogs_human.html"))

# Are the ratios of TE overlap significantly different between paralogs with and without K9me3? (A: Yes - All TEs) -> 25.493113707490779e-66
plot(bar(x=["Paralogs With H3K9me3", "Paralogs Without H3K9me3"], 
         y=[count(d -> d == 0, te_distances_k9me3_dups)/length(te_distances_k9me3_dups), 
            count(d -> d == 0, te_distances_no_k9me3_dups)/length(te_distances_no_k9me3_dups)]),
            Layout(yaxis=attr(title="% Overlapping a TE", range=[0, 1])))
cont_table = [count(d -> d == 0, te_distances_k9me3_dups) count(d -> d == 0, te_distances_no_k9me3_dups); 
              count(d -> d > 0, te_distances_k9me3_dups) count(d -> d > 0, te_distances_no_k9me3_dups)]

record_test!(group_a_results,
    "FisherExactTest (TE overlap vs no overlap; paralogs with vs without H3K9me3)",
    FisherExactTest(cont_table[1, 1], cont_table[1, 2], cont_table[2, 1], cont_table[2, 2]),
    "Fisher's exact test on a 2\u00d72 table: tests whether the TE-overlap proportion (Distance==0) differs between paralogs with H3K9me3 vs without.")

# Benjamini-Hochberg correction across all Group A p-values
group_a_results.PValueAdjusted = adjust(group_a_results.PValue, BenjaminiHochberg())

# END GROUP A
# BEGIN GROUP B

# Triplosensitivity vs. TE distance vs. K9me3:
mapped_ts_predictions_df = CSV.read(te_predictions_file, DataFrame)
select!(mapped_ts_predictions_df, ["gene_id_GRCh38", "gene_name_liftover_GRCh37", "pTriplo_liftover_GRCh37"])
rename!(mapped_ts_predictions_df, Dict(:gene_id_GRCh38 => :GeneID, :gene_name_liftover_GRCh37 => :Gene, :pTriplo_liftover_GRCh37 => :pTriplo))

# Individual gene sensitivity vs. TE distance vs. K9me3:
indiv_df = DataFrame(
    :GeneID => vcat(paralog_data.GeneID, paralog_data.ParalogID)
)
indiv_df = innerjoin(indiv_df, mapped_ts_predictions_df, on=:GeneID)

insertcols!(indiv_df, :TEDistance => 0.0, :HasK9me3 => false)
indiv_df.TEDistance = [only(te_dist_df.Distance[te_dist_df.GeneID .== gene_id]) for gene_id in indiv_df.GeneID]
indiv_df.HasK9me3 = [gene_id ∈ ids_with_k9me3 for gene_id in indiv_df.GeneID]

# Join TE density data (upstream, internal, downstream scores per gene)
te_density_df = CSV.read(te_density_file, DataFrame)
rename!(te_density_df, :Gene_ID => :GeneID)
indiv_df = innerjoin(indiv_df, te_density_df, on=:GeneID)

isinteractive() && display(plot([
    box(y=indiv_df.pTriplo[indiv_df.HasK9me3 .== true], name="With K9me3", marker_color="blue"),
    box(y=indiv_df.pTriplo[indiv_df.HasK9me3 .== false], name="Without K9me3", marker_color="red")
],
Layout(plot_bgcolor="rgba(0,0,0,0)",
yaxis=attr(gridcolor="lightgray",
           gridwidth=1.5))
))

# Are paralogs with H3K9me3 more likely to be triplosensitive? (A: No - 0.6909564111737734)
record_test!(group_b_results,
    "MannWhitneyUTest (pTriplo; paralogs with vs without H3K9me3)",
    MannWhitneyUTest(indiv_df.pTriplo[indiv_df.HasK9me3 .== true], indiv_df.pTriplo[indiv_df.HasK9me3 .== false]),
    "Mann–Whitney U test: compares triplosensitivity scores (pTriplo) between paralogs with H3K9me3 vs without.")

isinteractive() && display(plot([
    box(y=indiv_df.pTriplo[indiv_df.Internal .> 0], name="Internal TE density > 0", marker_color="blue"),
    box(y=indiv_df.pTriplo[indiv_df.Internal .<= 0], name="Internal TE density = 0", marker_color="red")
],
Layout(plot_bgcolor="rgba(0,0,0,0)",
yaxis=attr(gridcolor="lightgray",
           gridwidth=1.5))))

# Are genes with internal TE density more likely to be triplosensitive?
record_test!(group_b_results,
    "MannWhitneyUTest (pTriplo; Internal TE density > 0 vs = 0)",
    MannWhitneyUTest(indiv_df.pTriplo[indiv_df.Internal .> 0], indiv_df.pTriplo[indiv_df.Internal .<= 0]),
    "Mann–Whitney U test: compares pTriplo between paralogs with non-zero internal TE density vs zero internal TE density.")

# Figure S12: pTriplo by H3K9me3 status (A, violin plot) and by TE overlap of the gene body (B)
has_te = indiv_df.Internal .> 0
triplo_fig = plot([
        fig_violin(indiv_df.pTriplo[indiv_df.HasK9me3], "With H3K9me3", BLUE; xaxis="x1", yaxis="y1"),
        fig_violin(indiv_df.pTriplo[.!indiv_df.HasK9me3], "Without H3K9me3", RED; xaxis="x1", yaxis="y1"),
        fig_box(indiv_df.pTriplo[has_te], "TE overlap", BLUE; xaxis="x2", yaxis="y2"),
        fig_box(indiv_df.pTriplo[.!has_te], "No TE overlap", RED; xaxis="x2", yaxis="y2")],
    fig_layout(xaxis1=fig_axis(domain=[0, 0.45], anchor="y1", showgrid=false),
               yaxis1=fig_axis(anchor="x1", title="pTriplo", range=[0, 1.02]),
               xaxis2=fig_axis(domain=[0.55, 1], anchor="y2", showgrid=false),
               yaxis2=fig_axis(anchor="x2", range=[0, 1.02]),
               margin=attr(l=70, r=20, t=40, b=50),
               annotations=[attr(text="<b>A</b>", x=0, y=1, xref="paper", yref="paper", xanchor="right", yanchor="bottom", showarrow=false, xshift=-40),
                            attr(text="<b>B</b>", x=0.55, y=1, xref="paper", yref="paper", xanchor="right", yanchor="bottom", showarrow=false, xshift=-40)]))
save_figure(triplo_fig, "figS12"; width=1000, height=450)

# Permutation tests (10,000 permutations): Spearman correlation between pTriplo and each TE density
# component, over all paralogs with a pTriplo score
ptriplo    = collect(Float64, indiv_df.pTriplo)
upstream   = collect(Float64, indiv_df.Upstream)
internal   = collect(Float64, indiv_df.Internal)
downstream = collect(Float64, indiv_df.Downstream)

perm_results = Tuple{String, Tuple{Float64, Float64}, String}[]

push!(perm_results, (
    "Internal",
    perm_test(corspearman, ptriplo, internal),
    "Permutation test (Spearman ρ): correlation between pTriplo and internal TE density"
))

for (region_name, density) in [("Upstream", upstream), ("Downstream", downstream)]
    push!(perm_results, (
        "$region_name",
        perm_test(corspearman, ptriplo, density),
        "Permutation test (Spearman ρ): correlation between pTriplo and $region_name TE density"
    ))
end

# Push permutation results into group_b_results (raw p-values; adjusted below with all Group B tests)
for i in eachindex(perm_results)
    label, (statistic, raw_p), description = perm_results[i]
    push!(group_b_results, (label, raw_p, statistic, "\u03c1", nrow(indiv_df), missing, description))
end

# Benjamini-Hochberg correction across all Group B p-values
group_b_results.PValueAdjusted = adjust(group_b_results.PValue, BenjaminiHochberg())

# END GROUP B
# BEGIN GROUP C: triplosensitivity and duplicate age

# Each gene takes the age of its pair
gene_age = Dict(id => (row.AgeRank, row.AgeDecile, row.LCA)
                for row in eachrow(paralog_data) for id in (row.GeneID, row.ParalogID))
indiv_df.AgeRank = [gene_age[id][1] for id in indiv_df.GeneID]
indiv_df.AgeDecile = [gene_age[id][2] for id in indiv_df.GeneID]
indiv_df.LCA = [gene_age[id][3] for id in indiv_df.GeneID]
age_deciles = sort(unique(indiv_df.AgeDecile))
age_results = DataFrame(Test=String[], Statistic=String[], Value=Float64[], N=Int[], PValue=Float64[], Description=String[])

# Does pTriplo change with duplicate age?
kw_age = KruskalWallisTest([indiv_df.pTriplo[indiv_df.AgeDecile .== d] for d in age_deciles]...)
push!(age_results, ("Kruskal-Wallis (pTriplo across age deciles)", "H", kw_age.H, sum(kw_age.n_i), pvalue(kw_age),
    "Kruskal–Wallis test: pTriplo of paralog genes across the ten age deciles of their pairs."))
rho_age, p_rho_age = perm_test(corspearman, ptriplo, collect(Float64, indiv_df.AgeRank))
push!(age_results, ("Spearman (pTriplo vs age rank)", "ρ", rho_age, nrow(indiv_df), p_rho_age,
    "Permutation test (10,000 permutations) of the Spearman correlation between pTriplo and pair age rank (1 = youngest)."))

# Is the pTriplo difference by H3K9me3 status explained by age? OLS of rank(pTriplo) on H3K9me3 presence,
# with age decile as a categorical covariate
age_model_df = DataFrame(pTriploRank = tiedrank(indiv_df.pTriplo), HasK9me3 = indiv_df.HasK9me3,
                         AgeDecile = string.(indiv_df.AgeDecile))
age_model = lm(@formula(pTriploRank ~ HasK9me3 + AgeDecile), age_model_df,
               contrasts = Dict(:AgeDecile => DummyCoding(base = "1")))
coef_table = coeftable(age_model)
k9_row = findfirst(==("HasK9me3"), coef_table.rownms)
push!(age_results, ("OLS rank(pTriplo) ~ HasK9me3 + age decile: HasK9me3", "β", coef(age_model)[k9_row],
    nobs(age_model), coef_table.cols[coef_table.pvalcol][k9_row],
    "Linear model of the rank of pTriplo on H3K9me3 presence, adjusted for age decile (categorical); β is the shift in pTriplo rank with H3K9me3."))
age_results.PValueAdjusted = adjust(age_results.PValue, BenjaminiHochberg())
write_stats("dosage_vs_age_human", age_results)

# pTriplo with vs without H3K9me3 within each age decile, BH-adjusted across deciles
per_decile = DataFrame([begin
    in_decile = indiv_df.AgeDecile .== d
    with_k9, without_k9 = indiv_df.pTriplo[in_decile .& indiv_df.HasK9me3], indiv_df.pTriplo[in_decile .& .!indiv_df.HasK9me3]
    row = mwu_row("Decile $d", with_k9, without_k9)
    merge(row, (Decile = d, LCA = join(unique(indiv_df.LCA[in_decile]), "; ")))
end for d in age_deciles])
per_decile.p_adj = adjust(per_decile.p, BenjaminiHochberg())
write_stats("ptriplo_k9_by_age_decile_human", per_decile)

# END GROUP C

# Combine all test results
test_results = vcat(group_a_results, group_b_results)

write_stats("te_tests_human_$te_type", test_results)