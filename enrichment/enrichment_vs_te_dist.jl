# TE density of D. discoideum genes by paralog and H3K9me3 status (Figures S6, S11).
include("../prelude.jl")

# Mann–Whitney U tests of total TE density (upstream + gene body + downstream), one row each
test_results = DataFrame()

# Box plots of TE density, two groups
te_density_boxes(blue, red, blue_name, red_name) =
    plot([fig_box(blue, blue_name, BLUE), fig_box(red, red_name, RED)],
         fig_layout(yaxis=fig_axis(title="TE density"), xaxis=fig_axis(showgrid=false)))

# Load the genome data:
ref_genome = load_dicty_genome()

# Load the TE density data:
te_density_df = CSV.read(DICTY_TE_DENSITY, DataFrame)
te_density_df.TotalDensity = te_density_df.Upstream .+ te_density_df.Internal .+ te_density_df.Downstream

# Load the paralog data, ranked by duplication age (duplicate_age.jl). Every pair is kept; no dS cutoff.
paralog_data = load_age_ranked_pairs("dicty")
select!(paralog_data, ["GeneID", "ParalogID", "dS", "AgeRank", "AgeDecile"])

# Load peak data
addtogenes!(ref_genome, load_dicty_peaks())

# Which genes have H3K9me3 (a peak within the gene ± 500 bp in any stage)?
ids_with_k9me3 = [id for id in te_density_df.GeneID if has_signal(get(ref_genome, id), mark_sample_inds()[3])]

# TE density among the non-TE coding genes (te_density_df) outside the analysed paralog pairs vs the genes
# in those pairs (paralog_ids):
paralog_ids = vcat(paralog_data.GeneID, paralog_data.ParalogID)
youngest_pairs = paralog_data[paralog_data.AgeDecile .<= 2,:]  # the two youngest age deciles
youngest_ids = vcat(youngest_pairs.GeneID, youngest_pairs.ParalogID)
te_densities = te_density_df.TotalDensity[map(id -> id ∉ paralog_ids && id ∉ ids_with_k9me3, te_density_df.GeneID)]
te_densities_dups = te_density_df.TotalDensity[map(id -> id ∈ paralog_ids && id ∉ ids_with_k9me3, te_density_df.GeneID)]
savefig(te_density_boxes(te_densities, te_densities_dups, "Non-paralogs", "Paralogs"),
        joinpath(HTML_DIR, "te_density_nonparalog_vs_paralog.html"))

push!(test_results, mwu_row("Non-TE genes outside paralog pairs vs paralog-pair genes (both without H3K9me3)", te_densities, te_densities_dups))

# What is the distribution of TE densities by H3K9me3 status?
te_densities_k9me3 = te_density_df.TotalDensity[map(id -> id ∈ ids_with_k9me3 && id ∉ paralog_ids, te_density_df.GeneID)]
te_densities_no_k9me3 = te_density_df.TotalDensity[map(id -> id ∉ ids_with_k9me3 && id ∉ paralog_ids, te_density_df.GeneID)]

fig = te_density_boxes(te_densities_k9me3, te_densities_no_k9me3, "With H3K9me3", "Without H3K9me3")
savefig(fig, joinpath(HTML_DIR, "te_density_by_k9me3_status.html"))
save_figure(fig, "figS06"; width=700, height=500)
push!(test_results, mwu_row("Non-TE genes outside paralog pairs, with vs without H3K9me3", te_densities_k9me3, te_densities_no_k9me3))

te_densities_k9me3_dups = te_density_df.TotalDensity[map(id -> id ∈ ids_with_k9me3 && id ∈ paralog_ids, te_density_df.GeneID)]
te_densities_no_k9me3_dups = te_density_df.TotalDensity[map(id -> !(id ∈ ids_with_k9me3) && id ∈ paralog_ids, te_density_df.GeneID)]

fig = te_density_boxes(te_densities_k9me3_dups, te_densities_no_k9me3_dups, "With H3K9me3", "Without H3K9me3")
savefig(fig, joinpath(HTML_DIR, "te_density_paralogs_by_k9me3_status.html"))
save_figure(fig, "figS11"; width=700, height=500)
push!(test_results, mwu_row("Paralog-pair genes with vs without H3K9me3", te_densities_k9me3_dups, te_densities_no_k9me3_dups))

# Youngest paralogs (two youngest age deciles)
te_densities_youngest = te_density_df.TotalDensity[map(id -> id ∈ youngest_ids, te_density_df.GeneID)]
te_densities_youngest_k9me3 = te_density_df.TotalDensity[map(id -> id ∈ youngest_ids && id ∈ ids_with_k9me3, te_density_df.GeneID)]
te_densities_youngest_no_k9me3 = te_density_df.TotalDensity[map(id -> id ∈ youngest_ids && id ∉ ids_with_k9me3, te_density_df.GeneID)]

savefig(te_density_boxes(te_densities_youngest_k9me3, te_densities_youngest_no_k9me3, "With H3K9me3", "Without H3K9me3"),
        joinpath(HTML_DIR, "te_density_youngest_paralogs_by_k9me3_status.html"))
push!(test_results, mwu_row("Youngest paralogs (age deciles 1-2) with vs without H3K9me3", te_densities_youngest_k9me3, te_densities_youngest_no_k9me3))
test_results.p_adj = adjust(test_results.p, BenjaminiHochberg())
write_stats("te_density_tests", test_results)