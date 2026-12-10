include("prelude.jl")
include("duplicate_age.jl")

using Serialization
using CategoricalArrays
using JSON

using .EnrichmentUtils

reload_peak_data = false
NEWDS = use_yn00()  # --yn00: order pairs within an LCA level by YN00 dS instead of Ensembl Compara dS
sfx = NEWDS ? "_newds" : ""

# function for serializing enrichment vectors to JSON for use in R
function serialize_to_json(file_path, vecs)
    mark_names = ["K9me3"]
    
    open(file_path, "w") do file
        JSON.print(file, Dict([mark => vs for (mark, vs) in zip(mark_names, vecs)]), 4)

    end
end

# Human genomic data
human_gff = "../../dicty_data/mammals/primates/h_sapiens/Ensembl_99/Homo_sapiens.GRCh38.99.gff3"
human_paralog_info = "../../dicty_data/filtered/human_paralog_info_filt.csv"
peak_data_dir = "../../dicty_data/mammals/primates/h_sapiens/ENCODE_histone_mods/"
chrom_lengths_file = "../../dicty_data/mammals/primates/h_sapiens/Ensembl_99/chromosome_lengths.txt"
cds_id_file = "../../dicty_data/mammals/primates/h_sapiens/Ensembl_99/CDS_IDs.txt"
nmd_id_file = "../../dicty_data/mammals/primates/h_sapiens/Ensembl_99/nmd_candidate_ids.txt"
singleton_file = "../../dicty_data/filtered/human_singletons_filt.csv"

# Load the reference
human_ref = loadgenome(human_gff, chrom_lengths_file)
cds_df = CSV.read(cds_id_file, DataFrame, header=false)
nmd_df = CSV.read(nmd_id_file, DataFrame, header=false)

peak_data = nothing
# Add the peak data
if reload_peak_data
    peak_files = 
        reduce(vcat, [[joinpath(root, fn) for fn in files] for (root, dirs, files) in walkdir(peak_data_dir) if contains(lowercase(root), "h3k9me3")]) |>
        filter(fn -> contains(fn, ".bed.gz")) |>
        unique
    peak_data = binpeaks(peak_files, chrom_lengths_file)
    serialize("../../dicty_data/julia_serialized/human_h3k9me3_exper.jls", peak_data)

else
    peak_data = deserialize("../../dicty_data/julia_serialized/human_h3k9me3_exper.jls")

end

addtogenes!(human_ref, peak_data)
peak_data = nothing
GC.gc()

# Load the paralog info, ranked by duplication age (duplicate_age.jl): Ensembl LCA level first, then dS
# within a level. Every pair is kept; no dS cutoff.
paralog_data = load_age_ranked_pairs("human"; yn00=NEWDS)
CSV.write("../../dicty_data/paralog_data_human$sfx.csv", paralog_data)
ranked_pairs = copy(paralog_data)
# Column 3 is the grouping variable of the BioinfoTools plotting functions: age rank, binned into deciles
select!(paralog_data, ["GeneID", "ParalogID", "AgeRank"])

# Get the global signal distribution for H3K9me3 from TSS-500:TSS+500 for all coding genes
gene_range = GeneRange(TSS(), TES(), -500, 500)
sample_inds = collect(eachindex(human_ref.genes[2][1].samples))

filtered_coding_genes = [
    gene for gene in human_ref.genes[2]
    if gene.id in cds_df[!, 1] && gene.id ∉ nmd_df[!, 1]
]

get_mean_sig(gene, gene_range, sample_inds) = mean([mean(getsiginrange(gene, gene_range, sample_ind)) for sample_ind in sample_inds])
get_global_mean(gene_list, gene_range, sample_inds) = mean([get_mean_sig(gene, gene_range, sample_inds) for gene in gene_list])
get_global_std_dev(gene_list, gene_range, sample_inds) = std([get_mean_sig(gene, gene_range, sample_inds) for gene in gene_list])

global_dist = EnrichmentUtils.SignalDistribution(
    get_global_mean(filtered_coding_genes, gene_range, sample_inds),
    get_global_std_dev(filtered_coding_genes, gene_range, sample_inds)
)

# Plot the enrichment
tss_enrich = plot_enrich_region(paralog_data,
                                human_ref.genes[2],
                                [sample_inds],
                                [GeneRange(TSS(), TSS(), -500, -1)],
                                fold_change_over_mean=false,
                                global_means=[global_dist],
                                z_min=z_min,
                                z_max=z_max,
                                return_figs=true)

serialize("../../dicty_data/julia_serialized/human_tss_enrich_plots_dS$sfx.jls", tss_enrich)

body_enrich = plot_enrich_percent(paralog_data,
                    human_ref.genes[2],
                    [sample_inds],
                    fold_change_over_mean=false,
                    global_means=[global_dist],
                    z_min=z_min,
                    z_max=z_max,
                    return_figs=true)
serialize("../../dicty_data/julia_serialized/human_body_enrich_plots_dS$sfx.jls", body_enrich)

tes_enrich = plot_enrich_region(paralog_data,
                                human_ref.genes[2],
                                [sample_inds],
                                [GeneRange(TES(), TES(), 1, 500)],
                                fold_change_over_mean=false,
                                global_means=[global_dist],
                                z_min=z_min,
                                z_max=z_max,
                                return_figs=true)
serialize("../../dicty_data/julia_serialized/human_tes_enrich_plots_dS$sfx.jls", tes_enrich)

bar_plots, kw_test, means_vecs = plot_bar(
    paralog_data,
    human_ref.genes[2],
    [sample_inds],
    [GeneRange(TSS(), TES(), -500, 500)],
    [global_dist],
    [z_min, z_max],
    fold_change_over_mean=false, 
    return_figs=true,
    horizontal=false)

p_vals_perm_cor = age_cor(
    paralog_data,
    GeneRange(TSS(),TES(), -500, 500),
    sample_inds,
    human_ref,
    global_dist.mean
    )

serialize("../../dicty_data/julia_serialized/human_bar_plots_dS$sfx.jls", bar_plots)
serialize_to_json("../../dicty_data/julia_serialized/means_vecs_dS_human$sfx.json", means_vecs)

# H3K9me3 vs duplicate age in human paralogs: Kruskal–Wallis across age deciles and permutation test of the
# Spearman correlation between pair-average coverage and age rank
stats = DataFrame([kw_row("H3K9me3", only(kw_test))])
rename!(stats, :Test => :Mark, :H => :KW_H, :df => :KW_df, :N => :KW_N, :p => :KW_p)
stats.r = [p_vals_perm_cor[2]]
stats.r_p = [p_vals_perm_cor[1]]
write_stats("enrichment_vs_ds_human$sfx", stats)

# H3K9me3 by LCA level (Ensembl dS): each pair's average coverage over TSS-500..TES+500, z-scored against
# all coding genes as in the box plots, with the pair's LCA group (levels with < 20 pairs merged). Read by
# make_figures.jl (age supplementary figure); Kruskal–Wallis across LCA groups.
if !NEWDS
    ranked_pairs.LCAGroup, lca_group_order = lca_groups(ranked_pairs)
    by_lca = select(ranked_pairs, :GeneID, :ParalogID, :LCA, :LCAGroup, :AgeRank, :AgeDecile)
    by_lca.LCAGroupIndex = indexin(by_lca.LCAGroup, lca_group_order)
    coverage, rows = pair_average_coverage(by_lca, gene_range, sample_inds, human_ref, 1.0)
    z = fill(NaN, nrow(by_lca))
    z[rows] = (coverage .- global_dist.mean) ./ global_dist.std_dev
    by_lca.H3K9me3 = z
    CSV.write("../../dicty_data/pair_coverage_by_age_human.csv", by_lca)
    groups = [z[rows][by_lca.LCAGroupIndex[rows] .== g] for g in eachindex(lca_group_order)]
    lca_stats = DataFrame([kw_row("H3K9me3", KruskalWallisTest(filter(!isempty, groups)...))])
    lca_stats.Groups .= join(lca_group_order, "; ")
    lca_stats.Medians .= join([isempty(g) ? "NA" : string(round(median(g), digits=3)) for g in groups], "; ")
    write_stats("enrichment_by_lca_human", lca_stats)
end
