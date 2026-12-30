# The youngest D. discoideum paralogs (the two youngest age deciles of the pairs with expression data): which
# genes have H3K9me3, H3K27ac, H3K4me3 and ATAC peaks, and their expression (Figure 4, drawn by
# reporting/youngest_paralogs_upset.R from youngest_paralogs.csv).
include("../prelude.jl")

const YOUNGEST_DECILES = 2

# Expression: log2(mean TPM over V, M and F + 0.5)
expr_data = load_dicty_expression()
gene_expr = Dict(zip(expr_data.GeneID, expr_data.Avg))

# Paralog pairs ranked by duplicate age, restricted to pairs with expression data for both genes
paralog_data = load_age_ranked_pairs("dicty")
select!(paralog_data, ["GeneID", "ParalogID", "AgeRank"])
filter!(row -> haskey(gene_expr, row.GeneID) && haskey(gene_expr, row.ParalogID), paralog_data)

# Load genome and peak data
ref_genome = load_dicty_genome()
addtogenes!(ref_genome, load_dicty_peaks())

# Age deciles (1 = youngest) of the pairs with expression data
deciles = age_bins(paralog_data.AgeRank)
youngest = deciles .<= YOUNGEST_DECILES
youngest_genes = get(ref_genome, String.(vcat(paralog_data.GeneID[youngest], paralog_data.ParalogID[youngest])))

# Each gene's marks (a peak within the gene ± 500 bp in any stage) and its expression
k27ac_inds, k4me3_inds, k9me3_inds, atac_inds = mark_sample_inds()
youngest_df = DataFrame(
    :GeneID => [gene.id for gene in youngest_genes],
    :HasK9me3 => [has_signal(gene, k9me3_inds) for gene in youngest_genes],
    :HasK27ac => [has_signal(gene, k27ac_inds) for gene in youngest_genes],
    :HasK4me3 => [has_signal(gene, k4me3_inds) for gene in youngest_genes],
    :HasATAC => [has_signal(gene, atac_inds) for gene in youngest_genes],
    :Expr => [gene_expr[gene.id] for gene in youngest_genes],
)
CSV.write(data_path("youngest_paralogs.csv"), youngest_df)

# Figure 4 statistics: youngest paralogs with vs without H3K9me3
k9 = youngest_df.HasK9me3
write_stats("youngest_paralogs", DataFrame([
    mwu_row("Expression (log2 TPM + 0.5), with vs without H3K9me3", youngest_df.Expr[k9], youngest_df.Expr[.!k9])]))
write_stats("youngest_paralogs_overlaps", DataFrame(
    Set = ["Youngest genes", "H3K9me3", "H3K9me3 and any activating feature", "H3K9me3 and ATAC",
           "H3K9me3 and H3K27ac", "H3K9me3 and H3K4me3"],
    N = [nrow(youngest_df), sum(k9), sum(k9 .& (youngest_df.HasATAC .| youngest_df.HasK27ac .| youngest_df.HasK4me3)),
         sum(k9 .& youngest_df.HasATAC), sum(k9 .& youngest_df.HasK27ac), sum(k9 .& youngest_df.HasK4me3)]))
