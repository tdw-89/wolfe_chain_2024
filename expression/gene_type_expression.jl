# Expression of D. discoideum TE genes vs non-TE genes (Figure S2).
include("../prelude.jl")

te_ids = read_ids(DICTY_TE_IDS)

# Load genome and expression data (including TE genes)
ref_genome = load_dicty_genome()
expr_data = CSV.read(DICTY_EXPR_WITH_TES, DataFrame)
rename!(expr_data, ["GeneID", "V", "S", "M", "F"])
select!(expr_data, ["GeneID", "V", "M", "F"])  # stages with ChIP-seq data
addexpression!(ref_genome, expr_data)

# TE and non-TE genes
te_genes_list = [gene for gene in ref_genome.genes[2] if gene.id in te_ids]
non_te_gene_list = [gene for gene in ref_genome.genes[2] if gene.id ∉ te_ids]

non_te_expression = [mean(gene.rnas[1].expression) for gene in non_te_gene_list if length(gene.rnas) > 0]
te_expression = [mean(gene.rnas[1].expression) for gene in te_genes_list if length(gene.rnas) > 0]

# Supplementary figure S2: expression of non-TE vs TE genes, log2(mean TPM over V/M/F + 0.5)
write_stats("te_gene_expression", DataFrame([mwu_row("Non-TE genes vs TE genes, log2(TPM + 0.5)",
    log2.(non_te_expression .+ 0.5), log2.(te_expression .+ 0.5))]))

fig = plot([fig_box(log2.(te_expression .+ 0.5), "TE genes", BLUE), fig_box(log2.(non_te_expression .+ 0.5), "Non-TE genes", RED)],
           fig_layout(yaxis=fig_axis(title="log<sub>2</sub>(TPM + 0.5)"), xaxis=fig_axis(showgrid=false)))
save_figure(fig, "figS02"; width=700, height=500)
