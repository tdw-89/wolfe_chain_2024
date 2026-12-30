# Multiple linear regression of duplicate age on the chromatin features of D. discoideum paralog pairs
# (Table 3, the per-stage and VIF tables, Figure S14).
#
# The response is the pair's age rank scaled to 0 (youngest) – 1 (oldest); every pair with expression data
# for both genes is kept. Predictors are pair averages (src/regression.jl): log2 expression, coverage of each
# mark over the gene ± 500 bp, with an indicator of any coverage, the distance between the two genes and
# whether they are on the same chromosome; prepare_predictors! describes their transformation.
#
# Usage: julia --project=. regression/mlr_dicty.jl [stage]   (stage: All, V, M or F)
include("../prelude.jl")

using GLM
using LinearAlgebra
using Printf

STAGE = stage_arg()

# Expression, log2(TPM + 0.5), of the genes in the final gene list
final_gene_list = Set(read_ids(FINAL_GENE_LIST))
expr_data = filter(row -> row.GeneID in final_gene_list, load_dicty_expression(STAGE))

# Paralog pairs ranked by duplicate age, restricted to pairs with expression data for both genes
paralog_data = load_age_ranked_pairs("dicty")
filter!(row -> row.GeneID in expr_data.GeneID && row.ParalogID in expr_data.GeneID, paralog_data)
select!(paralog_data, ["GeneID", "ParalogID", "AgeScaled"])

# Load genome, expression and peak data
ref_genome = load_dicty_genome()
addexpression!(ref_genome, expr_data)
addtogenes!(ref_genome, load_dicty_peaks(STAGE))

# Pair-average expression and coverage, and the distance between the genes
full_df = pair_features(paralog_data, ref_genome, STAGE)
mark_names = MARKS[eachindex(mark_sample_inds(STAGE))]  # no ATAC for the vegetative stage

prepare_predictors!(full_df, mark_names)

# VIFs: the diagonal of the inverse of the predictors' correlation matrix
predictor_names = names(full_df)[4:end]
cor_mat = cor(Matrix(full_df[:, predictor_names]))
vif_values = diag(inv(cor_mat))

# Correlation heatmap of the predictors
var_names = [PREDICTOR_LABELS[name] for name in predictor_names]
heatmap_fig = plot(heatmap(z=abs.(cor_mat), x=var_names, y=var_names, colorscale="Viridis", zmin=0, zmax=1,
                           colorbar=attr(title="Correlation (Absolute Value)")),
                   Layout(title="Correlation Matrix Heatmap - $STAGE", xaxis=attr(tickangle=-45), yaxis=attr(autorange="reversed")))
isinteractive() && display(heatmap_fig)
savefig(heatmap_fig, joinpath(HTML_DIR, "correlation_heatmap_$STAGE.html"))
if STAGE == "All"  # Figure S14
    # Each cell is drawn as a 20x20 block so PDF viewers do not blur the (image-embedded) heatmap
    k, up = length(var_names), 20
    centres = collect(((1:k) .- 0.5) .* up)
    values = [attr(x=centres[j], y=centres[i], text=@sprintf("%.2f", abs(cor_mat[i, j])), showarrow=false,
                   font=attr(size=12, color=abs(cor_mat[i, j]) > 0.6 ? "black" : "white")) for i in 1:k for j in 1:k]
    save_figure(plot(heatmap(z=kron(abs.(cor_mat), ones(up, up)), colorscale="Viridis", zmin=0, zmax=1,
                             colorbar=attr(title=attr(text="|r|", side="right"), thickness=12, outlinewidth=0)),
                     fig_layout(xaxis=attr(tickvals=centres, ticktext=var_names, tickangle=-45, automargin=true),
                                yaxis=attr(tickvals=centres, ticktext=var_names, autorange="reversed", automargin=true),
                                annotations=values, margin=attr(l=20, r=20, t=20, b=20))), "figS14"; width=900, height=800)
end

# Model: expression, coverage, indicators, same chromosome, distance
fml_terms = ["AvgExpr"; mark_names; "Has" .* mark_names; "SameChrom"; "ParalogDist"]
mlr_model = lm(term(:AgeScaled) ~ foldl(+, term.(Symbol.(fml_terms))), full_df)
null_model = lm(@formula(AgeScaled ~ 1), full_df)
f_test_result = ftest(null_model.model, mlr_model.model)
mlr_table = DataFrame(coeftable(mlr_model))
rename!(mlr_table, [:Predictor, :Coef, :StdErr, :tvalue, :pvalue, :Lower95CI, :Upper95CI])
# BH adjustment over the predictors; the intercept is not one of the hypotheses tested
valid_p_vals = findall(i -> !isnan(mlr_table.pvalue[i]) && mlr_table.Predictor[i] != "(Intercept)", 1:nrow(mlr_table))
mlr_table.pvalue_adj = fill(NaN, nrow(mlr_table))
mlr_table.pvalue_adj[valid_p_vals] = adjust(mlr_table[!, :pvalue][valid_p_vals], BenjaminiHochberg())
sort!(mlr_table, :pvalue_adj)

model_name = "mlr_$STAGE"
write_stats(model_name, mlr_table)
write_stats("$(model_name)_model", DataFrame(
    Statistic = ["N", "R2", "F", "F_p"],
    Value = [nobs(mlr_model), r²(mlr_model), f_test_result.fstat[2], f_test_result.pval[2]]))
write_stats("$(model_name)_vif", DataFrame(Predictor = predictor_names, VIF = vif_values))
