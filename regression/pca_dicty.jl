# Principal component regression of duplicate age on the chromatin features of D. discoideum paralog pairs
# (PC regression table, Figures S15–S17): the predictors of mlr_dicty.jl, all z-scored, are replaced by their
# principal components.
#
# Usage: julia --project=. regression/pca_dicty.jl [stage]   (stage: All, M or F; no vegetative ATAC sample)
include("../prelude.jl")

using GLM
using LinearAlgebra
using MultivariateStats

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

# The predictors of mlr_dicty.jl, then every column z-scored
prepare_predictors!(full_df, MARKS; standardize_all=true)

#--------------- PCA ---------------#
input_data = Matrix(full_df[:,4:end])'
pca_model = fit(PCA, input_data, maxoutdim=size(input_data, 1))
pca_data = MultivariateStats.predict(pca_model, input_data)

# Use the loadings from the PCA to draw a biplot
loadings_matrix = MultivariateStats.loadings(pca_model) # Variables x PCs
variable_names = names(full_df)[4:end]

# Scale factor to make loadings visible relative to data spread
scale_factor = 3.0

# Create biplot traces
biplot_traces = GenericTrace[]

# Scatter plot of PCA scores
push!(biplot_traces, scatter(
    x=pca_data[1, :], y=pca_data[2, :],
    mode="markers",
    marker=attr(size=6, color="rgba(0,0,0,0.5)"),
    name="Data points",
    showlegend=false
))

# Add loading vectors as lines with arrowhead markers
for (i, var_name) in enumerate(variable_names)
    pc1_loading = loadings_matrix[i, 1] * scale_factor
    pc2_loading = loadings_matrix[i, 2] * scale_factor
    
    # Add the vector line (from origin to loading)
    push!(biplot_traces, scatter(
        x=[0, pc1_loading],
        y=[0, pc2_loading],
        mode="lines+markers",
        line=attr(width=2),
        marker=attr(symbol="arrow", size=12, angleref="previous"),
        name=var_name
    ))
end

# Create biplot layout
biplot_layout = Layout(
    title="PCA Biplot $STAGE",
    xaxis_title="PC1",
    yaxis_title="PC2",
    showlegend=true,
    legend=attr(x=0, y=-0.15, xanchor="left", orientation="h"),
    xaxis=attr(zeroline=true, zerolinecolor="black", zerolinewidth=1),
    yaxis=attr(zeroline=true, zerolinecolor="black", zerolinewidth=1, scaleanchor="x", scaleratio=1),
    margin=attr(b=100)
)

biplot_fig = plot(biplot_traces, biplot_layout)
isinteractive() && display(biplot_fig)
savefig(biplot_fig, joinpath(HTML_DIR, "pca_biplot_$STAGE.html"))

#--------------- MLR on PCA components ---------------#
# Every PC the PCA kept (those explaining 99% of the variance, MultivariateStats' default)
pc_names = ["PC$i" for i in 1:size(pca_data, 1)]
pca_df = DataFrame(Matrix(pca_data'), pc_names)
pca_df.AgeScaled = full_df.AgeScaled

mlr_pca_model = lm(term(:AgeScaled) ~ foldl(+, term.(Symbol.(pc_names))), pca_df)
mlr_pca_table = DataFrame(coeftable(mlr_pca_model))
r2_squared_pca = r²(mlr_pca_model)
rename!(mlr_pca_table, [:Predictor, :Coef, :StdErr, :tvalue, :pvalue, :Lower95CI, :Upper95CI])
mlr_pca_table = mlr_pca_table[2:end, :]  # Remove the intercept, which is not one of the hypotheses tested
mlr_pca_table.pvalue_adj = adjust(mlr_pca_table[!, :pvalue], BenjaminiHochberg())
mlr_pca_table.prop_var_explained = pca_model.prinvars ./ pca_model.tprinvar

# For each of the original input variables, add a column with the loading on each PC
for (i, var_name) in enumerate(variable_names)
    mlr_pca_table[!, Symbol(var_name * "_loading")] = loadings_matrix[i, :]
end

write_stats("pca_regression_$STAGE", mlr_pca_table)
null_pca_model = lm(@formula(AgeScaled ~ 1), pca_df)
f_test_pca = ftest(null_pca_model.model, mlr_pca_model.model)
write_stats("pca_regression_$(STAGE)_model", DataFrame(
    Statistic = ["N", "R2", "F", "F_p"],
    Value = [nobs(mlr_pca_model), r2_squared_pca, f_test_pca.fstat[2], f_test_pca.pval[2]]))

# Plot results:
plot_table = select(mlr_pca_table, [1, 2, 8:ncol(mlr_pca_table)...])
DataFrames.transform!(plot_table, names(plot_table)[5:end] .=> (col -> col .* sign.(plot_table.Coef)) .=> names(plot_table)[5:end])
for i in 1:nrow(plot_table)
    loadings = Vector(plot_table[i,5:end])
    loadings_total = abs.(loadings) |> sum
    plot_table[i,5:end] .= abs.(loadings) ./ loadings_total .* plot_table.prop_var_explained[i] .* 100
end

#--------------- Stacked Bar Chart ---------------#
# Get loading column names (columns 5 to end)
loading_col_names = names(plot_table)[5:end]

# Color mapping: related variables (coverage + indicator) share the same color
color_map = Dict(
    "AvgExpr"      => "#1f77b4",  # blue
    "H3K27ac"      => "#ff7f0e",  # orange
    "HasH3K27ac"   => "#ff7f0e",  # orange
    "H3K4me3"      => "#2ca02c",  # green
    "HasH3K4me3"   => "#2ca02c",  # green
    "H3K9me3"      => "#d62728",  # red
    "HasH3K9me3"   => "#d62728",  # red
    "ATAC"         => "#9467bd",  # purple
    "HasATAC"      => "#9467bd",  # purple
    "ParalogDist"  => "#8c564b",  # brown
    "SameChrom"    => "#8c564b",  # brown
)

# Create bar traces for each loading variable
bar_traces = GenericTrace[]
for (j, col_name) in enumerate(loading_col_names)
    # Clean up the display name by removing "_loading" suffix
    display_name = replace(col_name, "_loading" => "")
    
    # Get color from map, fallback to gray if not found
    marker_color = get(color_map, display_name, "#7f7f7f")
    
    push!(bar_traces, bar(
        x = plot_table.Predictor,
        y = plot_table[!, col_name],
        name = get(PREDICTOR_LABELS, display_name, display_name),
        marker = attr(color = marker_color),
        hovertemplate = "%{x}<br>$display_name: %{y:.2f}%<extra></extra>"
    ))
end

# Create layout with barmode="stack" for stacked bars
bar_layout = Layout(
    title = attr(
        text = "PCA Component Loading Contributions - $STAGE<br><sub>R<sup>2</sup> = $(round(r2_squared_pca, digits=3))</sub>",
        x = 0.5,
        xanchor = "center"
    ),
    xaxis = attr(
        title = "Principal Component",
        tickmode = "array",
        tickvals = plot_table.Predictor,
        categoryorder = "array",
        categoryarray = plot_table.Predictor
    ),
    yaxis = attr(
        title = "Loading Proportion",
        gridcolor = "lightgray"
    ),
    barmode = "stack",  # Stacks all bars upward from zero
    legend = attr(
        x = 1.02,
        y = 1,
        xanchor = "left",
        yanchor = "top",
        title = attr(text = "Variables")
    ),
    margin = attr(r = 180, b = 80),
    plot_bgcolor = "white",
    paper_bgcolor = "white",
    hovermode = "closest"
)

bar_fig = plot(bar_traces, bar_layout)
isinteractive() && display(bar_fig)
savefig(bar_fig, joinpath(HTML_DIR, "pca_contributions_stacked_$STAGE.html"))

# Figures S15-S17
stage_title = Dict("All" => "All stages", "F" => "Fruiting body", "M" => "Mound")[STAGE]
fig_name = Dict("All" => "figS15", "F" => "figS16", "M" => "figS17")[STAGE]
pc_numbers = replace.(plot_table.Predictor, "PC" => "")
for t in bar_traces
    t[:x] = pc_numbers
    delete!(t.fields, :hovertemplate)
end
save_figure(plot(bar_traces, fig_layout(barmode="stack", showlegend=true, legend=attr(x=1.02, y=1, xanchor="left"),
        title=attr(text="$stage_title, R<sup>2</sup> = $(round(r2_squared_pca, digits=3))", x=0.4, xanchor="center"),
        xaxis=fig_axis(title="Principal component", showgrid=false), yaxis=fig_axis(title="Proportion of variance (%)"),
        margin=attr(l=70, r=20, t=60, b=60))), fig_name; width=1100, height=550)
