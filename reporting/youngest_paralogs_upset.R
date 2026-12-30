# Figure 4: the youngest paralogs (two youngest age deciles, see src/duplicate_age.jl) by overlap with H3K9me3, H3K27ac, H3K4me3 and ATAC peaks,
# with the expression of each intersection. Intersections that include H3K9me3 are highlighted; two dashed
# lines across the expression panel mark the median expression of all genes with (red) and without (blue)
# H3K9me3.
# Reads youngest_paralogs.csv (enrichment/youngest_paralogs.jl); writes dicty_data/figures/fig4.pdf. The
# expression test is in youngest_paralogs.jl (stats/youngest_paralogs.csv).
#
# Run from the repository root (run_analysis.sh does), as paths are relative to it.
suppressPackageStartupMessages({
  library(ComplexUpset)
  library(ggplot2)
})

data_dir <- "../../dicty_data"
fig_dir <- file.path(data_dir, "figures")
dir.create(fig_dir, showWarnings = FALSE)

youngest <- read.csv(file.path(data_dir, "youngest_paralogs.csv"))
set_names <- c("H3K9me3", "H3K27ac", "H3K4me3", "ATAC")
names(youngest) <- c("GeneID", set_names, "Expression")
youngest[set_names] <- lapply(youngest[set_names], function(x) as.logical(x))
k9_color <- "#9F313F"
no_k9_color <- "navyblue"
group_medians <- data.frame(
  Group = c("All genes with H3K9me3", "All genes without H3K9me3"),
  Median = c(median(youngest$Expression[youngest$H3K9me3]), median(youngest$Expression[!youngest$H3K9me3]))
)
plot <- upset(
  youngest, set_names,
  name = "",
  base_annotations = list("Intersection size" = intersection_size(text = list(size = 3.5))),
  annotations = list(
    "Expression" = ggplot(mapping = aes(x = intersection, y = Expression)) +
      geom_hline(data = group_medians, aes(yintercept = Median, color = Group), inherit.aes = FALSE,
                 linetype = "dashed", linewidth = 0.7) +
      geom_boxplot(outlier.size = 0.8) +
      scale_color_manual(values = c(k9_color, no_k9_color), name = "Median expression") +
      ylab(expression(log[2] * "(TPM + 0.5)")) +
      theme(legend.position = "top", legend.justification = "right")
  ),
  queries = list(upset_query(set = "H3K9me3", color = k9_color, fill = k9_color,
                             only_components = c("intersections_matrix", "Intersection size"))),
  themes = upset_modify_themes(list(default = theme(text = element_text(size = 12))))
)
ggsave(file.path(fig_dir, "fig4.pdf"), plot, width = 10, height = 7)
