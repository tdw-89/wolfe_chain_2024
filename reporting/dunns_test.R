# Kruskal–Wallis and Dunn's post-hoc tests (Holm-adjusted, two-sided) on the age-decile vectors written by
# enrichment_vs_age.jl, expression_vs_age.jl and enrichment_vs_age_human.jl (Figure 3, Table S1). Groups are
# duplicate-age deciles (src/duplicate_age.jl). Results go to dicty_data/stats.
#
# Run from the repository root (run_analysis.sh does), as paths are relative to it.
library(dunn.test)

ser_dir <- "../../dicty_data/julia_serialized"
stats_dir <- "../../dicty_data/stats"
dir.create(stats_dir, showWarnings = FALSE)

# groups: named list of numeric vectors (names are bin numbers)
run_tests <- function(groups, name) {
  kw <- kruskal.test(groups)
  # altp = TRUE gives two-sided p-values (the default reports one-sided p, to be compared with alpha/2)
  invisible(capture.output(d <- dunn.test(groups, method = "holm", altp = TRUE, kw = FALSE, table = FALSE, list = FALSE)))
  # dunn.test labels groups by position; map them back to the decile names
  labels <- sapply(strsplit(d$comparisons, " - "), function(pair) {
    paste(names(groups)[as.integer(pair)], collapse = " - ")
  })
  write.csv(data.frame(comparison = labels, Z = d$Z, p = d$altP, p_adj = d$altP.adjusted),
            file.path(stats_dir, paste0(name, "_dunn.csv")), row.names = FALSE)
  data.frame(test = name, chi_squared = unname(kw$statistic), df = unname(kw$parameter),
             p = kw$p.value, n = sum(lengths(groups)),
             medians = paste(signif(sapply(groups, median), 3), collapse = ";"))
}

# simplifyMatrix = FALSE keeps equal-length deciles as a list of vectors
read_json <- function(file) jsonlite::fromJSON(file.path(ser_dir, file), simplifyMatrix = FALSE)

deciles <- as.character(1:10)
kw_results <- list()

# H3K4me3 and ATAC coverage by age decile, the marks with a significant Kruskal-Wallis test (Table S1)
age_vecs <- read_json("means_vecs_age_All.json")
for (mark in c("K4me3", "ATAC")) {
  groups <- age_vecs[[mark]]
  names(groups) <- deciles
  name <- paste0(c(K4me3 = "h3k4me3", ATAC = "atac")[[mark]], "_by_age")
  kw_results[[length(kw_results) + 1]] <- run_tests(groups, name)
}

# Pair-average expression by age decile (Figure 3); the file also holds the singletons, which are not part
# of this test
expr <- read_json("expression_age_deciles.json")[deciles]
kw_results[[length(kw_results) + 1]] <- run_tests(expr, "expression_by_age")

# Human H3K9me3 coverage by age decile (Table S1)
k9 <- read_json("means_vecs_age_human.json")$K9me3
names(k9) <- deciles
kw_results[[length(kw_results) + 1]] <- run_tests(k9, "h3k9me3_by_age_human")

write.csv(do.call(rbind, kw_results), file.path(stats_dir, "kruskal_wallis_by_age.csv"), row.names = FALSE)
