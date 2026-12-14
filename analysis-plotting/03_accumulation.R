source("analysis-plotting/00_functions.R")
load_packages("vegan"); make_dirs()
counts <- read_counts("data/processed/asv_counts_validated.csv")
metadata <- read_metadata("data/processed/sample_metadata_validated.csv", rownames(counts))

pdf("results/figures/species_accumulation_by_sample_type.pdf", width = 8, height = 6)
cols <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7")
for (i in seq_along(sample_types)) {
  ids <- rownames(metadata)[metadata$sample_type == sample_types[i]]
  if (length(ids) < 2) next
  set.seed(123); curve <- vegan::specaccum(counts[ids, , drop = FALSE], method = "random", permutations = 1000)
  saveRDS(curve, file.path("results/tables", paste0("accumulation_", sample_types[i], ".rds")))
  plot(curve, add = i > 1, ci.type = "polygon", col = cols[i], ci.col = grDevices::adjustcolor(cols[i], .2),
       xlab = "Number of samples", ylab = "Observed ASVs")
}
legend("bottomright", sample_types, col = cols, lty = 1, bty = "n"); dev.off()
