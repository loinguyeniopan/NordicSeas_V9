source("analysis-plotting/00_functions.R")
load_packages("ggplot2"); make_dirs()
counts <- read_counts("data/processed/asv_counts_validated.csv")
metadata <- read_metadata("data/processed/sample_metadata_validated.csv", rownames(counts))

presence <- sapply(sample_types, function(type) colSums(counts[metadata$sample_type == type, , drop = FALSE]) > 0)
rownames(presence) <- colnames(counts)
membership <- apply(presence, 1, function(x) paste(sample_types[x], collapse = ";"))
overlap <- as.data.frame(table(membership), stringsAsFactors = FALSE); names(overlap) <- c("membership", "n_asvs")
write.csv(overlap, "results/tables/asv_overlap_by_sample_type.csv", row.names = FALSE)
p <- ggplot(overlap, aes(reorder(membership, n_asvs), n_asvs)) + geom_col(fill = "#0072B2") +
  coord_flip() + theme_classic() + labs(x = "ASV occurrence", y = "Number of ASVs")
save_plot(p, "asv_overlap_by_sample_type.png", width = 9, height = 6)
