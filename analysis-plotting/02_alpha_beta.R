source("analysis-plotting/00_functions.R")
load_packages(c("vegan", "ggplot2", "ggrepel"))
make_dirs()

counts <- read_counts("data/processed/asv_counts_validated.csv")
metadata <- read_metadata("data/processed/sample_metadata_validated.csv", rownames(counts))
metadata$sample_type <- factor(metadata$sample_type, levels = sample_types)

alpha <- cbind(data.frame(
  sample_id = rownames(counts),
  observed_asvs = vegan::specnumber(counts),
  shannon = vegan::diversity(counts, "shannon"),
  row.names = rownames(counts)
), metadata)
write.csv(alpha, "results/tables/alpha_diversity.csv", row.names = FALSE)

p_alpha <- ggplot(alpha, aes(sample_type, shannon, fill = sample_type)) +
  geom_boxplot() + theme_classic() + guides(fill = "none") +
  labs(x = NULL, y = "Shannon diversity")
save_plot(p_alpha, "alpha_diversity_by_sample_type.png")

set.seed(123)
nmds <- vegan::metaMDS(vegan::vegdist(counts, "bray"), k = 2, trymax = 100,
                        autotransform = FALSE, trace = 0)
scores <- cbind(as.data.frame(vegan::scores(nmds, "sites")), metadata)
scores$sample_id <- rownames(scores)
write.csv(scores, "results/tables/nmds_scores.csv", row.names = FALSE)

p_nmds <- ggplot(scores, aes(NMDS1, NMDS2, colour = sample_type, label = sample_id)) +
  geom_point(size = 2.5) + ggrepel::geom_text_repel(show.legend = FALSE) + theme_classic()
save_plot(p_nmds, "nmds_by_sample_type.png")
