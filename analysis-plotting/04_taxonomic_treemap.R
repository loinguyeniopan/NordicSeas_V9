## 04 — Taxonomic composition treemaps
## Visualizes taxonomic composition in surface, 100 m, bottom-water, and sediment samples.

# Load the treemap package

library(treemap)
library(dplyr)
library(gridExtra)
library(RColorBrewer)

asv_data <- read.csv("taxon.csv")
# Create a sample data frame with three levels of taxon group
df <- data.frame(asv_data)

# Define the number of colors needed
num_colors <- 14

# Choose two color palettes from RColorBrewer
palette_name1 <- "Paired"
palette_name2 <- "Dark2"

# Generate the palettes with n colors
palette_colors1 <- brewer.pal(min(num_colors - 1, 12), palette_name1)
palette_colors2 <- brewer.pal(min(num_colors - 1 - length(palette_colors1), 8), palette_name2)

# Combine the palettes and add "gray" as the last color
combined_palette <- c(palette_colors1, "#1B9E77", "gray")

# Create a label order
taxon1_labels <- c("Alveolata", 
                   "Amoebozoa",
                   "Apusozoa",
                   "Archaeplastida",
                   "Choanoflagellida",
                   "Excavata",
                   "Fungi",
                   "Hacrobia",
                   "Mesomycetozoa",
                   "Metazoa",
                   "Rhizaria",
                   "Stramenopiles",
                   "Others",
                   "unassign")

df$taxon1 <- factor(df$taxon1, levels = c("Alveolata", 
                                          "Amoebozoa",
                                          "Apusozoa",
                                          "Archaeplastida",
                                          "Choanoflagellida",
                                          "Excavata",
                                          "Fungi",
                                          "Hacrobia",
                                          "Mesomycetozoa",
                                          "Metazoa",
                                          "Rhizaria",
                                          "Stramenopiles",
                                          "Others",
                                          "unassign"), labels = taxon1_labels)

# Creart the tree map

p1 <- ggplot2::ggplot(df, aes(area = surface_water,
                              fill = taxon1, label = taxon3,
                              subgroup = taxon1, subgroup2 = taxon2)) +
  treemapify::geom_treemap(layout = "squarified") +
  scale_fill_manual(values = combined_palette ) +
  geom_treemap_subgroup2_border(colour = "black", size = 2) +
  geom_treemap_subgroup2_text(place = "topleft", grow = F,reflow = T, colour = "gold",
                              fontface = "bold", size = 12) +
  geom_treemap_text(colour = "black", place = "centre", fontface = "bold", reflow = T,  size = 12) +
  theme(legend.position = "none")

p2 <- ggplot2::ggplot(df, aes(area = X100m_water,
                              fill = taxon1, label = taxon3,
                              subgroup = taxon1, subgroup2 = taxon2)) +
  treemapify::geom_treemap(layout = "squarified") +
  scale_fill_manual(values = combined_palette ) +
  geom_treemap_subgroup2_border(colour = "black", size = 2) +
  geom_treemap_subgroup2_text(place = "topleft", grow = F,reflow = T, colour = "gold",
                              fontface = "bold", size = 12) +
  geom_treemap_text(colour = "black", place = "centre", fontface = "bold", reflow = T,  size = 12) +
    theme(legend.position = "none")
p3 <- ggplot2::ggplot(df, aes(area = bottom_water,
                              fill = taxon1, label = taxon3,
                              subgroup = taxon1, subgroup2 = taxon2)) +
  treemapify::geom_treemap(layout = "squarified") +
  scale_fill_manual(values = combined_palette ) +
  geom_treemap_subgroup2_border(colour = "black", size = 2) +
  geom_treemap_subgroup2_text(place = "topleft", grow = F,reflow = T, colour = "gold",
                              fontface = "bold", size = 12) +
  geom_treemap_text(colour = "black", place = "centre", fontface = "bold", reflow = T,  size = 12) +
  theme(legend.position = "none")
p4 <- ggplot2::ggplot(df, aes(area = sediment,
                              fill = taxon1, label = taxon3,
                              subgroup = taxon1, subgroup2 = taxon2)) +
  treemapify::geom_treemap(layout = "squarified") +
  scale_fill_manual(values = combined_palette ) +
  geom_treemap_subgroup2_border(colour = "black", size = 2) +
  geom_treemap_subgroup2_text(place = "topleft", grow = F,reflow = T, colour = "gold",
                              fontface = "bold", size = 12) +
  geom_treemap_text(colour = "black", place = "centre", fontface = "bold", reflow = T,  size = 12) +
  theme(legend.position = "none")

# Merge the treemaps and add labels
grid.arrange(p1 + ggtitle("Surface water"),
             p2 + ggtitle("100 m water"),
             p3 + ggtitle("Bottom water"),
             p4 + ggtitle("Sediment"),
             ncol = 1)

ggplot2::ggplot(df, aes(area = X100m_water,
                        fill = taxon1, label = taxon3,
                        subgroup = taxon1, subgroup2 = taxon2)) +
  treemapify::geom_treemap(layout = "squarified") +
  scale_fill_manual(values = combined_palette ) +
  geom_treemap_subgroup2_border(colour = "black", size = 2) +
    geom_treemap_subgroup2_text(place = "topleft", grow = F,reflow = T, colour = "gold",
                             fontface = "bold", size = 12) +
  geom_treemap_text(colour = "black", place = "centre", fontface = "bold", reflow = T,  size = 12) +
  labs(fill = "Taxa Group") +
  theme(legend.position = "top",
        legend.box = "horizontal")



p1 <- ggplot2::ggplot(df, aes(area = surface_water,
                              fill = taxon1, label = taxon3,
                              subgroup = taxon1, subgroup2 = taxon2)) +
  treemapify::geom_treemap(layout = "squarified") +
  scale_fill_manual(values = combined_palette ) +
  geom_treemap_subgroup2_border(colour = "black", size = 2) +
  geom_treemap_subgroup2_text(place = "topleft", grow = F,reflow = T, colour = "gold",
                              fontface = "bold", size = 12) +
  geom_treemap_text(colour = "black", place = "centre", fontface = "bold", reflow = T,  size = 12) +
  labs(fill = "Taxa Group") +
  theme(legend.position = "right",
        legend.box = "horizontal")










