## 06 — PR2 similarity diagnostics
## Summarizes ASV and read-abundance similarity to the best PR2 reference-database hit.

library(tidyverse)
library(dplyr)

asv_data <- read.csv("ASV_ID.csv")
read_data <- read.csv("ASV_read.csv")


asv_counts <- asv_data %>%
  group_by(mean.similarity) %>%
  summarise(n = n())

ggplot(asv_counts, aes(x = mean.similarity)) +
     geom_density(alpha = 1) +
  labs(x = "Similarity with best hit in PR2", y = "Number of ASVs")

asv_counts <- asv_data %>%
  group_by(mean.similarity) %>%
  summarise(n_asv = n()) %>%
  mutate(cumulative_asv = cumsum(n_asv),
         prop_asv = cumulative_asv / sum(n_asv))

read_counts <- read_data %>%
  group_by(mean.similarity) %>%
  summarise(n_reads = sum(read_count)) %>%
  mutate(cumulative_reads = cumsum(n_reads),
         prop_reads = cumulative_reads / sum(n_reads))

asv_counts <- asv_data %>%
  arrange(desc(mean.similarity)) %>%
  group_by(mean.similarity) %>%
  summarise(n_asv = n()) %>%
  mutate(cumulative_asv = cumsum(n_asv),
         prop_asv = cumulative_asv / sum(n_asv), 
         reprop_asv = 1 - prop_asv )

read_counts <- read_data %>%
  arrange(desc(mean.similarity)) %>%
  group_by(mean.similarity) %>%
  summarise(n_reads = sum(read_count)) %>%
  mutate(cumulative_reads = cumsum(n_reads),
         prop_reads = cumulative_reads / sum(n_reads),
         reprop_reads = 1 -  prop_reads )

merged_data <- merge(asv_counts, read_counts, by = "mean.similarity")


ggplot(merged_data, aes(x = mean.similarity)) +
  geom_line(aes(y = reprop_asv, color = "ASV"), size = 1) +
  geom_line(aes(y = reprop_reads, color = "Read Abundance"), size = 1) +
  labs(x = "Similarity with best hit in PR2", y = "Cumulative Proportion") +
  scale_color_manual(values = c("ASV" = "blue", "Read Abundance" = "red")) +
  guides(color = guide_legend(title = NULL)) +
  scale_x_reverse() + # reverse the x-axis + 
  geom_vline(xintercept = 0.85, color = "orange", linetype = "dashed", size = 1)

ggplot(asv_counts, aes(x = mean.similarity)) +
  labs(x = "Similarity with best hit in PR2", y = "Cumulative Proportion") +
  scale_color_manual(values = c("ASV" = "blue", "Read Abundance" = "red")) +
  guides(color = guide_legend(title = NULL)) +
  geom_density() +
  scale_x_reverse()  # reverse the x-axis




ggplot(merged_data, aes(x = mean.similarity)) +
  geom_density() +
  geom_line(aes(y = prop_asv, color = "ASV"), size = 1) +
  geom_line(aes(y = prop_reads, color = "Read Abundance"), size = 1) +
  labs(x = "Similarity with best hit in PR2", y = "Density") +
  scale_fill_manual(values = c("blue", "red"), labels = c("ASV", "Read Abundance")) +
  theme_classic()
