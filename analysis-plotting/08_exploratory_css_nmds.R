## 08 — Exploratory CSS normalization and NMDS
## Contains exploratory normalization, ordination, and ASV read-abundance plots.

library(vegan)
library(metagenomeSeq)
library(devtools)


pc <- read.csv("ASV_table2.csv", row.names = 1, header = TRUE)
OTU_read_count = as.data.frame(pc)
dim(OTU_read_count)

# convert OTU table into package format

metaSeqObject      = newMRexperiment(OTU_read_count) 

# CSS normalization

metaSeqObject_CSS  = cumNorm( metaSeqObject , p=cumNormStatFast(metaSeqObject) )

# convert CSS normalized data into data.frame-formatted OTU table (log transformed data)

ASV_table_CSS = data.frame(MRcounts(metaSeqObject_CSS, norm=TRUE, log=TRUE))

#nmds
set.seed(123)
nmds = metaMDS(t(ASV_table_CSS), distance = "bray")

nmds = metaMDS(t(ASV_table_CSS), autotransform = F, distance = "bray")
nmds

plot(nmds)

plot(nmds, type = "t", display= c("sites"))


pc <- read.csv("ASV_table2.csv", row.names = 1, header = TRUE)

library(tidyverse)

# Read in the data
data <- read.csv("ASV_table2.csv", header = TRUE)

# Convert the data to long format
data_long <- data %>% 
  pivot_longer(cols = starts_with("ASV"), names_to = "ASV", values_to = "count") %>%
  select(-ID)

# Group by sample type and ASV, and summarize the count
data_summary <- data_long %>% 
  group_by(sample_type, ASV) %>% 
  summarize(total_count = sum(count))

# Create the bar chart
ggplot(data_summary, aes(x = sample_type, y = total_count, fill = ASV)) +
  geom_bar(stat = "identity", position = "dodge") +
  labs(title = "Number of Reads by Sample Type and ASV",
       x = "Sample Type",
       y = "Number of Reads",
       fill = "ASV") +
  theme_bw()

library(tidyverse)

# Reshape the data into a tidy format
tidy_data <- data %>% 
  pivot_longer(cols = starts_with("ASV"), names_to = "ASV", values_to = "reads")

# Plot the bar chart
ggplot(tidy_data, aes(x = sample_type, y = reads, fill = ASV)) +
  geom_col(position = "dodge") +
  labs(x = "Sample Type", y = "Number of Reads", fill = "ASV")









