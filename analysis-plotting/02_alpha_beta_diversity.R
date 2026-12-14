## 02 — Alpha and beta diversity
## Calculates diversity indices, CSS normalization, and Bray–Curtis NMDS across sample types.

library (vegan)
library(tidyverse)
library(ggplot2)
library(ggpubr)
library(Hmisc)


pc = read.csv("ASV_read_CSS.csv",row.names = 1, header= TRUE)
#make community matrix - extract columns with abundance information
com = pc[,7:ncol(pc)]
com <- as.matrix(com)

all <- specaccum(com, method = "random", permutations = 100)
plot(all)

# Calculate the Shannon diversity index for each sample
shannon <- diversity(com, index = "shannon")

# Add the Shannon diversity index to the metadata table (assuming it is in a CSV file)
metadata <- pc[, 1:6]
# Print the metadata
print(metadata)
metadata$shannon <- shannon
metadata$type <- factor(metadata$type, levels=c("surface_water", "100m_water", "bottom_water", "sediment"))

# Create a violin plot of the Shannon diversity index by sample type
ggplot(metadata, aes(x = type, y = shannon, fill = type)) +
  geom_violin(trim = FALSE, color = "black", alpha = 0.5) +
  stat_summary(fun.data = "mean_sd", geom = "errorbar", width = 0 , size = 1, color="black") +
  stat_summary(fun.data = "mean_sd", geom = "point", shape = 21, size = 3, fill = "black") +
  labs(x = "Sample type", y = "Shannon diversity index") +
  scale_fill_discrete(name = "Sample type", guide = "none") +
  theme_classic() +
  stat_compare_means(comparisons = list(c("surface_water", "100m_water"), 
                                        c("surface_water", "bottom_water"), 
                                        c("surface_water", "sediment"), 
                                        c("100m_water", "bottom_water"), 
                                        c("100m_water", "sediment"), 
                                        c("bottom_water", "sediment")),
                     method = "wilcox.test",
                     label = "p.signif",
                     hide.ns = TRUE)

ggplot(metadata, aes(x = type, y = shannon, fill = type)) +
  geom_boxplot(alpha = 0.5) +
  stat_summary(fun.data = "mean_sd", geom = "point", shape = 21, size = 3, fill = "black") +
  labs(x = "Sample type", y = "Shannon diversity index") +
  scale_color_discrete(name = "Sample type", guide = "none") +
  scale_fill_discrete(name = "Sample type", guide = "none") +
  theme_classic() +
  labs(x = "Sample type", y = "Shannon diversity index") +
  stat_compare_means(comparisons = list(c("surface_water", "100m_water"), 
                                        c("surface_water", "bottom_water"), 
                                        c("surface_water", "sediment"), 
                                        c("100m_water", "bottom_water"), 
                                        c("100m_water", "sediment"), 
                                        c("bottom_water", "sediment")),
                     method = "wilcox.test",
                     label = "p.signif",
                     hide.ns = TRUE)
  
test <- compare_means(shannon ~ type,  method = "wilcox.test", paired = FALSE, data = metadata)
test

library(vegan)
library(metagenomeSeq)
library(devtools)


OTU_read_count = as.data.frame(t(com))

# convert OTU table into package format

metaSeqObject      = newMRexperiment(OTU_read_count) 

# CSS normalization

metaSeqObject_CSS  = cumNorm( metaSeqObject , p=cumNormStatFast(metaSeqObject) )

# convert CSS normalized data into data.frame-formatted OTU table (log transformed data)

OTU_read_count_CSS = data.frame(MRcounts(metaSeqObject_CSS, norm=TRUE, log=TRUE))

write.csv(OTU_read_count_CSS,"ASV_CSS.csv")


com  = read.csv("ASV_CSS.csv",row.names = 1, header= TRUE)

#turn abundance data frame into a matrix
m_com = as.matrix(t(com))

set.seed(123)

ano = anosim(m_com, pc$method, distance = "bray", permutations = 999)
ano

summary(ano)

#nmds
set.seed(123)
nmds = metaMDS(m_com, autotransform = F, distance = "bray")
nmds

plot(nmds)

plot(nmds, type = "t", display= c("sites"))
ordisurf(nmds, metadata$water_depth, add = TRUE)

ord <- ordisurf(nmds ~ metadata$water_depth, plot = FALSE)

head(ord)

extract.xyz <- function(obj) {
  xy <- expand.grid(x = obj$grid$x, y = obj$grid$y)
  xyz <- cbind(xy, c(obj$grid$z))
  names(xyz) <- c("x", "y", "z")
  return(xyz)
}

contour.vals <- extract.xyz(obj = ord)
head(contour.vals)

p <- ggplot(data = contour.vals, aes(x, y, z = z)) + stat_contour(aes(colour = ..level..)) 

print(p)


#extract NMDS scores (x and y coordinates)
data.scores = as.data.frame(scores(nmds)$sites)


#add columns to data frame 
data.scores$cruise = metadata$cruise
data.scores$name = metadata$name
data.scores$type = metadata$type
data.scores$water_depth = metadata$water_depth


head(data.scores)

library(ggplot2)
library(ggrepel)
library(dplyr)


xx1 = ggplot(data.scores, aes(x = NMDS1, y = NMDS2)) + 
  geom_point(size = 3, aes(shape = cruise, colour = type))+
  geom_text_repel(aes(x = NMDS1, y = NMDS2, label = name), size = 4) +
  theme(axis.text.y = element_text(colour = "black", size = 12, face = "bold"), 
        axis.text.x = element_text(colour = "black", face = "bold", size = 12), 
        legend.text = element_text(size = 12, face ="bold", colour ="black"), 
        legend.position = "right", axis.title.y = element_text(face = "bold", size = 14), 
        axis.title.x = element_text(face = "bold", size = 14, colour = "black"), 
        legend.title = element_text(size = 14, colour = "black", face = "bold"), 
        panel.background = element_blank(), panel.border = element_rect(colour = "black", fill = NA, size = 1.2),
        legend.key=element_blank()) + 
  labs(x = "NMDS1", colour = "type", y = "NMDS2", shape = "cruise")  

xx1 <- xx1 + geom_contour(data = contour.vals,   
                          aes(x = x, y = y, z = z), 
                          linewidth = 1)

p <- ggplot() + 
  geom_contour(data= contour.vals, 
               aes(x=x, y=y, z=z, colour=factor(after_stat(level))), 
               size=2) +
  geom_point(data=data.scores, aes(x = NMDS1, y = NMDS2, shape = cruise), size = 3) +

  scale_x_continuous(sec.axis = dup_axis(labels=NULL, name=NULL)) +
  scale_y_continuous(sec.axis = dup_axis(labels=NULL, name=NULL)) + 
  scale_colour_viridis_d() +
  labs(colour="A1") +
  coord_fixed(ratio=1)






