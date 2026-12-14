## 05 — ASV overlap among sample types
## Draws a four-group Venn diagram and calculates shared and unique ASV read abundances.

# Load required packages
library(vegan)
library(VennDiagram)
library(venn)
library(grid)
library(dplyr)
library(ggplot2)

# Load ASV table into R
ASV_table = read.csv("venn.csv", header = TRUE, row.names = 1)

# Subset the data to keep only the ASVs with total greater than 0 in all samples
subset_data <- ASV_table[rowSums(ASV_table) > 0, ]
ASV_table = subset_data 

# Create a vector of the number of reads for each ASV
read_counts <- rowSums(ASV_table)

# Create a list of the ASV names in each circle
asv_lists <- list(
  A = rownames(ASV_table)[ASV_table[,1] > 0], 
  B = rownames(ASV_table)[ASV_table[,4] > 0], 
  C = rownames(ASV_table)[ASV_table[,2] > 0], 
  D = rownames(ASV_table)[ASV_table[,3] > 0] 
)


# Create the Venn diagram
venn.plot <- draw.quad.venn(
  area1 = length(asv_lists$A),
  area2 = length(asv_lists$B),
  area3 = length(asv_lists$C),
  area4 = length(asv_lists$D),
  n12 = length(intersect(asv_lists$A, asv_lists$B)),
  n13 = length(intersect(asv_lists$A, asv_lists$C)),
  n14 = length(intersect(asv_lists$A, asv_lists$D)),
  n23 = length(intersect(asv_lists$B, asv_lists$C)),
  n24 = length(intersect(asv_lists$B, asv_lists$D)),
  n34 = length(intersect(asv_lists$C, asv_lists$D)),
  n123 = length(intersect(asv_lists$A, intersect(asv_lists$B, asv_lists$C))),
  n124 = length(intersect(asv_lists$A, intersect(asv_lists$B, asv_lists$D))),
  n134 = length(intersect(asv_lists$A, intersect(asv_lists$C, asv_lists$D))),
  n234 = length(intersect(asv_lists$B, intersect(asv_lists$C, asv_lists$D))),
  n1234 = length(intersect(asv_lists$A, intersect(asv_lists$B, intersect(asv_lists$C, asv_lists$D)))),
  category = c("Surface water A", "Sediment B", "100m water C", "Bottom water D"),
  labels = c("Depth surface", "Sediment", "Depth 100m", "Depth Bottom"),
  fill = c("dodgerblue", "goldenrod1", "darkorchid1", "green"),
  alpha = rep(0.5, 4),
  lty = "blank",
  cex = 2,
  fontface = "bold",
  cat.cex = 1.5)

# Calculate read percentages for each area
read_perc <- round(100 * colSums(ASV_table) / sum(ASV_table), 1)

# Draw pie chart of read percentages
png("pie_chart.png", width=600, height=600)
par(mar=c(5,5,5,5))
pie(read_perc, labels=paste0(names(read_perc), " (", read_perc, "%)"), col=c("dodgerblue", "goldenrod1", "darkorchid1", "green"))
dev.off()



A = rownames(ASV_table)[ASV_table[,1] > 0]
B = rownames(ASV_table)[ASV_table[,4] > 0]
C = rownames(ASV_table)[ASV_table[,2] > 0]
D = rownames(ASV_table)[ASV_table[,3] > 0] 

# Get the ASV lists for each overlap area
AB <- intersect(asv_lists$A, asv_lists$B)
AC <- intersect(asv_lists$A, asv_lists$C)
AD <- intersect(asv_lists$A, asv_lists$D)
BC <- intersect(asv_lists$B, asv_lists$C)
BD <- intersect(asv_lists$B, asv_lists$D)
CD <- intersect(asv_lists$C, asv_lists$D)
ABC <- intersect(AB, asv_lists$C)
ABD <- intersect(AB, asv_lists$D)
ACD <- intersect(AC, asv_lists$D)
BCD <- intersect(BC, asv_lists$D)
ABCD <- intersect(ABC, asv_lists$D)

# Get the unique ASVs for each area
A_u <- setdiff(asv_lists$A, union(B, union(C, D)))
B_u <- setdiff(asv_lists$B, union(A, union(C, D)))
C_u <- setdiff(asv_lists$C, union(A, union(B, D)))
D_u <- setdiff(asv_lists$D, union(A, union(B, C)))


AB_u <- setdiff(setdiff(union(A, B), union(C, D)), union(A_u,B_u))
AC_u <- setdiff(setdiff(union(A, C), union(B, D)), union(A_u,C_u))
AD_u <- setdiff(setdiff(union(A, D), union(C, B)), union(A_u,D_u))
BC_u <- setdiff(setdiff(union(B, C), union(A, D)), union(B_u,C_u))
BD_u <- setdiff(setdiff(union(B, D), union(A, C)), union(B_u,D_u))
CD_u <- setdiff(setdiff(union(C, D), union(A, B)), union(C_u,D_u))

ABC_u <- setdiff(ABC, ABCD)
ABD_u <- setdiff(ABD, ABCD)
ACD_u <- setdiff(ACD, ABCD)
BCD_u <- setdiff(BCD, ABCD)
ABCD



# Get the read counts for the unique ASVs in each area
# Load ASV table into R
asv_table = read.csv("venn.csv", header = TRUE)



asv_list_table_A_u <- asv_table[asv_table$ASV %in% A_u,]
asv_list_reads_A_u <- sum(asv_list_table_A_u[,2:ncol(asv_list_table_A_u)])

asv_list_table_B_u <- asv_table[asv_table$ASV %in% B_u,]
asv_list_reads_B_u <- sum(asv_list_table_B_u[,2:ncol(asv_list_table_B_u)])

asv_list_table_C_u <- asv_table[asv_table$ASV %in% C_u,]
asv_list_reads_C_u <- sum(asv_list_table_C_u[,2:ncol(asv_list_table_C_u)])

asv_list_table_D_u <- asv_table[asv_table$ASV %in% D_u,]
asv_list_reads_D_u <- sum(asv_list_table_D_u[,2:ncol(asv_list_table_D_u)])

asv_list_table_AB_u <- asv_table[asv_table$ASV %in% AB_u,]
asv_list_reads_AB_u <- sum(asv_list_table_AB_u[,2:ncol(asv_list_table_AB_u)])

asv_list_table_AC_u <- asv_table[asv_table$ASV %in% AC_u,]
asv_list_reads_AC_u <- sum(asv_list_table_AC_u[,2:ncol(asv_list_table_AC_u)])

asv_list_table_AD_u <- asv_table[asv_table$ASV %in% AD_u,]
asv_list_reads_AD_u <- sum(asv_list_table_AD_u[,2:ncol(asv_list_table_AD_u)])

asv_list_table_BC_u <- asv_table[asv_table$ASV %in% BC_u,]
asv_list_reads_BC_u <- sum(asv_list_table_BC_u[,2:ncol(asv_list_table_BC_u)])

asv_list_table_BD_u <- asv_table[asv_table$ASV %in% BD_u,]
asv_list_reads_BD_u <- sum(asv_list_table_BD_u[,2:ncol(asv_list_table_BD_u)])

asv_list_table_CD_u <- asv_table[asv_table$ASV %in% CD_u,]
asv_list_reads_CD_u <- sum(asv_list_table_CD_u[,2:ncol(asv_list_table_CD_u)])

asv_list_table_ABC_u <- asv_table[asv_table$ASV %in% ABC_u,]
asv_list_reads_ABC_u <- sum(asv_list_table_ABC_u[,2:ncol(asv_list_table_ABC_u)])

asv_list_table_ABD_u <- asv_table[asv_table$ASV %in% ABD_u,]
asv_list_reads_ABD_u <- sum(asv_list_table_ABD_u[,2:ncol(asv_list_table_ABD_u)])

asv_list_table_ACD_u <- asv_table[asv_table$ASV %in% ACD_u,]
asv_list_reads_ACD_u <- sum(asv_list_table_ACD_u[,2:ncol(asv_list_table_ACD_u)])

asv_list_table_BCD_u <- asv_table[asv_table$ASV %in% BCD_u,]
asv_list_reads_BCD_u <- sum(asv_list_table_BCD_u[,2:ncol(asv_list_table_BCD_u)])

asv_list_table_ABCD <- asv_table[asv_table$ASV %in% ABCD,]
asv_list_reads_ABCD <- sum(asv_list_table_ABCD[,2:ncol(asv_list_table_ABCD)])

# Vector containing all asv_list_reads values
asv_list_reads_all <- c(asv_list_reads_A_u, asv_list_reads_B_u, asv_list_reads_C_u, asv_list_reads_D_u, 
                        asv_list_reads_AB_u, asv_list_reads_AC_u, asv_list_reads_AD_u, asv_list_reads_BC_u, 
                        asv_list_reads_BD_u, asv_list_reads_CD_u, asv_list_reads_ABC_u, asv_list_reads_ABD_u, 
                        asv_list_reads_ACD_u, asv_list_reads_BCD_u, asv_list_reads_ABCD)

# Total sum of all asv_list_reads values
total_asv_list_reads <- sum(asv_list_reads_all)
total_asv <- sum(rowSums(ASV_table))

asv_list_reads_all_perc <- round(100 * asv_list_reads_all / sum(asv_list_reads_all), 5)

write.csv(asv_list_table_ABCD, "asv_list_table_ABCD.csv")
 




