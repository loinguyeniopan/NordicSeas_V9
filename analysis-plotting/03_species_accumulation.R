## 03 — Species accumulation curves
## Compares ASV accumulation among surface water, 100 m water, bottom water, and sediment.

library(vegan)

asv1 <- read.csv("type_sample1.csv", row.names = 1, header= TRUE)
asv2 <- read.csv("type_sample2.csv", row.names = 1, header= TRUE)
asv3 <- read.csv("type_sample3.csv", row.names = 1, header= TRUE)
asv4 <- read.csv("type_sample4.csv", row.names = 1, header= TRUE)

# Create a sample data frame with three levels of taxon group
asv1 <- data.frame(asv1)
asv2 <- data.frame(asv2)
asv3 <- data.frame(asv3)
asv4 <- data.frame(asv4)



library(vegan)

curve1 <- specaccum(asv1, method = "random", permutations = 1000)
curve2 <- specaccum(asv2, method = "random", permutations = 1000)
curve3 <- specaccum(asv3, method = "random", permutations = 1000)
curve4 <- specaccum(asv4, method = "random", permutations = 1000)

plot(curve1, col = "red", lty = 1, xlab = "Number of samples", ylab = "Number of unique species", main = "Accumulation curves for 4 sample groups")
points(curve2, col = "blue", lty = 2, add = TRUE)
points(curve3, col = "green", lty = 3, add = TRUE)
points(curve4, col = "purple", lty = 4, add = TRUE)
legend("bottomright", legend = c("Group 1", "Group 2", "Group 3", "Group 4"), col = c("red", "blue", "green", "purple"), lty = c(1, 2, 3, 4))

plot(curve1, ylim = c(0, 8000), xlim = c(0, 25), ci.type = "poly", col = "blue", lwd = 3, lty = 1, 
     ci.lty = 0, ci.col = "lightblue", xlab = "Number of samples", ylab = "Number of ASVs")
plot(curve2, ci.type = "poly", col = "red", lwd = 3, lty = 1,
     ci.lty = 0, ci.col = "pink", add = TRUE)
plot(curve3, ci.type = "poly", col = "black", lwd = 3, lty = 1,
     ci.lty = 0, ci.col = "gray", add = TRUE)
plot(curve4, ci.type = "poly", col = "orange", lwd = 3, lty = 1,
     ci.lty = 0, ci.col = "gold", add = TRUE)

legend(x = "bottomright", legend = c("surface water",
                                     "100m water",
                                     "bottom water",
                                     "sediment"), 
                          fill = c("blue", "red", "black", "orange"))


# group the samples by type_sample
library(dplyr)
groups <- df %>% group_by(type) %>% summarize_all(list(~.))


# extract the datasets for each group
datasets <- list()
for (i in 1:length(curves)) {
  group_name <- names(curves)[i]
  datasets[[group_name]] <- groups %>%
    filter(type == group_name) %>%
    select(-type)
}

# calculate the accumulation curves for each group
library(vegan)

curves <- lapply(groups[-1], specaccum)

# plot the accumulation curves for each group on the same plot
plot(curves[[1]], col = "red", lty = 1, xlab = "Number of samples", ylab = "Number of unique species", main = "Accumulation curves for sample groups")
for (i in 2:length(curves)) {
  points(curves[[i]], col = rainbow(length(curves))[i], lty = i)
}
legend("bottomright", legend = names(curves), col = rainbow(length(curves)), lty = 1:length(curves))







