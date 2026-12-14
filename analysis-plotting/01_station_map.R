## 01 — Station map
## Maps Nordic Seas sampling stations and their water depths.

library(ggplot2)
library(maps)

# Read in the Excel file containing the station data
data <- read.csv("station.csv", header = TRUE)

# Define the longitude and latitude coordinates to create a zoomed-in map of the Greenland Sea
lon_min <- -24
lon_max <- 30
lat_min <- 70
lat_max <- 82

# Get the map data for the zoomed-in area
map_data <- map_data("world", ylim = c(lat_min, lat_max), xlim = c(-30, lon_max))

# Create the plot
ggplot(data, aes(x = long, y = lat, fill = water_depth, group = cruise)) +
  geom_polygon(data = map_data, aes(x = long, y = lat, group = group), fill = "gray50", color = "gray") +
  geom_point(size = 3, shape = 21, stroke = 0.5, aes(fill = water_depth)) +
  scale_fill_gradient(low = "blue", high = "red", name = "Water Depth", trans = "reverse") +
  theme_bw() +
  xlim(c(lon_min, lon_max)) +
  ylim(c(lat_min, lat_max)) +
  coord_fixed(ratio = 3/1) +
  geom_text(aes(x = long, y = lat, label = station), size = 3, vjust = -0.5)
  



# Define the custom transformation function
trans_depth <- function(x) {
  (3000 - x) / 3000
}

# Create the plot with the custom transformation function
ggplot(data, aes(x = long, y = lat, fill = water_depth, group = cruise)) +
  geom_polygon(data = map_data, aes(x = long, y = lat, group = group), fill = "gray50", color = "gray") +
  geom_point(size = 3, shape = 21, stroke = 0.5, aes(fill = water_depth)) +
  scale_fill_gradient(low = "blue", high = "red", name = "Water Depth", 
                      trans = "reverse", 
                      limits = c(0, 3000), 
                      oob = scales::squish, 
                      breaks = seq(0, 3000, 500), 
                      labels = scales::label_number(scale = 1e-3),
                      trans = trans_depth) +
  theme_void() +
  labs(title = "Stations with Water Depth by Cruise ID", subtitle = "Using ggplot2 and maps packages in R") +
  xlim(c(lon_min, lon_max)) +
  ylim(c(lat_min, lat_max)) +
  coord_fixed() +
  geom_text(aes(label = station_name), size = 3, nudge_x = 0.5, nudge_y = 0.5)

