# Shared helpers for the Nordic Seas metabarcoding analyses.
sample_types <- c("surface_water", "100m_water", "bottom_water", "sediment")

load_packages <- function(packages) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing packages: ", paste(missing, collapse = ", "), call. = FALSE)
  invisible(lapply(packages, library, character.only = TRUE))
}

read_counts <- function(path) {
  x <- as.matrix(read.csv(path, row.names = 1, check.names = FALSE))
  storage.mode(x) <- "numeric"
  if (anyNA(x) || any(x < 0) || any(x != round(x))) stop("Counts must be non-negative integers.", call. = FALSE)
  if (any(rowSums(x) == 0)) stop("Remove zero-read samples before analysis.", call. = FALSE)
  x
}

read_metadata <- function(path, sample_ids) {
  x <- read.csv(path, row.names = 1, check.names = FALSE)
  if (length(setdiff(sample_ids, rownames(x)))) stop("Metadata IDs do not match count-table IDs.", call. = FALSE)
  x[sample_ids, , drop = FALSE]
}

make_dirs <- function() {
  dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
  dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
  dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
}

save_plot <- function(plot, filename, width = 8, height = 6) {
  ggplot2::ggsave(file.path("results/figures", filename), plot, width = width, height = height, dpi = 300)
}
