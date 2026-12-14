source("analysis-plotting/00_functions.R")
make_dirs()

counts <- read_counts("data/raw/asv_counts.csv")
metadata <- read_metadata("data/raw/sample_metadata.csv", rownames(counts))
if (!"sample_type" %in% names(metadata)) stop("Metadata requires a sample_type column.", call. = FALSE)
if (!all(metadata$sample_type %in% sample_types)) stop("Unexpected sample_type value.", call. = FALSE)

write.csv(counts, "data/processed/asv_counts_validated.csv")
write.csv(metadata, "data/processed/sample_metadata_validated.csv")
