## 07 — Eukaryote filtering and ASV preparation
## Filters V9 representative sequences using the eukaryotic signature and prepares ASV lists.

library(DECIPHER)
library(tidyverse)
library(magrittr)

extract_euk_seqs_v9<-function(seqs){
  
  dna <- readDNAStringSet(seqs)
  dnadf<-as.data.frame(dna)
  dnadf$seq_name<-rownames(dnadf)
  
  final_df<-dnadf %>% 
    select(2,1) %>%
    set_colnames(c('seq_id','seq')) %>%  
    mutate(euk_sig=substr(seq, 1, 4)) %>% 
    mutate(keepers=ifelse(euk_sig=='GTCG','keep','drop')) %>% 
    filter(keepers=='keep')
  
  seq = final_df$seq
  names(seq) = final_df$seq_id
  dna = DNAStringSet(seq)
  
  writeXStringSet(dna,'onlyeuks.fasta') }
# Example: extract_euk_seqs_v9("input.fasta")

# Define a regular expression to match the pattern at the beginning of each sequence
pattern <- "^GTCG"

# Find the positions of the sequences that match the pattern
keep_positions <- grepl(pattern, seqs)

# Keep only the sequences that match the pattern
fasta_filtered <- seqs[keep_positions]

# Write the filtered FASTA file to disk
writeXStringSet(fasta_filtered, "V9_filtered_rep_seq_lulu0.97_euk.fasta")

# Read in the FASTA file
fasta <- readDNAStringSet("output.fasta")

# Extract the sequence names
asv_ids <- names(fasta)

# Write the ASV ID list to a text file
writeLines(asv_ids, "asv_ids.txt")



# Read in the ASV IDs to keep
asv_list <- readLines("asv_ids.txt")

# Filter the ASV table to keep only the ASVs that are in the list
asv_table_filtered <- filter(asv_table, ASV_ID %in% asv_ids_to_keep)

# Write the filtered ASV table to a file
write.csv(asv_table_filtered, "asv_table_filtered.csv", row.names = F)
asv_table_filtered <- read.csv("asv_table_filtered.csv", header = TRUE, row.names = 1 )

total_reads <- sum(asv_table_filtered)
print(total_reads)
  
  # R Analysis of Sequence Lengths
  
  # Load the necessary packages, including "Biostrings" and "dplyr"
  
  library(Biostrings)
  library(dplyr)
  
  # Import the representative sequence fasta file into R 
  # using the "readDNAStringSet" function from the "Biostrings" package
  
  seqs <- readDNAStringSet("V9_filtered_rep_seq_lulu0.97_euk_10.fasta")
  
  # Use the "width" function to extract the length of each sequence 
  # in the fasta file and store it in a new variable
  
  seqs_length <- width(seqs)
  
  # Import the ASV table into R and convert it into a data frame
  asv_table <- read.table("V9_filtered_asv_microDecon_lulu_0.97.tsv", header = TRUE, row.names = 1, sep = "\t", stringsAsFactors=FALSE)
  asv_table <- read.csv("ASV_table.csv", header = TRUE)
  asv_df <- as.data.frame(asv_table)
  
  # Merge the ASV table data frame with the sequence length data frame using the sequence ID as the key
  merged_df <- merge(asv_df, data.frame(seqs_length), by = "row.names")
  
  # Use the "summary" function to get a summary of the sequence length distribution
  summary(merged_df$seqs_length)
  
  #create a histogram of the length distribution
  
  library(ggplot2)
  
  ggplot(merged_df, aes(x = seqs_length)) + 
    geom_histogram(binwidth = 10, color = "black", fill = "lightblue") +
    labs(x = "Sequence length", y = "Count", title = "Length distribution of V9 sequence reads")
  
  
  
  # sum up abundance counts of all ASVs
  asv_table <- read.table("V9_asvs-table.tsv", header = TRUE, row.names = 1, sep = "\t", stringsAsFactors=FALSE)
  asv_table <- read.csv("ASV_table.csv", header = TRUE, row.names = 1)
  total_reads <- sum(colSums(asv_table))
  
  # print total number of reads
  print(total_reads)
 
  
  
  
  
  
  # Read in FASTA file
  library(Biostrings)
  sequences <- readDNAStringSet("V9_filtered_rep_seq_lulu0.97_euk.fasta")
  
  # Filter out sequences not in ASV list
  sequences_filtered <- sequences[names(sequences) %in% asv_list]
  
  # Write out filtered sequences to new FASTA file
  writeXStringSet(sequences_filtered, "V9_filtered_rep_seq_lulu0.97_euk_10.fasta")
  
  
  
  
