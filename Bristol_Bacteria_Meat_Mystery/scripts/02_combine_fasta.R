fasta_dir <- "prepared_fasta"
fasta_files <- list.files(fasta_dir, pattern = "\\.fasta$", full.names = TRUE)
length(fasta_files)

read_one_fasta <- function(file) {
  lines <- readLines(file)
  paste(lines[-1], collapse = "")
}

sequences <- vapply(fasta_files, read_one_fasta, character(1))
names(sequences) <- tools::file_path_sans_ext(basename(fasta_files))

# Prepare one FASTA record per sequence
records <- paste0(">", names(sequences), "\n", sequences)

# Write all records to one FASTA file
combined_file <- "all_sequences.fasta"
writeLines(records, combined_file)
