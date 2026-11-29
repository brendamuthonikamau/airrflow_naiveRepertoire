#!/usr/bin/env Rscript

# Load required libraries
suppressPackageStartupMessages({
    library(tigger)
    library(airr)
    library(dplyr)
    library(readr)
    library(seqinr)
    library(ggplot2)
})

# Parse command line arguments
args <- commandArgs(trailingOnly = TRUE)
input_file <- args[1]       # db_pass_tsv
vdbase_file <- args[2]      # v_germline_fasta
sample_id <- args[3]        # meta.id
species <- args[4]          # meta.species
nproc <- as.integer(args[5]) # task.cpus
extra_args <- args[6]       # Additional arguments if needed

# Log message
cat("=== Novel Allele Detection ===\n")
cat("Sample ID:", sample_id, "\n")
cat("Species:", species, "\n")
cat("Input file:", input_file, "\n")
cat("V database:", vdbase_file, "\n")
cat("CPUs:", nproc, "\n")
cat("==============================\n\n")

# ___________________Load_required_datasets________________________

# Import the V gene database
cat("Loading V gene database...\n")
vdbase <- readIgFasta(vdbase_file, strip_down_name = TRUE, 
                      force_caps = TRUE)
cat("Loaded", length(vdbase), "V gene sequences\n\n")

# ____________________Analysis_starts_here_________________________

# Import the AIRR data file in TSV format
cat("Loading AIRR data...\n")
data <- read_rearrangement(input_file)
cat("Loaded", nrow(data), "rearrangements\n")

# Subset the data to heavy chain and productive genes
original_rows <- nrow(data)
data <- subset(data, locus == "IGH")
cat("After IGH filtering:", nrow(data), "sequences\n")

data <- subset(data, productive == "TRUE")
cat("After productive filtering:", nrow(data), "sequences\n\n")

# Check if we have enough sequences
min_seqs <- 100
if (nrow(data) < min_seqs) {
    warning("Only ", nrow(data), " sequences available (need ", min_seqs, "). Skipping novel allele detection.")
    
    # Create empty outputs
    write.csv(data.frame(), file = paste0(sample_id, "_novel.csv"), row.names = FALSE)
    write.csv(data.frame(), file = paste0(sample_id, "_infergeno.csv"), row.names = FALSE)
    write.fasta(list(), names = character(0), file.out = paste0(sample_id, "_IGHV_genotype.fasta"))
    write_tsv(data, file = paste0(sample_id, "_corrected.tsv"))
    write.csv(data.frame(), file = paste0(sample_id, "_evidence.csv"), row.names = FALSE)
    
    # Create empty plot
    png(paste0(sample_id, "_novel.png"), width = 6, height = 4, units = "in", res = 300)
    plot.new()
    text(0.5, 0.5, paste("Insufficient sequences for analysis\n(", nrow(data), "<", min_seqs, ")"), 
         cex = 1.2, col = "red")
    dev.off()
    
    png(paste0(sample_id, "_genotype.png"), width = 7, height = 8, units = "in", res = 300)
    plot.new()
    text(0.5, 0.5, paste("Insufficient sequences for analysis\n(", nrow(data), "<", min_seqs, ")"), 
         cex = 1.2, col = "red")
    dev.off()
    
    quit(status = 0)
}

# ----Detect novel alleles----
cat("=== Detecting novel alleles ===\n")
cat("Parameters: min_seqs=100, j_max=0.1, y_intercept=0.3\n")

novel <- findNovelAlleles(data, vdbase, 
                         min_seqs = 100, 
                         j_max = 0.1, 
                         nproc = nproc, 
                         y_intercept = 0.3)

# Extract and view the rows that contain successful novel allele calls
novel_rows <- selectNovel(novel)
cat("Found", nrow(novel_rows), "potential novel alleles\n")
write.csv(novel_rows, file = paste0(sample_id, "_novel.csv"), row.names = FALSE)

# Plot the graph of novel alleles
if (nrow(novel_rows) > 0) {
    cat("Creating novel allele plot...\n")
    bp <- ggplot(novel_rows, aes(x = polymorphism_call, y = mut_pass_count)) + 
        geom_bar(stat = "identity", fill = "steelblue2") +
        labs(x = "Gene", y = "Sequence count") +
        ggtitle(paste("Novel alleles -", sample_id)) +
        theme_classic()
    
    bp <- bp + theme(axis.text.x = element_text(size = 12, face = "bold", angle = 45, hjust = 1),
                     axis.line.x = element_line(colour = "black", linewidth = 0.75),
                     axis.line.y = element_line(colour = "black", linewidth = 0.75),
                     axis.text.y = element_text(size = 12, face = "bold"),
                     axis.title.y = element_text(size = 14, face = "bold"),
                     axis.title.x = element_text(size = 14, face = "bold"),
                     strip.text.x = element_text(size = 14, face = "bold")) + 
        theme(legend.position = "none") + 
        theme(plot.title = element_text(hjust = 0.5, size = 18, face = "bold"))
    
    # Save plot
    ggsave(paste0(sample_id, "_novel.png"), plot = bp, width = 6, height = 4, dpi = 300)
} else {
    cat("No novel alleles detected. Creating empty plot...\n")
    png(paste0(sample_id, "_novel.png"), width = 6, height = 4, units = "in", res = 300)
    plot.new()
    text(0.5, 0.5, "No novel alleles detected", cex = 1.2, col = "gray50")
    dev.off()
}

# ----Infer the individual's genotype using the bayesian method----
cat("\n=== Inferring genotype (Bayesian method) ===\n")
cat("Parameters: fraction_to_explain=0.95, find_unmutated=TRUE\n")

geno_bayesian <- inferGenotype(data, 
                              germline_db = vdbase, 
                              novel = novel,
                              fraction_to_explain = 0.95, 
                              find_unmutated = TRUE)

cat("Inferred", nrow(geno_bayesian), "genotype alleles\n")
write.csv(geno_bayesian, file = paste0(sample_id, "_infergeno.csv"), row.names = FALSE)

# Save the genotype sequences to a vector
genotype_db <- genotypeFasta(geno_bayesian, vdbase, novel)
write.fasta(as.list(genotype_db), names(genotype_db), nbchar = 80, 
            file.out = paste0(sample_id, "_IGHV_genotype.fasta"))
cat("Saved", length(genotype_db), "genotype sequences to FASTA\n")

# Make a colorful visualization
if (nrow(geno_bayesian) > 0) {
    cat("Creating genotype plot...\n")
    p <- plotGenotype(geno_bayesian, text_size = 10)
    ggsave(paste0(sample_id, "_genotype.png"), plot = p, width = 7, height = 8, dpi = 300)
} else {
    png(paste0(sample_id, "_genotype.png"), width = 7, height = 8, units = "in", res = 300)
    plot.new()
    text(0.5, 0.5, "No genotype alleles inferred", cex = 1.2, col = "gray50")
    dev.off()
}

# ----Correct allele assignments using personalized genotype----
cat("\n=== Correcting allele assignments ===\n")
sample_db <- reassignAlleles(data, genotype_db)
write_tsv(sample_db, file = paste0(sample_id, "_corrected.tsv"))
cat("Saved corrected assignments to TSV\n")

# Calculate statistics
cat("\n=== Correction Statistics ===\n")
# Find alleles not in genotype
not_in_genotype <- sample_db$v_call %>%
    strsplit(",") %>%
    unlist() %>%
    unique() %>%
    setdiff(names(genotype_db))

stats_df <- data.frame(
    Metric = c("Ambiguous calls", "Calls to non-genotype alleles"),
    Before = c(mean(grepl(",", sample_db$v_call)), 
               mean(sample_db$v_call %in% not_in_genotype)),
    After = c(mean(grepl(",", sample_db$v_call_genotyped)), 
              mean(sample_db$v_call_genotyped %in% not_in_genotype))
)

print(round(stats_df, 3))
cat("\n")

# Generate evidence
cat("Generating evidence summary...\n")
evidence <- generateEvidence(sample_db, novel, geno_bayesian, genotype_db, vdbase, 
                             fields = NULL)

write.csv(evidence, file = paste0(sample_id, "_evidence.csv"), row.names = FALSE)

# Print top evidence rows
if (nrow(evidence) > 0) {
    cat("\n=== Top Evidence ===\n")
    evidence_summary <- evidence %>%
        select(gene, allele, polymorphism_call, sequences, unmutated_frequency) %>%
        head(10)
    print(evidence_summary)
}

cat("\n=== Novel allele detection complete for", sample_id, "===\n")