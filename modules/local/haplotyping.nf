process HAPLOTYPING {
    tag "haplotyping"
    label 'process_medium'
    label 'immcantation'

    container "docker.io/bioconductor/bioconductor_docker:RELEASE_3_18"
    
    publishDir "${params.outdir}/haplotyping", mode: 'copy', pattern: "*"
    
    input:
    path(corrected_tsv)
    path(v_germline_fasta)
    path(d_germline_fasta)
    path(novel_csv)

    output:
    path("*_obs_hp2.csv"), emit: haplotyped_data
    path("*_hap.pdf"), emit: haplotype_plot
    path("*_hap2.pdf"), emit: haplotype_heatmap
    path("*_genotype.fasta"), emit: genotype_fasta
    path "versions.yml", emit: versions
    path("*_command_log.txt"), emit: logs

    script:
    def args = task.ext.args ?: ''
    def sample_name = corrected_tsv.baseName.replace('_corrected', '')
    """
    # Create a writable library directory
    mkdir -p \${PWD}/R_libs
    export R_LIBS_USER=\${PWD}/R_libs
    
    cat > run_haplotyping.R << 'ENDRSCRIPT'
.libPaths(c(Sys.getenv('R_LIBS_USER'), .libPaths()))

# Install required packages
if (!require('BiocManager', quietly=TRUE)) {
    install.packages('BiocManager', repos='https://cloud.r-project.org', lib=Sys.getenv('R_LIBS_USER'))
}
if (!require('remotes', quietly=TRUE)) {
    install.packages('remotes', repos='https://cloud.r-project.org', lib=Sys.getenv('R_LIBS_USER'))
}

# Install rabhit from Bitbucket using remotes
if (!require('rabhit', quietly=TRUE)) {
    remotes::install_bitbucket('yaarilab/rabhit', lib=Sys.getenv('R_LIBS_USER'))
}

BiocManager::install(c('airr','tigger','shazam','seqinr','purrr'), 
                   update=FALSE, ask=FALSE, lib=Sys.getenv('R_LIBS_USER'))

library(airr, lib.loc=Sys.getenv('R_LIBS_USER'))
library(rabhit, lib.loc=Sys.getenv('R_LIBS_USER'))
library(dplyr)
library(readr)
library(ggplot2)
library(tigger)
library(shazam)
library(seqinr)
library(purrr)

args <- commandArgs(trailingOnly = TRUE)
input_file <- args[1]
vdbase_file <- args[2]
ddbase_file <- args[3]
novel_file <- args[4]
nproc <- as.integer(args[5])
sample_id <- args[6]

cat('=== Haplotyping Analysis ===\\n')
cat('Sample:', sample_id, '\\n')
cat('Input corrected TSV:', input_file, '\\n')
cat('V database:', vdbase_file, '\\n')
cat('D database:', ddbase_file, '\\n')
cat('Novel alleles file:', novel_file, '\\n')
cat('============================\\n\\n')

# Load V and D gene databases
cat('Loading V gene database...\\n')
HVGERM <- readIgFasta(vdbase_file, strip_down_name = TRUE, force_caps = TRUE)
cat('Loaded', length(HVGERM), 'V sequences\\n')

cat('Loading D gene database...\\n')
HDGERM <- readIgFasta(ddbase_file, strip_down_name = TRUE, force_caps = TRUE)
cat('Loaded', length(HDGERM), 'D sequences\\n')

# Load the annotated data
cat('Loading corrected AIRR data...\\n')
db <- read_rearrangement(input_file)
cat('Loaded', nrow(db), 'rearrangements\\n')

# Load novel alleles if provided
if (file.exists(novel_file)) {
    file_info <- file.info(novel_file)
    if (file_info[["size"]] > 0) {
        novel <- read.csv(novel_file)
        cat('Loaded novel alleles:', nrow(novel), 'rows\\n')
    }
}

# Filter productive sequences
db <- subset(db, productive == TRUE)
cat('After productive filtering:', nrow(db), 'sequences\\n')

# Calculate mutation counts
cat('Calculating mutations by VDJ region...\\n')
db_obs <- observedMutations(db, 
                           sequenceColumn='sequence_alignment',
                           germlineColumn='germline_alignment_d_mask',
                           regionDefinition=IMGT_VDJ_BY_REGIONS,
                           frequency=FALSE, 
                           combine=FALSE,
                           nproc=nproc)

db_obs[["mu_count_cdr3"]] <- db_obs[["mu_count_cdr3_r"]] + db_obs[["mu_count_cdr3_s"]]
db_obs <- subset(db_obs, mu_count_cdr3 <= 0)
cat('After CDR3 mutation filter:', nrow(db_obs), 'sequences\\n')

# Calculate mutation counts by V region
cat('Calculating mutations by V region...\\n')
db_obs2 <- observedMutations(db_obs, 
                            sequenceColumn='sequence_alignment',
                            germlineColumn='germline_alignment_d_mask',
                            regionDefinition=IMGT_V_BY_SEGMENTS,
                            frequency=FALSE, 
                            combine=TRUE,
                            nproc=nproc)

db_obs2 <- subset(db_obs2, mu_count <= 3)
cat('After V region mutation filter:', nrow(db_obs2), 'sequences\\n')

# Collapse clones using sequence with fewest mutations
cat('Collapsing clones...\\n')
nm1 <- names(db_obs2)[73]
db_obs_hp <- purrr::map_dfr(nm1, ~ db_obs2 %>%
                       group_by(clone_id) %>%
                       slice_min(!! rlang::sym(.x))) %>% 
  ungroup()

# Collapse clones - remove duplicates
db_obs_hp <- db_obs_hp[!duplicated(db_obs_hp[["clone_id"]]), ]
cat('After clone collapse:', nrow(db_obs_hp), 'sequences\\n')

# Determine genotype
cat('Inferring genotype...\\n')
geno_freq <- inferGenotype(
  db_obs_hp,
  v_call = "v_call_genotyped",
  seq = "sequence_alignment",
  fraction_to_explain = 0.9,
  gene_cutoff = 1e-04,
  find_unmutated = FALSE,
  germline_db = HVGERM,
  novel = novel
)
cat('Inferred', nrow(geno_freq), 'genotype alleles\\n')

# Save genotype sequences
genotype_db <- genotypeFasta(geno_freq, HVGERM, novel)
write.fasta(as.list(genotype_db), names(genotype_db), 
           file.out = paste0(sample_id, '_genotype.fasta'))

# Reassign alleles - drop older v_call_genotyped column
if ('v_call_genotyped' %in% colnames(db_obs_hp)) {
    db_obs_hp2 <- db_obs_hp[, !colnames(db_obs_hp) %in% 'v_call_genotyped']
} else {
    db_obs_hp2 <- db_obs_hp
}

db_obs_hp2 <- reassignAlleles(db_obs_hp2, genotype_db)
db_obs_hp2[["subject"]] <- sample_id
write.csv(db_obs_hp2, file = paste0(sample_id, '_obs_hp2.csv'), row.names = FALSE)

# ============ HAPLOTYPE ANALYSIS ============
cat('Performing haplotype analysis...\\n')

# Start PDF for haplotype plot
pdf(file = paste0(sample_id, '_hap.pdf'), width = 12, height = 10)

# Filter out problematic J alleles
db_obs_hp2 <- subset(db_obs_hp2, !j_call %in% c('IGHJ6*04', 'IGHJ6*01'))

# Haplotype analysis for IGHJ6
haplo_db_J6 <- createFullHaplotype(db_obs_hp2, 
                                  toHap_col = "v_call_genotyped",
                                  hapBy_col = "j_call", 
                                  hapBy = "IGHJ6", 
                                  toHap_GERM = HVGERM,
                                  min_minor_fraction = 0.25)

# Drop unknown alleles - not in genotype
haplo_db_J62 <- subset(haplo_db_J6, !is.na(alleles))

# Plot the haplotype map
if (nrow(haplo_db_J62) > 0) {
    plotHaplotype(haplo_db_J62)
} else {
    plot.new()
    text(0.5, 0.5, 'No haplotypes found for IGHJ6', cex=1.5)
}
dev.off()
cat('Saved haplotype plot\\n')

# ============ HAPLOTYPE HEATMAP ============
cat('Creating haplotype heatmap...\\n')

# Drop erroneous j allele
dbc <- subset(db_obs_hp2, !j_call %in% c('IGHJ6*04', 'IGHJ6*01'))

# Inferred haplotype summary table
haplo_db <- createFullHaplotype(dbc, 
                               toHap_col = "v_call_genotyped",
                               hapBy_col = "j_call", 
                               hapBy = "IGHJ6", 
                               toHap_GERM = HVGERM, 
                               min_minor_fraction = 0.25)

# Drop unknown alleles - not in genotype
haplo_db <- subset(haplo_db, !is.na(alleles))

# Plot the haplotype inferred heatmap
if (nrow(haplo_db) > 0) {
    p.list <- hapHeatmap(haplo_db, size_annot = 1, 
                       file = paste0(sample_id, '_hap2.pdf'))
} else {
    pdf(paste0(sample_id, '_hap2.pdf'), width = 12, height = 10)
    plot.new()
    text(0.5, 0.5, 'No haplotypes found for heatmap', cex=1.5)
    dev.off()
}
cat('Saved haplotype heatmap\\n')

cat('=== Haplotyping complete for', sample_id, '===\\n')
ENDRSCRIPT

    # Run the R script
    Rscript run_haplotyping.R $corrected_tsv $v_germline_fasta $d_germline_fasta $novel_csv $task.cpus $sample_name > ${sample_name}_haplotyping_command_log.txt 2>&1

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$( Rscript -e "cat(R.version.string)" )
    END_VERSIONS
    """
}