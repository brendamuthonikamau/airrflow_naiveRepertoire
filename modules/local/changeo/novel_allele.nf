process NOVEL_ALLELE {
    tag "$meta.id"
    label 'process_medium'
    label 'immcantation'

    // container "docker.io/bioconductor/bioconductor_docker:RELEASE_3_18"
     container "docker.io/immcantation/suite:4.7.0"
    // Add this to publish outputs to results directory
    publishDir "${params.outdir}/novel_allele", mode: 'copy', pattern: "${meta.id}_*.{csv,tsv,fasta,png}"

    input:
    tuple val(meta), path(db_pass_tsv)
    path(v_germline_fasta)

    output:
    tuple val(meta), path("${meta.id}_novel.csv"), emit: novel_csv
    tuple val(meta), path("${meta.id}_infergeno.csv"), emit: infergeno_csv
    tuple val(meta), path("${meta.id}_IGHV_genotype.fasta"), emit: genotype_fasta
    tuple val(meta), path("${meta.id}_corrected.tsv"), emit: corrected_tsv
    tuple val(meta), path("${meta.id}_evidence.csv"), emit: evidence_csv
    // tuple val(meta), path("${meta.id}_novel.png"), emit: novel_plot
    // tuple val(meta), path("${meta.id}_genotype.png"), emit: genotype_plot
    tuple val(meta), path("${meta.id}_novel.png"), emit: novel_plot, optional: true
    tuple val(meta), path("${meta.id}_genotype.png"), emit: genotype_plot, optional: true
    path "versions.yml", emit: versions
    path("*_command_log.txt"), emit: logs

    script:
    def args = task.ext.args ?: ''
    """
    Rscript -e "
        # With immcantation/suite:4.7.0, tigger and airr are pre-installed
        library(tigger)
        library(airr)
        library(dplyr)
        library(readr)
        library(seqinr)
        library(ggplot2)
        
        args <- commandArgs(trailingOnly = TRUE)
        input_file <- args[1]
        vdbase_file <- args[2]
        sample_id <- args[3]
        species <- args[4]
        nproc <- as.integer(args[5])
        
        cat('=== Novel Allele Detection ===\\n')
        cat('Sample:', sample_id, '\\n')
        cat('Input:', input_file, '\\n')
        cat('V DB:', vdbase_file, '\\n')
        cat('==============================\\n\\n')
        
        vdbase <- readIgFasta(vdbase_file, strip_down_name = TRUE, force_caps = TRUE)
        data <- read_rearrangement(input_file)
        data <- subset(data, locus == 'IGH' & productive == 'TRUE')
        
        if (nrow(data) < 100) {
            write.csv(data.frame(), file = paste0(sample_id, '_novel.csv'), row.names = FALSE)
            write_tsv(data, file = paste0(sample_id, '_corrected.tsv'))
            quit(status = 0)
        }
        
        novel <- findNovelAlleles(data, vdbase, min_seqs = 100, j_max = 0.1, nproc = nproc)
        novel_rows <- selectNovel(novel)
        write.csv(novel_rows, file = paste0(sample_id, '_novel.csv'), row.names = FALSE)

        if (nrow(novel_rows) > 0) {
            bp <- ggplot(novel_rows, aes(x = polymorphism_call, y = mut_pass_count)) + 
                geom_bar(stat = 'identity', fill = 'steelblue2') +
                labs(x = 'Gene', y = 'Sequence count') +
                ggtitle(paste('Novel alleles -', sample_id)) +
                theme_classic() +
                theme(axis.text.x = element_text(angle = 45, hjust = 1))
            ggsave(paste0(sample_id, '_novel.png'), plot = bp, width = 6, height = 4, dpi = 300)
        }
        
        geno_bayesian <- inferGenotype(data, germline_db = vdbase, novel = novel, fraction_to_explain = 0.95)
        write.csv(geno_bayesian, file = paste0(sample_id, '_infergeno.csv'), row.names = FALSE)
        
        genotype_db <- genotypeFasta(geno_bayesian, vdbase, novel)
        write.fasta(as.list(genotype_db), names(genotype_db), file.out = paste0(sample_id, '_IGHV_genotype.fasta'))
        
        if (nrow(geno_bayesian) > 0) {
            p <- plotGenotype(geno_bayesian, text_size = 10)
            ggsave(paste0(sample_id, '_genotype.png'), plot = p, width = 7, height = 8, dpi = 300)
        }
        
        sample_db <- reassignAlleles(data, genotype_db)
        write_tsv(sample_db, file = paste0(sample_id, '_corrected.tsv'))
        
        evidence <- generateEvidence(sample_db, novel, geno_bayesian, genotype_db, vdbase)
        write.csv(evidence, file = paste0(sample_id, '_evidence.csv'), row.names = FALSE)
        
        cat('=== Done ===\\n')
    " $db_pass_tsv $v_germline_fasta $meta.id $meta.species $task.cpus $args > ${meta.id}_novel_allele_command_log.txt 2>&1

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$( Rscript -e "cat(R.version.string)" )
    END_VERSIONS
    """
}

//     script:
//     def args = task.ext.args ?: ''
//     """
//     # Create a writable library directory
//     mkdir -p \${PWD}/R_libs
//     export R_LIBS_USER=\${PWD}/R_libs
    
//     Rscript -e "
//         # Set library path to writable location
//         .libPaths(c(Sys.getenv('R_LIBS_USER'), .libPaths()))
        
//         # Install packages to user library
//         install.packages('BiocManager', repos='https://cloud.r-project.org', lib=Sys.getenv('R_LIBS_USER'))
//         BiocManager::install(c('tigger', 'airr'), update=FALSE, ask=FALSE, lib=Sys.getenv('R_LIBS_USER'))
        
//         library(tigger, lib.loc=Sys.getenv('R_LIBS_USER'))
//         library(airr, lib.loc=Sys.getenv('R_LIBS_USER'))
//         library(dplyr)
//         library(readr)
//         library(seqinr)
//         library(ggplot2)
        
//         args <- commandArgs(trailingOnly = TRUE)
//         input_file <- args[1]
//         vdbase_file <- args[2]
//         sample_id <- args[3]
//         species <- args[4]
//         nproc <- as.integer(args[5])
        
//         cat('=== Novel Allele Detection ===\\n')
//         cat('Sample:', sample_id, '\\n')
//         cat('Input:', input_file, '\\n')
//         cat('V DB:', vdbase_file, '\\n')
//         cat('==============================\\n\\n')
        
//         vdbase <- readIgFasta(vdbase_file, strip_down_name = TRUE, force_caps = TRUE)
//         data <- read_rearrangement(input_file)
//         data <- subset(data, locus == 'IGH' & productive == 'TRUE')
        
//         if (nrow(data) < 100) {
//             write.csv(data.frame(), file = paste0(sample_id, '_novel.csv'), row.names = FALSE)
//             write_tsv(data, file = paste0(sample_id, '_corrected.tsv'))
//             quit(status = 0)
//         }
        
//         novel <- findNovelAlleles(data, vdbase, min_seqs = 100, j_max = 0.1, nproc = nproc)
//         novel_rows <- selectNovel(novel)
//         write.csv(novel_rows, file = paste0(sample_id, '_novel.csv'), row.names = FALSE)

//         if (nrow(novel_rows) > 0) {
//             bp <- ggplot(novel_rows, aes(x = polymorphism_call, y = mut_pass_count)) + 
//                 geom_bar(stat = 'identity', fill = 'steelblue2') +
//                 labs(x = 'Gene', y = 'Sequence count') +
//                 ggtitle(paste('Novel alleles -', sample_id)) +
//                 theme_classic() +
//                 theme(axis.text.x = element_text(angle = 45, hjust = 1))
//             ggsave(paste0(sample_id, '_novel.png'), plot = bp, width = 6, height = 4, dpi = 300)
//         }
        
//         geno_bayesian <- inferGenotype(data, germline_db = vdbase, novel = novel, fraction_to_explain = 0.95)
//         write.csv(geno_bayesian, file = paste0(sample_id, '_infergeno.csv'), row.names = FALSE)
        
//         genotype_db <- genotypeFasta(geno_bayesian, vdbase, novel)
//         write.fasta(as.list(genotype_db), names(genotype_db), file.out = paste0(sample_id, '_IGHV_genotype.fasta'))
        
//         if (nrow(geno_bayesian) > 0) {
//             p <- plotGenotype(geno_bayesian, text_size = 10)
//             ggsave(paste0(sample_id, '_genotype.png'), plot = p, width = 7, height = 8, dpi = 300)
//         }
        
        
//         sample_db <- reassignAlleles(data, genotype_db)
//         write_tsv(sample_db, file = paste0(sample_id, '_corrected.tsv'))
        
//         evidence <- generateEvidence(sample_db, novel, geno_bayesian, genotype_db, vdbase)
//         write.csv(evidence, file = paste0(sample_id, '_evidence.csv'), row.names = FALSE)
        
//         cat('=== Done ===\\n')
//     " $db_pass_tsv $v_germline_fasta $meta.id $meta.species $task.cpus $args > ${meta.id}_novel_allele_command_log.txt 2>&1

//     cat <<-END_VERSIONS > versions.yml
//     "${task.process}":
//         r-base: \$( Rscript -e "cat(R.version.string)" )
//     END_VERSIONS
//     """
// }