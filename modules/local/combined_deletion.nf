process COMBINED_DELETION {
    tag "combined_deletion"
    label 'process_medium'
    label 'immcantation'

    container "docker.io/bioconductor/bioconductor_docker:RELEASE_3_18"
    
    publishDir "${params.outdir}/haplotyping/combined", mode: 'copy', pattern: "*"
    
    input:
    path(haplotyped_csv_files)

    output:
    path("combined_HaplotypeDeletions.csv"), emit: deletion_summary
    path("combined_plotDeletions.pdf"), emit: deletion_plot
    path("combined_deletion_data.tsv"), emit: combined_data
    path "versions.yml", emit: versions
    path("*_command_log.txt"), emit: logs

    script:
    """
    mkdir -p /tmp/R_libs
    export R_LIBS_USER=/tmp/R_libs
    
    # Install rabhit from Bitbucket using remotes
    Rscript -e "
        .libPaths(c('/tmp/R_libs', .libPaths()))
        if (!require('remotes', quietly=TRUE)) {
            install.packages('remotes', repos='https://cloud.r-project.org')
        }
        if (!require('rabhit', quietly=TRUE)) {
            remotes::install_bitbucket('yaarilab/rabhit')
        }
    "
    
    Rscript -e "
        # Set library path
        .libPaths(c('/tmp/R_libs', .libPaths()))
        
        library(rabhit)
        library(dplyr)
        
        # Get haplotyped files
        hap_files <- commandArgs(trailingOnly = TRUE)
        cat('Processing', length(hap_files), 'files\\n')
        
        # Combine all files
        combined_data <- data.frame()
        for (f in hap_files) {
            df <- read.csv(f)
            cat('Loaded', nrow(df), 'rows from', basename(f), '\\n')
            combined_data <- bind_rows(combined_data, df)
        }
        
        cat('Total combined rows:', nrow(combined_data), '\\n')
        
        # Prepare data for deletion analysis
        dbc <- combined_data
        
        # Select required columns
        dbc_df <- dbc %>% dplyr::select(subject, v_call_genotyped, d_call, j_call)
        
        # Rename v_call_genotyped to v_call
        dbc_df <- dbc_df %>% dplyr::rename(v_call = v_call_genotyped)
        
        cat('Running deletionsByBinom on combined data...\\n')
        
        # Run deletion analysis
        del_binom_db1 <- deletionsByBinom(dbc_df)
        
        # Don't plot IGHJ (filter out J genes)
        del_binom_db_fin <- del_binom_db1[grep('IGHJ', del_binom_db1[['gene']], invert = TRUE), ]
        
        # Write deletion summary
        write.csv(del_binom_db_fin, 'combined_HaplotypeDeletions.csv', row.names=FALSE)
        cat('Saved deletion summary for', length(unique(dbc[['subject']])), 'samples\\n')
        
        # Create combined deletion plot
        pdf('combined_plotDeletions.pdf', height = 12, width = 16)
        plotDeletionsByBinom(del_binom_db_fin)
        dev.off()
        cat('Saved combined deletion plot\\n')
        
        # Save combined data for reference
        write.csv(combined_data, 'combined_deletion_data.tsv', row.names=FALSE)
        
        cat('=== Combined deletion analysis complete ===\\n')
    " ${haplotyped_csv_files.join(' ')} > combined_deletion_command_log.txt 2>&1

    # Simple versions.yml without heredoc
    echo "\"${task.process}\":
    r-base: \$(Rscript -e \"cat(R.version.string)\")
    rabhit: \$(Rscript -e \".libPaths(c('/tmp/R_libs', .libPaths())); library(rabhit); cat(as.character(packageVersion('rabhit')))\")" > versions.yml
    """
}