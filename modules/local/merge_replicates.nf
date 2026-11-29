process MERGE_REPLICATES {
    tag "${subject_id}"
    label 'process_low'

    container "docker.io/bioconductor/bioconductor_docker:RELEASE_3_18"
    
    publishDir "${params.outdir}/merged_replicates", mode: 'copy', pattern: "${subject_id}_merged.tsv"
    
    input:
    tuple val(subject_id), path(tsv_files)

    output:
    path("${subject_id}_merged.tsv"), emit: merged_tsv
    path "versions.yml", emit: versions
    path("*_command_log.txt"), emit: logs

    script:
    // Convert the list to a space-separated string
    def files_list = tsv_files.join(' ')
    """
    # Copy first file as base
    cp ${tsv_files[0]} ${subject_id}_merged.tsv
    
    # Append remaining files (skip header)
    for file in ${tsv_files[1..-1].join(' ')}; do
        tail -n +2 \$file >> ${subject_id}_merged.tsv
    done
    
    echo "Merged ${tsv_files.size()} files for subject ${subject_id}" > ${subject_id}_merge_command_log.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bash: \$( bash --version | head -1 )
    END_VERSIONS
    """
}