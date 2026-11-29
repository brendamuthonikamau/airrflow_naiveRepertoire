process PRESTO_COLLAPSESEQ {
    tag "$meta.id"
    label "process_medium"
    label 'immcantation'

    conda "bioconda::presto=0.7.6"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/c5/c538a0e310c303233164cbe486b5e5f6bddcf18975a9b20ac2f590f151f03e62/data' :
        'biocontainers/presto:0.7.6--pyhdfd78af_0' }"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("*_collapse-unique.fastq") , emit: reads
    tuple val(meta), path("*_collapse-unique.fasta") , emit: reads_fasta  // NEW OUTPUT Brenda
    path("*_command_log.txt") , emit: logs
    path("*_table.tab")
    path("versions.yml"), emit: versions



    script:
    def args = task.ext.args ?: ''
    def args2 = task.ext.args2 ?: ''
    """
    CollapseSeq.py -s $reads $args --outname ${meta.id} --log ${meta.id}.log > ${meta.id}_command_log.txt
    ParseLog.py -l ${meta.id}.log $args2

     # Convert FASTQ to FASTA for direct use in VDJ_ANNOTATION - added by Brenda
    awk 'NR%4==1 {sub(/^@/, ">"); print} NR%4==2 {print}' ${meta.id}_collapse-unique.fastq > ${meta.id}_collapse-unique.fasta


    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        presto: \$( CollapseSeq.py --version | awk -F' '  '{print \$2}' )
    END_VERSIONS
    """
}
