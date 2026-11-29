def asString (args) {
    def s = ""
    def value = ""
    if (args.size()>0) {
        if (args[0] != 'none') {
            for (param in args.keySet().sort()){
                value = args[param].toString()
                if (!value.isNumber()) {
                    value = "'"+value+"'"
                }
                s = s + ",'"+param+"'="+value
            }
        }
    }
    return s
}

process FIND_THRESHOLD {
    tag "all_reps"

    label 'process_long_parallelized'
    label 'immcantation'
    label 'immcantation_container'

    if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
        error "nf-core/airrflow currently does not support Conda. Please use a container profile instead."
    }
    container "docker.io/immcantation/airrflow:5.0.0"

    input:
    path tab
    path logo
    path tabs_samplesheet

    output:
    path("*_command_log.txt"), emit: logs
    path "*_R_tuning.png", optional: true
    path "all_reps_dist_report/tables/*_threshold-summary.tsv", emit: threshold_summary, optional: true
    path "all_reps_dist_report/tables/*_threshold-mean.tsv", emit: mean_threshold, optional: true
    path "versions.yml", emit: versions

    script:
    def files_r = tab.collect { "\"${it}\"" }.join(", ")
    """
    cat > find_threshold_custom.R << 'RSCRIPT_EOF'
library(airr)
library(alakazam)
library(dplyr)
library(shazam)

files <- c(${files_r})
all_thresholds <- list()

for (f in files) {
    sample_name <- sub("_merged.tsv\$", "", basename(f))
    message("Processing sample: ", sample_name)

    db <- read_rearrangement(f)
    if (nrow(db) == 0) next

    top_10_sizes <- db %>%
        group_by(junction_length) %>%
        do(alakazam::groupGenes(., first = TRUE)) %>%
        mutate(GROUP_ID = paste(junction_length, vj_group, sep = "_")) %>%
        ungroup() %>%
        group_by(GROUP_ID) %>%
        distinct(junction) %>%
        summarize(SIZE = n()) %>%
        arrange(desc(SIZE)) %>%
        select(SIZE) %>%
        top_n(10)

    ssample <- round(median(top_10_sizes\$SIZE), digits = -3)
    if (is.na(ssample) || ssample < 1000) ssample <- 1000
    message("  ssample: ", ssample)

    dist_ham <- distToNearest(db,
        sequenceColumn = "junction", vCallColumn = "v_call",
        jCallColumn = "j_call", model = "ham", normalize = "len",
        nproc = ${task.cpus}, subsample = ssample)

    output    <- findThreshold(dist_ham\$dist_nearest, method = "density")
    threshold <- output@threshold
    message("  threshold: ", threshold)

    png(file = paste0(sample_name, "_R_tuning.png"))
    plot(output, title = sample_name)
    dev.off()

    all_thresholds[[sample_name]] <- data.frame(
        sample = sample_name, ssample = ssample, threshold = threshold)
}

if (length(all_thresholds) == 0) stop("No samples processed")
summary_df <- do.call(rbind, all_thresholds)

dir.create("all_reps_dist_report/tables", recursive = TRUE, showWarnings = FALSE)

write.table(summary_df,
    "all_reps_dist_report/tables/all_reps_threshold-summary.tsv",
    sep = "\t", quote = FALSE, row.names = FALSE)
write.table(mean(summary_df\$threshold, na.rm = TRUE),
    "all_reps_dist_report/tables/all_reps_threshold-mean.tsv",
    sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)    
RSCRIPT_EOF

    Rscript find_threshold_custom.R 2>&1 | tee all_reps_threshold_command_log.txt

    echo "${task.process}": > versions.yml
    Rscript -e "cat(paste0('  shazam: ',packageVersion('shazam'),'\n'))" >> versions.yml
    """
}

// write.table(data.frame(mean_threshold = mean(summary_df\$threshold, na.rm = TRUE)),
//     "all_reps_dist_report/tables/all_reps_threshold-mean.tsv",
//     sep = "\t", quote = FALSE, row.names = FALSE)
// def asString (args) {
//     def s = ""
//     def value = ""
//     if (args.size()>0) {
//         if (args[0] != 'none') {
//             for (param in args.keySet().sort()){
//                 value = args[param].toString()
//                 if (!value.isNumber()) {
//                     value = "'"+value+"'"
//                 }
//                 s = s + ",'"+param+"'="+value
//             }
//         }
//     }
//     return s
// }

// process FIND_THRESHOLD {
//     tag "all_reps"

//     label 'process_long_parallelized'
//     label 'immcantation'
//     label 'immcantation_container'

//     if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
//         error "nf-core/airrflow currently does not support Conda. Please use a container profile instead."
//     }
//     container "docker.io/immcantation/airrflow:5.0.0"


//     input:
//     path tab // sequence tsv in AIRR format
//     path logo
//     path tabs_samplesheet

//     output:
//     path("*_command_log.txt"), emit: logs //process logs
//     path "*_report"
//     path "all_reps_dist_report/tables/*_threshold-summary.tsv", emit: threshold_summary, optional:true
//     path "all_reps_dist_report/tables/*_threshold-mean.tsv", emit: mean_threshold
//     path "versions.yml", emit: versions

//     script:
//     def args = task.ext.args ? asString(task.ext.args) : ''
//     """
//     cat > find_threshold_custom.R << 'EOF'
//     library(airr)
//     library(alakazam)
//     library(dplyr)
//     library(enchantr)

//     db <- read_rearrangement(c(${tab.collect { "\"${it}\"" }.join(", ")}))

//     top_10_sizes <- db %>%
//         group_by(junction_length) %>%
//         do(alakazam::groupGenes(., first = TRUE)) %>%
//         mutate(GROUP_ID = paste(junction_length, vj_group, sep = "_")) %>%
//         ungroup() %>%
//         group_by(GROUP_ID) %>%
//         distinct(junction) %>%
//         summarize(SIZE = n()) %>%
//         arrange(desc(SIZE)) %>%
//         select(SIZE) %>%
//         top_n(10)

//     ssample <- round(median(top_10_sizes\$SIZE), digits = -3)

//     message("Subsample value for this sample: ", ssample)

//     enchantr::enchantr_report(
//         'find_threshold',
//         report_params = list(
//             'input' = '${tabs_samplesheet}',
//             'cloneby' = '${params.cloneby}',
//             'crossby' = '${params.crossby}',
//             'singlecell' = '${params.singlecell}',
//             'outdir' = getwd(),
//             'nproc' = ${task.cpus},
//             'outname' = 'all_reps',
//             'log' = 'all_reps_threshold_command_log',
//             'logo' = '${logo}',
//             'subsample' = ssample ${args}
//         )
//     )
// EOF

//     Rscript find_threshold_custom.R

//     cp -r enchantr all_reps_dist_report && rm -rf enchantr

//     echo "${task.process}": > versions.yml
//     Rscript -e "cat(paste0('  enchantr: ',packageVersion('enchantr'),'\n'))" >> versions.yml
//     """
// }

// def asString (args) {
//     def s = ""
//     def value = ""
//     if (args.size()>0) {
//         if (args[0] != 'none') {
//             for (param in args.keySet().sort()){
//                 value = args[param].toString()
//                 if (!value.isNumber()) {
//                     value = "'"+value+"'"
//                 }
//                 s = s + ",'"+param+"'="+value
//             }
//         }
//     }
//     return s
// }

// process FIND_THRESHOLD {
//     tag "all_reps"

//     label 'process_long_parallelized'
//     label 'immcantation'
//     label 'immcantation_container'

//     if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
//         error "nf-core/airrflow currently does not support Conda. Please use a container profile instead."
//     }
//     container "docker.io/immcantation/airrflow:5.0.0"


//     input:
//     path tab // sequence tsv in AIRR format
//     path logo
//     path tabs_samplesheet

//     output:
//     // tuple val(meta), path("*threshold-pass.tsv"), emit: tab // sequence tsv in AIRR format
//     path("*_command_log.txt"), emit: logs //process logs
//     path "*_report"
//     path "all_reps_dist_report/tables/*_threshold-summary.tsv", emit: threshold_summary, optional:true
//     path "all_reps_dist_report/tables/*_threshold-mean.tsv", emit: mean_threshold
//     path "versions.yml", emit: versions

//     script:
//     def args = task.ext.args ? asString(task.ext.args) : ''
//     """
//     Rscript -e "enchantr::enchantr_report('find_threshold', \\
//         report_params=list('input'='${tabs_samplesheet}',\\
//             'cloneby'='${params.cloneby}',\\
//             'crossby'='${params.crossby}',\\
//             'singlecell'='${params.singlecell}',\\
//             'outdir'=getwd(),\\
//             'nproc'=${task.cpus},\\
//             'outname'='all_reps',\\
//             'log'='all_reps_threshold_command_log',\\
//             'logo'='${logo}' ${args}))"

//     cp -r enchantr all_reps_dist_report && rm -rf enchantr

//     echo "${task.process}": > versions.yml
//     Rscript -e "cat(paste0('  enchantr: ',packageVersion('enchantr'),'\n'))" >> versions.yml
//     """
// }
