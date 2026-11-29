#!/usr/bin/bash
#SBATCH -J airr
#SBATCH -p highmem
#SBATCH -N 1                    
#SBATCH --ntasks=1               
#SBATCH --cpus-per-task=1       
#SBATCH --mem=32G    
#SBATCH -o airrflow_%j.out
#SBATCH -e airrflow_%j.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=bkamau@kemri-wellcome.org


nextflow run main.nf -profile apptainer --mode fastq --input ../samplesheet.tsv --library_generation_method specific_pcr_umi \
--cprimers ../NR_CHPrimers.fasta --vprimers ../NR_VHPrimers.fasta --cprimer_position R2 --cprimer_start 0 --umi_length 22 \
--umi_position R2 --outdir ../results2/  --save_databases true -resume