#!/bin/bash
#SBATCH --job-name=PRScs
#SBATCH --output=logs/PRScs.%j.log
#SBATCH --clusters=serial
#SBATCH --partition=serial_std
#SBATCH --time=16:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G

################################################
# Define sample sheet, config file and snakemake files to use 
################################################

SAMPLESHEET="csv/gwas_list.csv" #updated with your paths
CONFIGFILE="config/config_cohort.yaml" #updated with your paths

SNAKEFILE="workflow/snakemake_111226.smk" #keep

if [[ ! -f "$SAMPLESHEET" ]]; then
  echo "ERROR: Samplesheet does not exist: $SAMPLESHEET"
  exit 1
fi

echo "$SAMPLESHEET"
echo "$SNAKEFILE"
echo "$CONFIGFILE"

module load miniforge3
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate snakemake7

snakemake \
  -s "$SNAKEFILE" \
  --configfile "$CONFIGFILE" \
  --config "samplesheet=$SAMPLESHEET" \
  --use-conda \
  --conda-frontend conda \
  --latency-wait 60 \
  --cores "$SLURM_CPUS_PER_TASK" \
  --keep-incomplete \
  --printshellcmds \
  --rerun-incomplete
