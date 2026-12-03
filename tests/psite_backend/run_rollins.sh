#!/usr/bin/env bash
# Submit with: sbatch tests/psite_backend/run_rollins.sh
# Runs the full pipeline on the original Rollins samplesheet, in a new directory.
#SBATCH --job-name=riboseq-python-qc
#SBATCH --time=24:00:00
#SBATCH --mem-per-cpu=4G
#SBATCH --partition=ncpu

set -euo pipefail
module purge
module load Nextflow/24.10.2
module load Singularity/3.11.3
module load Graphviz/2.47.2-GCCcore-10.3.0

export NXF_SINGULARITY_CACHEDIR=/nemo/lab/ulej/home/shared/singularity
export NXF_HOME=/nemo/lab/ulej/home/users/luscomben/users/iosubi/.nextflow

# Set PSITE_REPO when submitting: Slurm copies this script to its spool directory.
: "${PSITE_REPO:?Set PSITE_REPO to the checkout containing this script}"
PSITE_RUN_DIR=${PSITE_RUN_DIR:-/camp/lab/ulej/home/shared/oscar_ira_riboloco/rollins_et_al_2026/python-ribowaltz-e2e-20261203}
PSITE_INPUT=${PSITE_INPUT:-/camp/lab/ulej/home/shared/oscar_ira_riboloco/riboloco-public-riboseq/rollins_et_al_2026/samplesheet.csv}
mkdir -p "$PSITE_RUN_DIR"
cd "$PSITE_RUN_DIR"

# Pass the index as a top-level parameter so included subworkflows see it too.
reference_args=()
if [[ -n ${PSITE_STAR_INDEX:-} ]]; then
    reference_args+=(--star_index "$PSITE_STAR_INDEX")
fi

# Report a failed run if any stage fails, allowing other active tasks to finish.
# Optional existing references avoid
# rebuilding the same genome index; all read-processing stages still execute.
cat > e2e.config <<'CONFIG'
process.errorStrategy = 'finish'
if (System.getenv('PSITE_FASTA')) {
    params.genomes.GRCh38.fasta = System.getenv('PSITE_FASTA')
}
if (System.getenv('PSITE_GTF')) {
    params.genomes.GRCh38.gtf = System.getenv('PSITE_GTF')
}
CONFIG

git -C "$PSITE_REPO" rev-parse HEAD > tested_commit.txt
nextflow run "$PSITE_REPO/main.nf" -profile singularity,crick -c e2e.config "${reference_args[@]}" \
    --input "$PSITE_INPUT" \
    --skip_umi_extract --cut_end 7 --adapter_threeprime 'A{10}' \
    --minimum_quality 20 --minimum_length 18 --strandedness forward \
    --expected_length '18:35' --periodicity_threshold 45 --org GRCh38 \
    --outdir "$PSITE_RUN_DIR/results" \
    --ribowaltz_implementation python \
    --genomic_psite_coverage --psite_per_sample --psite_transcripts all_cds \
    -ansi-log false -resume
