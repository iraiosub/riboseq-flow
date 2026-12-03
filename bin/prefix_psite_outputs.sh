#!/usr/bin/env bash
# Name task outputs before Nextflow collects them, including in task file browsers.
set -euo pipefail

# riboWaltz stores the sample in the parent directory and names plots by length.
for plot in offset_plot/*/*.pdf; do
    [[ -f "$plot" ]] || continue
    filename=${plot##*/}
    [[ "$filename" =~ ^[0-9]+\.pdf$ ]] || continue
    directory=${plot%/*}
    sample=${directory##*/}
    mv -- "$plot" "$directory/$sample.$filename"
done

# These outputs describe the whole task, which has one sample in per-sample mode.
if [[ $# -gt 0 ]]; then
    sample=$1
    for output in psite_runtime.txt psite_filter_status.tsv psite_offset.tsv.gz \
        codon_coverage_rpf.tsv.gz codon_coverage_psite.tsv.gz \
        cds_coverage_psite.tsv.gz cds_*nt_coverage_psite.tsv.gz \
        ribowaltz_qc/{length_distribution,psite_region,frames,frames_stratified}.pdf; do
        [[ -f "$output" ]] || continue
        directory=$(dirname -- "$output")
        filename=${output##*/}
        mv -- "$output" "$directory/$sample.$filename"
    done
fi
