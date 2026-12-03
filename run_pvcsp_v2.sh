#!/usr/bin/env bash

set -Eeuo pipefail

###############################################################################
# PvCSP Consensus Rev. 2 batch pipeline
#
# Input:
#   barcode*.fastq
#
# Output:
#   nanoplot_<barcode>/
#   porechop_output/<barcode>.trim.fastq
#   <barcode>.filter.fastq
#   <barcode>_clusterscan/
#   <barcode>_pvcsp/
#   pvcsp_cluster_sizes.tsv
#   pvcsp_check_orf.tsv
#
# Requirements:
#   /Users/viktormatl/miniforge3
#   conda environments: ngs and ngsid
#   project-local wrapper: bin/spoa
#   project-local validator: check_orf.py
###############################################################################

PROJECT_DIR="."
CONDA_ROOT="/Users/viktormatl/miniforge3"

THREADS=12
MIN_QUALITY=10
MIN_LENGTH=600
MAX_LENGTH=1300
ABUNDANCE_RATIO="0.02"
MAX_SEQS_FOR_CONSENSUS=500
MEDAKA_MODEL="r1041_e82_400bps_hac_v5.2.0"

# Set to 1 to run NanoPlot for every barcode.
RUN_NANOPLOT=1

# Set to 1 to stop if an output folder already exists.
# This prevents accidental mixing of results from different runs.
STOP_IF_OUTPUT_EXISTS=1

###############################################################################
# Helper functions
###############################################################################

die() {
    echo "ERROR: $*" >&2
    exit 1
}

log() {
    echo
    echo "============================================================"
    echo "$*"
    echo "============================================================"
}

count_fastq_reads() {
    awk 'NR % 4 == 1 {n++} END {print n + 0}' "$1"
}

check_file_nonempty() {
    local file="$1"

    if [[ ! -s "$file" ]]; then
        die "Expected non-empty file was not created: $file"
    fi
}

check_folder_not_existing() {
    local folder="$1"

    if [[ "$STOP_IF_OUTPUT_EXISTS" -eq 1 && -e "$folder" ]]; then
        die "Output already exists: $folder
Move or rename it before rerunning, or set STOP_IF_OUTPUT_EXISTS=0 in the script."
    fi
}

###############################################################################
# Initial checks
###############################################################################

cd "$PROJECT_DIR" || die "Cannot enter project directory: $PROJECT_DIR"

[[ -f "$CONDA_ROOT/etc/profile.d/conda.sh" ]] \
    || die "Conda initialization script not found."

[[ -x "$PROJECT_DIR/bin/spoa" ]] \
    || die "Missing or non-executable wrapper: $PROJECT_DIR/bin/spoa"

[[ -f "$PROJECT_DIR/check_orf.py" ]] \
    || die "Missing validator: $PROJECT_DIR/check_orf.py"

mkdir -p porechop_output

shopt -s nullglob
FASTQ_FILES=(barcode*.fastq)

if [[ "${#FASTQ_FILES[@]}" -eq 0 ]]; then
    die "No barcode*.fastq files found in $PROJECT_DIR"
fi

###############################################################################
# Phase 1: QC, adapter trimming, and filtering in ngs
###############################################################################

log "Activating ngs environment"

source "$CONDA_ROOT/etc/profile.d/conda.sh"
conda activate ngs

command -v NanoPlot >/dev/null \
    || die "NanoPlot is not available in the ngs environment."

command -v porechop_abi >/dev/null \
    || die "porechop_abi is not available in the ngs environment."

command -v chopper >/dev/null \
    || die "chopper is not available in the ngs environment."

echo "NanoPlot:      $(NanoPlot --version 2>&1 | head -n 1 || true)"
echo "Porechop_ABI:  $(porechop_abi --version 2>&1 | head -n 1 || true)"
echo "Chopper:       $(chopper --version 2>&1 | head -n 1 || true)"

for fastq in "${FASTQ_FILES[@]}"; do
    barcode="${fastq%.fastq}"

    log "QC, trimming, and filtering: $barcode"

    if [[ "$RUN_NANOPLOT" -eq 1 ]]; then
        nanoplot_dir="nanoplot_${barcode}"
        check_folder_not_existing "$nanoplot_dir"

        NanoPlot \
            --fastq "$fastq" \
            --outdir "$nanoplot_dir"
    fi

    trimmed_fastq="porechop_output/${barcode}.trim.fastq"
    filtered_fastq="${barcode}.filter.fastq"

    if [[ "$STOP_IF_OUTPUT_EXISTS" -eq 1 ]]; then
        [[ ! -e "$trimmed_fastq" ]] \
            || die "Output already exists: $trimmed_fastq"

        [[ ! -e "$filtered_fastq" ]] \
            || die "Output already exists: $filtered_fastq"
    fi

    porechop_abi \
        -i "$fastq" \
        -o "$trimmed_fastq" \
        --threads "$THREADS"

    if [[ ! -s "$trimmed_fastq" ]]; then
        echo "WARNING: no reads after adapter trimming for $barcode; skipping."
        continue
    fi

    chopper \
        -q "$MIN_QUALITY" \
        -l "$MIN_LENGTH" \
        --maxlength "$MAX_LENGTH" \
        -i "$trimmed_fastq" \
        > "$filtered_fastq"

    if [[ ! -s "$filtered_fastq" ]]; then
        echo "WARNING: no reads after quality/length filtering for $barcode; skipping."
        continue
    fi

    input_reads="$(count_fastq_reads "$fastq")"
    filtered_reads="$(count_fastq_reads "$filtered_fastq")"

    echo "Input reads:    $input_reads"
    echo "Filtered reads: $filtered_reads"
done
###############################################################################
# Phase 2: clustering scan and consensus in ngsid
###############################################################################

log "Activating ngsid environment"

conda deactivate || true
conda activate ngsid

command -v NGSpeciesID >/dev/null \
    || die "NGSpeciesID is not available in the ngsid environment."

command -v medaka >/dev/null \
    || die "Medaka is not available in the ngsid environment."

command -v spoa >/dev/null \
    || die "spoa is not available in the ngsid environment."

# Put the corrected wrapper before the real spoa binary.
export PATH="$PROJECT_DIR/bin:$PATH"

echo "NGSpeciesID:    $(NGSpeciesID --version 2>&1 | head -n 1 || true)"
echo "Medaka:         $(medaka --version 2>&1 | head -n 1 || true)"
echo "spoa selected:  $(which spoa)"
echo "Medaka model:   $MEDAKA_MODEL"
echo "Threads:        $THREADS"

[[ "$(which spoa)" == "$PROJECT_DIR/bin/spoa" ]] \
    || die "The spoa wrapper is not first on PATH."

# Check that the requested model is available.
if ! medaka tools list_models 2>/dev/null \
    | grep -Fq "$MEDAKA_MODEL"; then
    die "Medaka model not available: $MEDAKA_MODEL"
fi

# Summary headers.
printf "barcode\tfiltered_reads\tcluster_scan_dir\tconsensus_dir\n" \
    > pvcsp_run_summary.tsv

printf "barcode\tcluster_size\tcluster_id\tfiltered_reads\tfraction\n" \
    > pvcsp_cluster_sizes.tsv

FILTERED_FILES=(barcode*.filter.fastq)

for filtered_fastq in "${FILTERED_FILES[@]}"; do
    barcode="${filtered_fastq%.filter.fastq}"
    cluster_dir="${barcode}_clusterscan"
    consensus_dir="${barcode}_pvcsp"

    filtered_reads="$(count_fastq_reads "$filtered_fastq")"

    if [[ "$filtered_reads" -eq 0 ]]; then
        echo "Skipping $barcode because it has zero filtered reads."
        continue
    fi

    log "Clustering scan: $barcode"

    check_folder_not_existing "$cluster_dir"

    NGSpeciesID \
        --ont \
        --t "$THREADS" \
        --sample_size 0 \
        --fastq "$filtered_fastq" \
        --outfolder "$cluster_dir"

    cluster_table="$cluster_dir/final_clusters.tsv"

    check_file_nonempty "$cluster_table"

    echo "Cluster sizes for $barcode:"

    cut -f1 "$cluster_table" \
        | sort \
        | uniq -c \
        | sort -rn \
        | tee "${barcode}_cluster_sizes.txt"

    # Write machine-readable cluster-size information.
    cut -f1 "$cluster_table" \
        | sort \
        | uniq -c \
        | sort -rn \
        | awk -v barcode="$barcode" \
               -v total="$filtered_reads" \
               '{
                    size=$1;
                    id=$2;
                    fraction=size/total;
                    printf "%s\t%d\t%s\t%d\t%.8f\n",
                           barcode, size, id, total, fraction
                }' \
        >> pvcsp_cluster_sizes.tsv

    log "Final consensus: $barcode"

    check_folder_not_existing "$consensus_dir"

    NGSpeciesID \
        --ont \
        --t "$THREADS" \
        --consensus \
        --medaka \
        --medaka_model "$MEDAKA_MODEL" \
        --sample_size 0 \
        --abundance_ratio "$ABUNDANCE_RATIO" \
        --max_seqs_for_consensus "$MAX_SEQS_FOR_CONSENSUS" \
        --mapped_threshold 0.80 \
        --aligned_threshold 0.50 \
        --symmetric_map_align_thresholds \
        --fastq "$filtered_fastq" \
        --outfolder "$consensus_dir"

    consensus_files=(
        "$consensus_dir"/medaka_cl_id_*/consensus.fasta
    )

    if [[ "${#consensus_files[@]}" -eq 0 ]]; then
        echo "WARNING: no consensus FASTA found for $barcode."
    else
        echo "Consensus files for $barcode:"
        printf '  %s\n' "${consensus_files[@]}"
    fi

    printf "%s\t%s\t%s\t%s\n" \
        "$barcode" \
        "$filtered_reads" \
        "$cluster_dir" \
        "$consensus_dir" \
        >> pvcsp_run_summary.tsv
done

###############################################################################
# Phase 3: automated consensus validation
###############################################################################

log "Running check_orf.py"

consensus_files=(
    *_pvcsp/medaka_cl_id_*/consensus.fasta
)

if [[ "${#consensus_files[@]}" -eq 0 ]]; then
    echo "WARNING: no consensus files found; check_orf.py was not run."
else
    set +e

    python3 check_orf.py \
        "${consensus_files[@]}" \
        | tee pvcsp_check_orf.tsv

    check_orf_status="${PIPESTATUS[0]}"

    set -e

    if [[ "$check_orf_status" -ne 0 ]]; then
        echo
        echo "WARNING: at least one consensus failed check_orf.py."
        echo "Inspect pvcsp_check_orf.tsv before accepting those calls."
    fi
fi

log "Pipeline completed"

echo "Run summary:       pvcsp_run_summary.tsv"
echo "Cluster sizes:     pvcsp_cluster_sizes.tsv"
echo "check_orf results: pvcsp_check_orf.tsv"
echo
echo "Remember to inspect cluster-size pairs and borderline haplotypes."
