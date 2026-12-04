#!/bin/bash
#SBATCH --job-name=CMK_umi
#SBATCH --account=pi_hmikkola
#SBATCH --time=23:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --output=/u/scratch/w/wyue/DEMO/CMK_umi_%j.out
#SBATCH --error=/u/scratch/w/wyue/DEMO/CMK_umi_%j.err
#SBATCH --export=ALL

set -euo pipefail

# --------------------------------------------------
# 1. Activate UMI-tools environment
# --------------------------------------------------

source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda activate umi_tools_env

# Prevent OpenBLAS memory allocation errors
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1

# --------------------------------------------------
# 2. Define input and output paths
# --------------------------------------------------

WORKDIR="/u/scratch/w/wyue/DEMO"
cd "$WORKDIR"

FQO="$WORKDIR/CMK_extracted/CMK_R1.fastq.gz"
FQT="$WORKDIR/CMK_extracted/CMK_R2.fastq.gz"

OUTDIR="$WORKDIR/CMK_umi_tools"
mkdir -p "$OUTDIR"

LOG="$OUTDIR/umi_tools.CMK.log"

WHITELIST="$OUTDIR/CMK.whitelist.tsv"
PLOT_PREFIX="$OUTDIR/CMK.whitelist"

R1_OUT="$OUTDIR/CMK_R1.extracted.fastq.gz"
R2_OUT="$OUTDIR/CMK_R2.extracted.fastq.gz"

# --------------------------------------------------
# 3. Check input files and UMI-tools
# --------------------------------------------------

for f in "$FQO" "$FQT"; do
    if [[ ! -s "$f" ]]; then
        echo "ERROR: Input FASTQ not found or empty: $f"
        exit 1
    fi
done

if ! command -v umi_tools >/dev/null 2>&1; then
    echo "ERROR: umi_tools is not available."
    exit 1
fi

echo "Starting UMI-tools processing"
echo "Date: $(date)"
echo "Host: $(hostname)"
echo "UMI-tools version: $(umi_tools --version)"
echo "R1 input: $FQO"
echo "R2 input: $FQT"
echo "Output directory: $OUTDIR"

date > "$LOG"

# --------------------------------------------------
# 4. Generate cell barcode whitelist
# --------------------------------------------------

echo "Step 1: Running umi_tools whitelist" | tee -a "$LOG"

umi_tools whitelist \
    --stdin="$FQO" \
    --bc-pattern=CCCCCCCCCCCCCCCCNNNNNNNNNNNN \
    --plot-prefix="$PLOT_PREFIX" \
    --subset-reads=200000000 \
    --log2stderr \
    > "$WHITELIST" 2>> "$LOG"

echo "Whitelist generation completed: $(date)" | tee -a "$LOG"

# --------------------------------------------------
# 5. Extract cell barcode and UMI
# --------------------------------------------------

echo "Step 2: Running umi_tools extract" | tee -a "$LOG"

umi_tools extract \
    --bc-pattern=CCCCCCCCCCCCCCCCNNNNNNNNNNNN \
    --stdin="$FQO" \
    --stdout="$R1_OUT" \
    --read2-in="$FQT" \
    --read2-out="$R2_OUT" \
    --whitelist="$WHITELIST" \
    >> "$LOG" 2>&1

echo "UMI extraction completed: $(date)" | tee -a "$LOG"

# --------------------------------------------------
# 6. Report output files
# --------------------------------------------------

echo "Processing completed successfully." | tee -a "$LOG"

echo "Output files:" | tee -a "$LOG"
ls -lh "$WHITELIST" "$R1_OUT" "$R2_OUT" | tee -a "$LOG"

echo "Finished at: $(date)" | tee -a "$LOG"
