#!/bin/bash
#SBATCH --job-name=CMK_STAR_2pass
#SBATCH --account=pi_hmikkola
#SBATCH --time=12:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --output=/u/scratch/w/wyue/DEMO/log/CMK_STAR_%j.out
#SBATCH --error=/u/scratch/w/wyue/DEMO/log/CMK_STAR_%j.err
#SBATCH --export=ALL

set -euo pipefail

# --------------------------------------------------
# 1. Load modules
# --------------------------------------------------

. /u/local/Modules/default/init/modules.sh

module load star
module load samtools

# --------------------------------------------------
# 2. Define paths
# --------------------------------------------------

WORKDIR="/u/scratch/w/wyue/DEMO"

# Extracted R2 FASTQ (CB and UMI are already in read names)
FQ="${WORKDIR}/CMK_umi_tools/CMK_R2.extracted.fastq.gz"

# STAR genome index
INDEX="/u/home/w/wyue/GRCh38_STAR_index"

# GTF annotation
GTF="/u/home/w/wyue/gencode.v32.annotation.gtf"

# Output directory
OUTDIR="${WORKDIR}/CMK_STAR_two_pass"
mkdir -p "$OUTDIR"

# Output prefix
PREFIX="${OUTDIR}/CMK"

# Filtered splice junction file
FILTERED_SJ="${OUTDIR}/CMK.filtered.SJ.out.tab"

# Final BAM
FINAL_BAM="${OUTDIR}/CMK.2passAligned.out.sorted.bam"

# --------------------------------------------------
# 3. Check input files and software
# --------------------------------------------------

if [[ ! -s "$FQ" ]]; then
    echo "ERROR: FASTQ file not found: $FQ"
    exit 1
fi

if [[ ! -d "$INDEX" ]]; then
    echo "ERROR: STAR index not found: $INDEX"
    exit 1
fi

if [[ ! -s "$GTF" ]]; then
    echo "ERROR: GTF file not found: $GTF"
    exit 1
fi

command -v STAR >/dev/null 2>&1 || {
    echo "ERROR: STAR is not available."
    exit 1
}

command -v samtools >/dev/null 2>&1 || {
    echo "ERROR: samtools is not available."
    exit 1
}

echo "=========================================="
echo "CMK STAR two-pass alignment"
echo "Date: $(date)"
echo "Host: $(hostname)"
echo "STAR version:"
STAR --version
echo "Samtools version:"
samtools --version | head -n 1
echo "Input FASTQ: $FQ"
echo "STAR index: $INDEX"
echo "GTF: $GTF"
echo "Output directory: $OUTDIR"
echo "=========================================="

# --------------------------------------------------
# 4. First-pass STAR alignment
# --------------------------------------------------

echo "Starting first-pass STAR alignment..."
date

STAR \
    --runThreadN 8 \
    --genomeDir "$INDEX" \
    --readFilesIn "$FQ" \
    --readFilesCommand zcat \
    --outFilterMismatchNmax 3 \
    --outFilterType BySJout \
    --outFilterMultimapNmax 3 \
    --outFilterMismatchNoverReadLmax 0.05 \
    --alignSJoverhangMin 8 \
    --alignSJDBoverhangMin 8 \
    --alignIntronMin 50 \
    --alignIntronMax 100000 \
    --alignEndsType EndToEnd \
    --outFileNamePrefix "${PREFIX}.pass1." \
    --outSAMattributes All \
    --outSAMtype BAM Unsorted \
    --outSAMattrRGline ID:CMK

echo "First-pass alignment completed."
date

# --------------------------------------------------
# 5. Filter splice junctions
# --------------------------------------------------

echo "Filtering splice junctions..."

SJ_FILE="${PREFIX}.pass1.SJ.out.tab"

if [[ ! -s "$SJ_FILE" ]]; then
    echo "ERROR: First-pass SJ.out.tab not found: $SJ_FILE"
    exit 1
fi

awk '$5 >= 1 && $5 <= 3 && $7 >= 3 {print}' \
    "$SJ_FILE" > "$FILTERED_SJ"

echo "Filtered splice junctions:"
wc -l "$FILTERED_SJ"

# --------------------------------------------------
# 6. Second-pass STAR alignment
# --------------------------------------------------

echo "Starting second-pass STAR alignment..."
date

STAR \
    --runThreadN 8 \
    --genomeDir "$INDEX" \
    --readFilesIn "$FQ" \
    --readFilesCommand zcat \
    --outFilterMismatchNmax 3 \
    --outFilterType BySJout \
    --outFilterMultimapNmax 3 \
    --outFilterMismatchNoverReadLmax 0.05 \
    --alignSJoverhangMin 8 \
    --alignSJDBoverhangMin 8 \
    --alignIntronMin 20 \
    --alignIntronMax 500000 \
    --sjdbFileChrStartEnd "$FILTERED_SJ" \
    --sjdbGTFfile "$GTF" \
    --outFileNamePrefix "${PREFIX}.2pass" \
    --outSAMattributes All \
    --outSAMtype BAM Unsorted \
    --outSAMattrRGline ID:CMK

echo "Second-pass alignment completed."
date

# --------------------------------------------------
# 7. Sort and index BAM
# --------------------------------------------------

echo "Sorting BAM..."

UNSORTED_BAM="${PREFIX}.2passAligned.out.bam"

if [[ ! -s "$UNSORTED_BAM" ]]; then
    echo "ERROR: Second-pass BAM not found: $UNSORTED_BAM"
    exit 1
fi

samtools sort \
    --threads 4 \
    "$UNSORTED_BAM" \
    -o "$FINAL_BAM"

echo "Indexing BAM..."

samtools index "$FINAL_BAM"

# --------------------------------------------------
# 8. Final report
# --------------------------------------------------

echo "=========================================="
echo "STAR two-pass analysis completed!"
echo "Date: $(date)"
echo "Final BAM:"
ls -lh "$FINAL_BAM"
echo "BAM index:"
ls -lh "${FINAL_BAM}.bai"

echo "BAM statistics:"
samtools flagstat "$FINAL_BAM"

echo "=========================================="
