
import os
import re
import pysam
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from matplotlib.ticker import MaxNLocator, ScalarFormatter


# ============================================================
# 1. Input files
# ============================================================

bam_files = {
    "MLDS65_d0": "/Volumes/Yue_4/data_backup/cellranger/S-26-1837/outs/possorted_genome_bam.bam"
}


# ============================================================
# 2. Sample display names
# ============================================================

sample_display_names = {
     "MLDS65_d0": "MLDS65_d0"
}


# ============================================================
# 3. Annotation and output
# ============================================================

annotation_file = "/Users/yue/MLDS65d0_celltype_11162026.csv"

gtf_file = "/Users/yue/gencode.v32.annotation.gtf"

output_dir = "/Users/yue/GATA1_bridge_mainblast_coverage_11162026"

os.makedirs(output_dir, exist_ok=True)


# ============================================================
# 4. Plot settings
# ============================================================

celltypes_to_plot = [
    "bridge",
    "main_blast",
    "aberrant erythroid",
    "other"
]

celltype_colors = {
    "bridge": "#005A8D",
    "main_blast": "#A83232",
    "aberrant erythroid": "#D77FBF",
    "other": "#8E8E8E"
}


# Original plotting style
FIGSIZE = (8, 6)

FONT = "Arial"

FILL_ALPHA = 1.0

LINE_WIDTH = 0.8

AXIS_FONT_SIZE = 30

TICK_FONT_SIZE = 30

PANEL_TITLE_SIZE = 25

FIGURE_TITLE_SIZE = 30


# ============================================================
# 5. Read annotation
# ============================================================

ann = pd.read_csv(
    annotation_file,
    index_col=0
)

print("Annotation shape:", ann.shape)
print("Annotation columns:", ann.columns.tolist())


# Identify cell type column
possible_celltype_cols = [
    "celltype",
    "celltype_assignment",
    "celltype_11052026"
]

celltype_col = None

for col in possible_celltype_cols:

    if col in ann.columns:

        celltype_col = col
        break

if celltype_col is None:

    raise ValueError(
        "Cannot find cell type column.\n"
        f"Available columns: {ann.columns.tolist()}"
    )

print("Using cell type column:", celltype_col)


# ============================================================
# 6. Extract GATA1 genomic coordinates from GTF
# ============================================================

gata1_info = None

with open(gtf_file, "r") as f:

    for line in f:

        if line.startswith("#"):
            continue

        fields = line.strip().split("\t")

        if len(fields) < 9:
            continue

        chrom = fields[0]
        feature = fields[2]

        start = int(fields[3])
        end = int(fields[4])

        attributes = fields[8]

        if feature != "gene":
            continue

        if re.search(r'gene_name "GATA1"', attributes):

            gata1_info = {
                "chrom": chrom,
                "start": start,
                "end": end
            }

            break


if gata1_info is None:

    raise ValueError("GATA1 was not found in the GTF file.")


chrom = gata1_info["chrom"]

gene_start = gata1_info["start"]

gene_end = gata1_info["end"]

print("\nGATA1 genomic coordinates:")
print(gata1_info)


# ============================================================
# 7. Extract barcode from annotation cell names
# ============================================================

def extract_annotation_barcode(cell_name, sample_name):

    cell_name = str(cell_name)

    prefix = sample_name + "_"

    if cell_name.startswith(prefix):

        barcode = cell_name[len(prefix):]

    else:

        barcode = cell_name

    # Remove possible 10x suffix, e.g. -1
    barcode = barcode.split("-")[0]

    return barcode


# ============================================================
# 8. Extract barcode from BAM reads
# ============================================================

def extract_bam_barcode(read):

    # First choice:
    # Cell Ranger BAM uses CB tag for corrected cell barcode

    if read.has_tag("CB"):

        barcode = read.get_tag("CB")

        return barcode.split("-")[0]

    # Fallback:
    # Original read name format:
    # something_BARCODE_UMI

    parts = read.query_name.rsplit("_", 2)

    if len(parts) == 3:

        return parts[-2].split("-")[0]

    return None


# ============================================================
# 9. Get sample-specific annotation barcodes
# ============================================================

def get_sample_cell_barcodes(ann, sample_name):

    result = {}

    sample_prefix = sample_name + "_"

    sample_mask = (
        ann.index.astype(str).str.startswith(sample_prefix)
    )

    sample_ann = ann.loc[sample_mask].copy()

    print(
        f"\n{sample_name}: "
        f"{len(sample_ann):,} annotated cells"
    )

    for celltype in celltypes_to_plot:

        cell_mask = (
            sample_ann[celltype_col].astype(str) == celltype
        )

        cells = sample_ann.loc[cell_mask].index.astype(str)

        barcodes = {
            extract_annotation_barcode(cell, sample_name)
            for cell in cells
        }

        result[celltype] = barcodes

        print(
            f"  {celltype}: {len(barcodes):,} annotation barcodes"
        )

    return result


# ============================================================
# 10. Calculate raw per-base coverage
# ============================================================

def calculate_raw_coverage(
    bam_path,
    sample_name,
    sample_barcodes
):

    print("\nProcessing:", sample_name)
    print("BAM:", bam_path)

    if not os.path.exists(bam_path):

        raise FileNotFoundError(
            f"BAM file not found: {bam_path}"
        )

    bam = pysam.AlignmentFile(
        bam_path,
        "rb"
    )

    if not bam.has_index():

        bam.close()

        raise ValueError(
            f"BAM index is missing for {sample_name}. "
            "Please run samtools index on this BAM."
        )

    # GTF coordinates are 1-based.
    # BAM coordinates are 0-based, half-open.

    positions = np.arange(
        gene_start,
        gene_end + 1
    )

    coverage = {

        celltype: np.zeros(
            len(positions),
            dtype=np.int64
        )

        for celltype in celltypes_to_plot
    }

    matched_barcodes = {

        celltype: set()

        for celltype in celltypes_to_plot
    }

    matched_reads = {

        celltype: 0

        for celltype in celltypes_to_plot
    }

    all_target_barcodes = set()

    for celltype in celltypes_to_plot:

        all_target_barcodes.update(
            sample_barcodes[celltype]
        )

    # Fetch reads overlapping GATA1
    for read in bam.fetch(
        chrom,
        gene_start - 1,
        gene_end
    ):

        if read.is_unmapped:
            continue

        if read.is_secondary or read.is_supplementary:
            continue

        barcode = extract_bam_barcode(read)

        if barcode is None:
            continue

        if barcode not in all_target_barcodes:
            continue

        # Assign cell type
        celltype = None

        for ct in celltypes_to_plot:

            if barcode in sample_barcodes[ct]:

                celltype = ct
                break

        if celltype is None:
            continue

        matched_reads[celltype] += 1

        matched_barcodes[celltype].add(barcode)

        # Count coverage for aligned blocks
        # This avoids counting intronic gaps between blocks.

        for block_start, block_end in read.get_blocks():

            block_start = max(
                block_start,
                gene_start - 1
            )

            block_end = min(
                block_end,
                gene_end
            )

            if block_start >= block_end:
                continue

            start_idx = block_start - (gene_start - 1)

            end_idx = block_end - (gene_start - 1)

            coverage[celltype][start_idx:end_idx] += 1

    bam.close()

    # Print matching statistics
    print(f"\n{sample_name} matching summary:")

    for celltype in celltypes_to_plot:

        print(
            f"{celltype}: "
            f"matched reads = {matched_reads[celltype]:,}; "
            f"matched barcodes = {len(matched_barcodes[celltype]):,}"
        )

    return {

        "positions": positions,

        "coverage": coverage,

        "matched_reads": matched_reads,

        "matched_barcodes": matched_barcodes

    }


# ============================================================
# 11. Plot one sample using the original style
# ============================================================

def plot_sample(
    sample_name,
    display_name,
    result
):

    positions = result["positions"]

    coverage = result["coverage"]

    # Two versions:
    # 1. with_title
    # 2. no_title

    for show_title in [True, False]:

        plt.rcParams["font.family"] = FONT

        fig, axes = plt.subplots(
            nrows=4,
            ncols=1,
            figsize= (8, 12),
            sharex=True
        )

        for ax, celltype in zip(
            axes,
            celltypes_to_plot
        ):

            y = coverage[celltype]

            # Original solid filled coverage style
            ax.fill_between(
                positions,
                y,
                color=celltype_colors[celltype],
                alpha=FILL_ALPHA,
                linewidth=0
            )

            ax.plot(
                positions,
                y,
                color=celltype_colors[celltype],
                linewidth=LINE_WIDTH
            )

            # Axis labels
            ax.set_ylabel(
                ""
            )

            # Original panel titles and matching statistics
            if show_title:

                n_reads = result["matched_reads"][celltype]

                n_barcodes = len(
                    result["matched_barcodes"][celltype]
                )

                panel_title = (
                    f"{celltype}\n"
                    f"Matched reads: {n_reads:,} | "
                    f"Matched barcodes: {n_barcodes:,}"
                )

                ax.set_title(
                    panel_title,
                    fontsize=PANEL_TITLE_SIZE,
                    loc="center"
                )

            # No panel title or matching statistics
            else:

                ax.set_title("")

            # No grid lines
            ax.grid(False)

            # Original axis appearance
            ax.spines["top"].set_visible(False)

            ax.spines["right"].set_visible(False)

            # Original tick settings
            ax.tick_params(
                axis="both",
                which="major",
                labelsize=TICK_FONT_SIZE
            )

            ax.yaxis.set_major_locator(
                MaxNLocator(nbins=3)
            )

            ax.xaxis.set_major_locator(
                MaxNLocator(nbins=5)
            )

            # Scientific notation on x-axis
            formatter = ScalarFormatter(useMathText=True)

            formatter.set_scientific(True)

            formatter.set_powerlimits((0, 0))

            ax.xaxis.set_major_formatter(formatter)

            # Start y-axis at zero; no sample-specific upper limit
            ax.set_ylim(bottom=0)

            ax.set_xlim(
                gene_start,
                gene_end
            )

        # X-axis label
        axes[-1].set_xlabel(
            "Genomic position",
            fontsize=AXIS_FONT_SIZE
        )

        # Figure title
        if show_title:

            fig.suptitle(
                f"GATA1 raw read coverage — {display_name}",
                fontsize=FIGURE_TITLE_SIZE,
                y=0.99
            )

            version = "with_title"

        else:

            # Completely clean version:
            # no figure title
            # no panel titles
            # no matched reads
            # no matched barcodes

            version = "no_title"

        plt.tight_layout()

        # Save PNG and PDF
        output_prefix = os.path.join(
            output_dir,
            f"{display_name}_GATA1_bridge_mainblast_raw_coverage_{version}"
        )

        fig.savefig(
            output_prefix + ".png",
            dpi=300,
            bbox_inches="tight"
        )

        fig.savefig(
            output_prefix + ".pdf",
            bbox_inches="tight"
        )

        plt.close(fig)

        print("Saved:", output_prefix + ".png")

        print("Saved:", output_prefix + ".pdf")


# ============================================================
# 12. Process all samples
# ============================================================

summary_rows = []

for sample_name, bam_path in bam_files.items():

    display_name = sample_display_names[sample_name]

    print("\n" + "=" * 70)

    print(
        f"Starting {sample_name} "
        f"({display_name})"
    )

    print("=" * 70)

    # Get annotation barcodes
    sample_barcodes = get_sample_cell_barcodes(
        ann,
        sample_name
    )

    # Calculate coverage
    result = calculate_raw_coverage(
        bam_path,
        sample_name,
        sample_barcodes
    )

    # Generate two versions
    plot_sample(
        sample_name,
        display_name,
        result
    )

    # Collect summary
    for celltype in celltypes_to_plot:

        summary_rows.append({

            "sample": sample_name,

            "display_name": display_name,

            "celltype": celltype,

            "annotation_barcodes": len(
                sample_barcodes[celltype]
            ),

            "matched_barcodes": len(
                result["matched_barcodes"][celltype]
            ),

            "matched_reads": result["matched_reads"][celltype]

        })


# ============================================================
# 13. Save summary CSV
# ============================================================

summary_df = pd.DataFrame(summary_rows)

summary_file = os.path.join(
    output_dir,
    "GATA1_bridge_mainblast_coverage_summary.csv"
)

summary_df.to_csv(
    summary_file,
    index=False
)


# ============================================================
# 14. Finished
# ============================================================

print("\n" + "=" * 70)

print("All samples completed!")

print("Output directory:", output_dir)

print("Summary file:", summary_file)

print("=" * 70)
