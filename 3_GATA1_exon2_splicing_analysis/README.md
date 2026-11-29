# GATA1 Exon 2 Splicing Analysis (Pseudo-Bulk & Single-Cell)

While splice-altering *GATA1* mutations cannot be directly mapped from standard cDNA reads due to the skipping of **exon 2** in mature mRNA, the expression of these variants can be characterized at two complementary resolutions:
1. **Pseudo-bulk level:** Cluster- or cell-type-specific junction-read patterns visualized via coverage density plots.
2. **Single-cell level:** Per-cell Percent Spliced-In (**PSI**) metrics identifying individual cells lacking *GATA1* exon 2 reads.

---

## 1. Coverage Density Plot for Visualizing *GATA1* Exon 2 Splicing

Please refer to the script **[`coverage_density_plot_split_by_celltype.py`](./coverage_density_plot_split_by_celltype.py)** to generate pseudo-bulk coverage tracks.

This script splits aligned BAM files by cell type (or cluster) and generates cell-type-resolved coverage density plots across the *GATA1* locus. For the required cell-type annotation format, please refer to **[`Celltype_example.csv`](./Celltype_example.csv)**.

---

## 2. Calculate *GATA1* Splicing Metrics (PSI) at the Single-Cell Level

Run **[`run_pysam_psi.umi_bc.copy.py`](./run_pysam_psi.umi_bc.copy.py)** to compute per-cell PSI values across genomic regions of interest:

$$\text{PSI} = \frac{\text{Inclusion count (length-normalized)}}{\text{Inclusion count (length-normalized)} + \text{Exclusion count (length-normalized)}}$$

### Input Arguments & Files

* **`-b / --bed` (`file.bed`)**: A standard 6-column tab-separated BED file defining the target genomic regions of interest:
  ```tsv
  chrom	start	end	name	score	strand
  chrX	48791090	48791329	Exon2_splicing	-1	+
