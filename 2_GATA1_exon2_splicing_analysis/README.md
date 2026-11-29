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

Run the script `run_pysam_psi.umi_bc.copy.py` to calculate the PSI of regions of interest.
PSI = inclusion count / (inclusion count + exclusion count) normalized by length

Usage:
```
python run_pysam_psi.umi_bc.copy.py \
       -b file.bed \
       -m metadata.tsv \
       -o output.tsv \
```
Where the metadata file is a tab-separated file with the bam files you wish to use (Similar to the fofn file):

```    
bam   sample   cluster
sample1.cls1.bam   sample1       cluster1
sample1.cls2.bam   sample1       cluster2
```

The bed file should contain the regions of interest, with the following columns:

```
chrom	start	       end	       name	       score	strand
chrX	48791090   48791329     Exon2_splicing	         -1	   +
```

The `name` column is used to identify the region in the output file.
The `score` column is not used, but it is required for compatibility. Fill in with -1 or 0.
