While splice-altering mutations could not be mapped due to splicing out of exon 2 in
mature mRNA, expression of these variants could be shown at pseudo-bulk level through cluster/celltype-
specific junction-read patterns (coverage density plots) and at single cell level by per-cell splicing
metrics (PSI) showing cells lacking GATA1 exon 2 reads. 

## Coverge density plot for visulizing the GATA1 exon2 splicing
refer ro the script **coverage_density_plot_split_by_celltype.py**

BAM files can be split by celltype and showing with celltype level coverage densityplot. for the celltype table format please refer to Celltype_example.csv


## Calculate GATA1-splicing matrices at single cell level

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



