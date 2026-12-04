# Demo: Mutation Tracking Workflow Using the CMK Cell Line

To protect patient privacy, we use single-cell sequencing data from the **CMK cell line** to demonstrate our mutation tracking workflow. All demo datasets—including raw FASTQ files, aligned BAM files, and the processed Seurat object—are publicly available via Box: **[Download CMK Demo Data](https://ucla.box.com/s/xlnmqjm2f1zke7s0mamrt3zwt1j436nl)**.

### Workflow Overview
1. **UMI Extraction and 2-Pass STAR Alignment**
2. **Barcode-Level Variant Calling**
3. **Results Integration and Visualization**

---

## 1. UMI Extraction and 2-Pass STAR Alignment

Please refer **CMK_UMI_tool_whitelist.slurm** and **CMK_STAR_two_pass.slurm**.

Upon completing the alignment, you will obtain the indexed alignment file (`CMK.2passAligned.out.sorted.bam`). If you wish to skip the alignment step, you can download this pre-computed BAM file directly from the **[CMK Demo Data folder](https://ucla.box.com/s/xlnmqjm2f1zke7s0mamrt3zwt1j436nl)**.

---

## 2. Variant Calling

### Inspecting the Target Mutation in IGV
Before running the **run_pysam_varcall_umi_bc.py**, we recommend visually inspecting the target mutation site in the **Integrative Genomics Viewer (IGV)** to verify its exact alignment representation:

* **Target Mutation:** The CMK cell line harbors a known *GATA1* mutation: **`GATA1:c.5_7delinsC`** (Kunishima et al., *Br J Haematol*, 2003; PMID: [12580977](https://pubmed.ncbi.nlm.nih.gov/12580977/)).
* **Genomic Coordinates:** Using the [GeneBe HGVS conversion tool](https://genebe.net/tools/hgvs), this transcript variant converts to **`chrX:48791114 AGT>C`** (GRCh38).
* **IGV Representation:** In the aligned reads, this complex indel appears as a **2-bp deletion at `chrX:48791112`** accompanied by a **point mutation at `chrX:48791116`**, as shown below:

<img width="1318" height="669" alt="mutation_insepection_3" src="https://github.com/user-attachments/assets/c0aeb618-a4a0-4872-b84f-a7b36f9efb47" />


### Running Variant Calling
For the script, please refer to **run_pysam_varcall_umi_bc.py**. 
For the input files, please refer to **CMK_metada.tsv** and **CMK_GATA1_variants.csv**.
The resulting *GATA1* mutation tracking output for the CMK dataset is provided in `variants.table.out`.

---

## 3. Results Integration and Visualization

To integrate the called mutation profiles with single-cell transcriptomic states and generate downstream visualizations, you can download the pre-processed Seurat object of the CMK cell line from the **[CMK Demo Data folder](https://ucla.box.com/s/xlnmqjm2f1zke7s0mamrt3zwt1j436nl)**.

For the complete step-by-step code, intermediate outputs, and rendered visualization results, please view **[`CMK_GATA1_mutation_illustration.md`](./CMK_GATA1_mutation_illustration.md)** (raw R Markdown script: **[`CMK_GATA1_mutation_illustration.Rmd`](./CMK_GATA1_mutation_illustration.Rmd)**).
