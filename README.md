# Analysis code: Ribo-Seq / RNA-Seq of trnG-UCC_Δi and trnG-UCC_ctr Nicotiana tabacum lines

Code used for the ribosome profiling (Ribo-Seq) and RNA-Seq analyses of the trnG-UCC_Δi and
trnG-UCC_ctr lines compared with wild type (WT), including the codon-resolution analysis
(A-site codon fractions).

- Raw and processed sequencing data: NCBI GEO, accession **GSE310899**
- Manuscript: [title, journal, DOI once available]
- Archived release of this code: [Zenodo DOI once available]

## Sample names

| Name in files | Line in the manuscript |
|---|---|
| `WT` | wild type |
| `trnG-UCC` | trnG-UCC Δi line |
| `trnG-UCC-aadA` | control (ctr) line |

Each genotype has three biological replicates (`-1`, `-2`, `-3`). The prefixes `RFP` and `Ribo` (file and folder names) and `RPF` (R variables) all refer to Ribo-Seq; `RNA` refers to total RNA-Seq.

## Folder layout

Each analysis step has its own numbered folder containing the scripts used (`scripts/` or
`script/`). Steps are run in numerical order. Step 01 (FastQC) and step 08 (browser tracks) are
not part of the analyses reported in the paper and are not included. The step numbers are kept as in the original workflow, so the folders skip `01_` and `08_`.

| Folder | What it does | Main tools |
|---|---|---|
| `01` | Quality control of raw reads (FastQC). Not part of the analyses reported in the paper; not included. | – |
| `02_trim` | Adapter trimming (2.1), extraction of the 4-nt 5' and 4-nt 3' UMI (2.2, 2.3), size filter 18-38 nt (2.4), read-header correction for UMI handling (2.5). Ribo-Seq reads only. | Cutadapt, umi_tools |
| `03_contaminant_filter` | Removal of reads mapping to nuclear, mitochondrial and plastid rRNA and tRNA (Ribo-Seq and total RNA). | STAR |
| `04_pt_alignment` | Mapping to the self-built chloroplast transcriptome (78 transcripts). | STAR, samtools |
| `05_mt_alignment` | Mapping of the remaining reads to the mitochondrial genome. | STAR, samtools |
| `06_nuclear_alignment` | Mapping of the remaining reads to the nuclear genome. | STAR, samtools |
| `07_dedup_pt` | UMI-based deduplication of the Ribo-Seq alignments to the chloroplast transcriptome. | umi_tools |
| `08` | Genome browser tracks. Not part of the analyses reported in the paper; not included. | – |
| `09_feature_counts` | Read counting per chloroplast gene (RNA-Seq: all reads; Ribo-Seq: deduplicated reads). | featureCounts |
| `10_deltaTE` | Differential transcript abundance, translation output and translation efficiency. | R, DESeq2 |
| `11_PCA` | PCA of normalized counts. | Python |
| `12_volcano_plot` | Volcano plots of the gene-level results. | R |
| `13_ribowaltz` | P-site offset estimation and in-frame analysis of deduplicated Ribo-Seq alignments. | R, riboWaltz |
| `14_codon_fraction` | Per-codon A-site footprint counts and codon fractions (see below). | Python |
| `15_plots` | Volcano plot of codon fractions (Welch t-test, Benjamini-Hochberg correction). | Python, SciPy |
| `reference` | FASTA and two GTF files of the self-built chloroplast transcriptome (78 transcripts), see below. | |

The `.sh` scripts loop over all samples of a step.

### Input tables

Small input tables are included in the `input/` folder of the step that uses them:

| Folder | File | Content |
|---|---|---|
| `10_deltaTE/input` | `ribo_counts.txt`, `rna_counts.txt` | Read counts per chloroplast gene and sample (Ribo-Seq: deduplicated reads; RNA-Seq: all reads), from step 9 |
| | `total_mapped_reads_factor_RFP_WT.txt`, `total_mapped_reads_factor_RNA_WT.txt` | Total mapped reads per sample, used to calculate the size factors |
| | `sample_info.txt` | Sample information (sample ID, condition, sequencing type, batch) for DESeq2 |
| `11_PCA/input` | `All_Normalized_FeatureCounts.csv` | Normalized counts from step 10 for all 18 samples (Ribo-Seq and RNA-Seq) |
| `12_volcano_plot/input` | `trnG_UCC_all_gene_lists.xlsx`, `trnG_UCC_aadA_all_gene_lists.xlsx` | Gene-level results from step 10 (log2 fold change and adjusted P value for translation output, transcript abundance and translation efficiency) for the two comparisons with WT |
| `14_codon_fraction/input` | `codon_coverage_frame0_in_frame_Asite.csv` | Output of step 13: in-frame A-site footprint counts per codon position and sample. Tab-separated, despite the `.csv` extension |
| `15_plots/input` | `c1_overall_fraction.csv` | Output of step 14: fraction of each of the 61 sense codons per replicate (each column sums to 1) |


### Codon fraction analysis (`14_codon_fraction`)

Run in this order:

1. `1_remove_noncds_rows.py`: keep only positions within the coding sequence
2. `2_process_zero_rows.py`: for each gene, codon counts are set to zero in all three replicates of a
   genotype if any replicate has zero reads at that codon
3. `3_extract_codon.py`: assign the codon identity to each position
4. `4_divide_total_sum.py`: divide the count at each codon by the total count of the gene
5. `5_remove_two_ends_rows.py`: exclude the first three and the last two codons of each gene
6. `c1_overall_fraction.py`: sum the normalized values of each codon across genes and rescale to a
   total of 1 for each replicate (output `c1_overall_fraction.csv`, input of `15_plots`)

## Paths

The scripts were run on our server. All absolute paths have been replaced with placeholders:

| Placeholder | Meaning |
|---|---|
| `/path/to/project` | the project folder (the numbered step folders of this repository) |
| `/path/to/reference` | the `reference` folder of this repository |
| `/path/to/genomes` | STAR indices and annotation of the nuclear, mitochondrial and contaminant (rRNA/tRNA) sequences |

To rerun a step, replace the placeholders with your own paths. Raw FASTQ files and the
alignments are not part of this repository (raw data: GEO, see above).

## Reference and indices

- Chloroplast transcriptome: `reference/transcriptome_78_pt.fasta`, `transcriptome_78_pt.gtf` and `transcriptome_78_pt2.gtf`. It comprises 78
  transcripts derived from the chloroplast genome annotation (NC_001879.2); genes duplicated in the
  inverted repeat are represented once, and 50-nt UTRs were added. The two GTF files differ in the `transcript_id` attribute: `transcriptome_78_pt.gtf` (STAR index, featureCounts; counting uses `gene_name`) has the original transcript identifiers (e.g. `NP_054477.1_mRNA`), whereas `transcriptome_78_pt2.gtf` (riboWaltz) uses the gene identifier (e.g. `gene-NitaCp001`) as `transcript_id`.
- STAR index of the chloroplast transcriptome:

```bash
mkdir transcriptome_pt_index
STAR --runThreadN 4 --runMode genomeGenerate --genomeSAindexNbases 6 \
     --genomeDir transcriptome_pt_index \
     --genomeFastaFiles transcriptome_78_pt.fasta --sjdbGTFfile transcriptome_78_pt.gtf
```

- Nuclear genome and tRNA sequences of *N. tabacum* cv. Petite Havana SR1 (Nicomics), nuclear rRNA
  (NCBI AJ222659.1, AJ300215.1, AJ236016.1, AF479172.1), chloroplast (NC_001879.2) and
  mitochondrial (NC_006581.1) genomes (NCBI): see Methods of the manuscript.

- Mapping and counting use `transcriptome_78_pt.fasta` (sequence as annotated in the
  chloroplast genome, without RNA editing).
- Codon identities in the codon fraction analysis (`14_codon_fraction/script/3_extract_codon.py`)
  use `transcriptome_78_pt_edited.fasta`, in which known C-to-U RNA editing sites were
  introduced. The 41 sites that differ from `transcriptome_78_pt.fasta` are listed in
  `reference/editing_sites_added_to_reference.csv`.

## System requirements

- Operating system: Linux (tested on Ubuntu 22.04.5 LTS).
- Software and versions: see "Software versions" below. All analyses were run with these versions; other versions have not been tested. `environment.yml` provides the Python environment only; STAR, Cutadapt, umi_tools, samtools, Subread (featureCounts) and the R packages were installed separately.
- Non-standard hardware: none. Steps 02-09 (read processing and mapping, including STAR alignment to the nuclear genome) were run on a multi-core Linux server; steps 10-15 run on a normal desktop computer.

## Installation

```bash
git clone https://github.com/YangGaoy/Ribo_Ntpt_trnG-UCC_analysis.git
cd Ribo_Ntpt_trnG-UCC_analysis
conda env create -f environment.yml
conda activate trnG-UCC-riboseq
```

Typical install time: about 2 minutes on a standard Linux server with an internet connection.

## Demo

The demo runs the codon-resolution analysis (steps 14-15) on the small input tables included in this repository. No raw sequencing data are needed.

```bash
cd 14_codon_fraction/script
for s in 1_remove_noncds_rows.py 2_process_zero_rows.py 3_extract_codon.py 4_divide_total_sum.py 5_remove_two_ends_rows.py c1_overall_fraction.py; do python $s --data_folder results; done
cd ../../15_plots/script
python codon_analysis_volcano.py -i ../input/c1_overall_fraction.csv -o ../results
```

Expected output:

- `14_codon_fraction/results/c1_overall_fraction.csv` (61 codons x 9 samples), identical to `15_plots/input/c1_overall_fraction.csv`.
- In `15_plots/results`: `codon_stats_all.csv`, `codon_stats_significant.csv`, `volcano_vs_WT.png` and `volcano_vs_WT.svg`.
- Nine codons are significant for trnG-UCC vs WT (AGA, TGC, CGC higher; AGC, AGT, TCT, TCA, TCC, ACT lower) and none for trnG-UCC-aadA vs WT.

Expected run time: about 10 seconds. A font warning (`cursive` not found) may appear; it can be ignored.

## Software versions

| Software | Version |
|---|---|
| STAR | 2.7.10a |
| Cutadapt | 3.5 |
| umi_tools | 1.1.6 |
| samtools | 1.13 |
| featureCounts (Subread) | 2.0.3 |
| R | 4.3.1 |
| DESeq2 | 1.42.1 |
| riboWaltz | 2.0 |
| R plotting and data packages | ggplot2 4.0.0, tidyverse 2.0.0, data.table 1.17.8, ggrepel 0.9.6, openxlsx 4.2.8, patchwork 1.3.2, svglite 2.2.2 |
| Python | 3.13.5 |
| Python packages | pandas 2.3.3, SciPy 1.17.1, NumPy 2.3.3, matplotlib 3.10.6, scikit-learn 1.8.0, seaborn 0.13.2 |

The plotting packages (ggplot2, ggrepel, patchwork, svglite) affect figure appearance only, not the statistical results.
The Python packages are provided by `environment.yml`; the other software and the R packages were installed separately.

## License

This project is licensed under the MIT License. See the [LICENSE](LICENSE) file for details.
