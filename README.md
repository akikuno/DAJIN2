[![License](https://img.shields.io/badge/License-MIT-9cf.svg)](https://choosealicense.com/licenses/mit/)
[![Test](https://img.shields.io/github/actions/workflow/status/akikuno/dajin2/pytest.yml?branch=main&label=Test&color=brightgreen)](https://github.com/akikuno/dajin2/actions)
[![Python](https://img.shields.io/pypi/pyversions/DAJIN2.svg?label=Python&color=blue)](https://pypi.org/project/DAJIN2/)
[![PyPI](https://img.shields.io/pypi/v/DAJIN2.svg?label=PyPI&color=orange)](https://pypi.org/project/DAJIN2/)
[![Bioconda](https://img.shields.io/conda/v/bioconda/dajin2?label=Bioconda&color=orange)](https://anaconda.org/bioconda/dajin2)
[![DOI](https://zenodo.org/badge/387721337.svg)](https://zenodo.org/badge/latestdoi/387721337)
[![Paper](https://img.shields.io/badge/Plos%20Biol-10.1371/journal.pbio.3001507-lightgreen)](https://journals.plos.org/plosbiology/article?id=10.1371/journal.pbio.3001507)
[![Contact💬](https://img.shields.io/badge/Contact💬-923DE2)](https://forms.gle/r4YRs1th7NGHfDcS9)


<p align="center">
<img src="https://user-images.githubusercontent.com/15861316/261833016-7f356960-88cf-4574-87e2-36162b174340.png" width="90%">
</p>

[日本語READMEはこちら](https://github.com/akikuno/DAJIN2/blob/main/docs/README_JP.md)

DAJIN2 is a genotyping tool for genome-edited samples using targeted sequencing.

**DAJIN2** takes its name from the Japanese phrase 一網**打尽** (*Ichimou DAJIN* in Japanese; *Yīwǎng Dǎjìn* in Chinese),  
meaning “to capture everything in a single sweep.”  
This reflects the tool’s design philosophy: comprehensive detection of both intended and unintended genome editing outcomes in one analysis.

---

# 🌟 Features

+ **Comprehensive Mutation Detection**  
  DAJIN2 can detect a wide range of genome editing events in targeted regions, from point mutations to structural variants.  
  It is particularly effective at identifying **unexpected mutations** and **complex mutations**, such as insertions within deleted regions.

+ **Highly Sensitive Allele Classification**  
  Supports classification of mosaic alleles, capable of detecting minor alleles present at approximately 1%.

+ **Intuitive Visualization**  
  Genome editing results are visualized in an intuitive manner, enabling rapid and easy identification of mutations.

+ **Multi-Sample Support**  
  Batch processing of multiple samples is supported, allowing efficient execution of large-scale experiments and comparative studies.

+ **Simple Installation and Operation**  
  Requires no specialized computing environment and runs smoothly on a standard laptop.  
  Easily installable via Bioconda or PyPI, and usable via the command line.  

---

# 🛠 Installation

## System Requirements

### Hardware

- **Runs on a standard laptop**
- Recommended memory: 16 GB or more

>[!NOTE]
> DAJIN2 is tested on macOS (Apple Silicon) and Linux (x86_64).

>[!NOTE]
> DAJIN2 is the successor to [DAJIN](https://github.com/akikuno/DAJIN), which required a GPU for efficient computation due to its use of deep learning.  
> In contrast, **DAJIN2 does not use deep learning and does not require a GPU**.  
> Therefore, it runs smoothly on typical laptops.

### Software

- Python 3.11-3.13
- Unix-based environment (Linux, macOS, WSL2, etc.)

>[!IMPORTANT]
> **For Windows Users**  
> DAJIN2 is designed to run in a Linux environment.  
> If you are using Windows, please use **WSL2 (Windows Subsystem for Linux 2)**.


## From [Bioconda](https://anaconda.org/bioconda/DAJIN2) (Recommended)

To use Bioconda, you need to set up a conda environment.  
Therefore, we recommend installing [Miniforge](https://github.com/conda-forge/miniforge).  

```bash
conda create -y -n env-dajin2 -c conda-forge -c bioconda DAJIN2
conda activate env-dajin2
```

## From [PyPI](https://pypi.org/project/DAJIN2/)

```bash
pip install DAJIN2
```

> [!IMPORTANT]
> **DAJIN2 is actively being developed and improved.**  
> Please make sure you are using the latest version to take advantage of the newest features.  
>
> **1. To check your current version**
> ```bash
> DAJIN2 --version
> ```
>
> **2. Check the latest version**  
> https://github.com/akikuno/DAJIN2/releases
>
> **3. Reinstall DAJIN2 if the installed version is not the latest**
> ```bash
> conda deactivate
> conda remove -y -n env-dajin2 --all
> conda create -y -n env-dajin2 -c conda-forge -c bioconda DAJIN2
> conda activate env-dajin2
> ```
> or
> ```bash
> pip install -U DAJIN2
> ```

> [!CAUTION]
> If you encounter any issues during the installation, please refer to the [Troubleshooting Guide](https://github.com/akikuno/DAJIN2/blob/main/docs/TROUBLESHOOTING.md)

---

# 💻 Usage

## Required Files


### 1. FASTQ/FASTA/BAM Files for Sample and Control

In DAJIN2, a **control that has not undergone genome editing** is necessary to detect genome-editing-specific mutations. Specify a directory containing the FASTQ/FASTA (both gzip compressed and uncompressed) or BAM files of the genome editing sample and control.

#### Basecalling with [Dorado](https://software-docs.nanoporetech.com/dorado/latest/)

- For basecalling with Dorado ([`dorado basecaller` and `dorado demux`](https://software-docs.nanoporetech.com/dorado/latest/barcoding/barcoding/)), the following file structure will be output:

```text
bam_pass
├── barcode01
│   └── EXP-PBC096_barcode01.bam
├── barcode02
│   └── EXP-PBC096_barcode02.bam
├── ...
└── unclassified
│   └── EXP-PBC096_unclassified.bam
```

> [!IMPORTANT]
> Store each BAM file in a separate directory.  
> The directory names can be set arbitrarily.  

> [!TIP]
> For detailed Dorado usage, see [DORADO_HANDLING.md](./docs/DORADO_HANDLING.md).


- Similarly, store the FASTA files outputted after sequence error correction with [`dorado correct`](https://software-docs.nanoporetech.com/dorado/latest/assembly/correct/) in separate directories.

```text
dorado_correct
├── barcode01
│   └── EXP-PBC096_barcode01.fasta
└── barcode02
    └── EXP-PBC096_barcode02.fasta
```

> [!NOTE]
> Correction with `dorado correct` may mask minor editing outcomes that can arise from genome editing.  
> Therefore, unless `dorado correct` is required, we recommend using the BAM files output by `dorado basecaller` and `dorado demux`.  


#### Basecalling with [Guppy](https://nanoporetech.com/ja/document/Guppy-protocol)
After basecalling with Guppy, the following file structure will be output:

```text
fastq_pass
├── barcode01
│   ├── fastq_runid_b347657c88dced2d15bf90ee6a1112a3ae91c1af_0_0.fastq.gz
│   ├── fastq_runid_b347657c88dced2d15bf90ee6a1112a3ae91c1af_10_0.fastq.gz
│   └── fastq_runid_b347657c88dced2d15bf90ee6a1112a3ae91c1af_11_0.fastq.gz
└── barcode02
    ├── fastq_runid_b347657c88dced2d15bf90ee6a1112a3ae91c1af_0_0.fastq.gz
    ├── fastq_runid_b347657c88dced2d15bf90ee6a1112a3ae91c1af_10_0.fastq.gz
    └── fastq_runid_b347657c88dced2d15bf90ee6a1112a3ae91c1af_11_0.fastq.gz
```

>[!CAUTION]
> Although DAJIN2 can process Guppy-generated data, Guppy is no longer supported by Oxford Nanopore Technologies.  
> Please use Dorado for basecalling and demultiplexing.  

### 2. FASTA File Including Anticipated Allele Sequences

The FASTA file should contain descriptions of the alleles anticipated as a result of genome editing.

> [!IMPORTANT]
> **A header name `>control` and its sequence are necessary.**

If there are anticipated alleles (e.g., knock-ins or knock-outs), include their sequences in the FASTA file too. These anticipated alleles can be named arbitrarily.

Below is an example of a FASTA file:

```text
>control
ACGTACGTACGTACGT
>knock-in
ACGTACGTCCCCACGTACGT
>knock-out
ACGTACGT
```

Here, `>control` represents the sequence of the control allele, while `>knock-in` and `>knock-out` represent the sequences of the anticipated knock-in and knock-out alleles, respectively.

> [!IMPORTANT]
> **Ensure that both ends of the FASTA sequence match those of the amplicon sequence.**   
> If the FASTA sequence is longer or shorter than the amplicon, the difference may be recognized as an indel.  

### Using BED Files for Genomic Coordinates

> [!NOTE]
> BED file is optional.

If the reference genome is not from UCSC, or if the external servers that DAJIN2 depends on (UCSC Genome Browser and GGGenome) are unavailable, you can specify a BED file using the `-b/--bed` option to run offline.

> [!TIP]
> Access to the UCSC Genome Browser or GGGenome servers may occasionally be unavailable. Therefore, we generally recommend using `-b/--bed` instead of `--genome`.

When using the `-b/--bed` option with a BED file, please ensure the following:

**Use BED6 format** (6 columns required):

```
chr1    1000000    1001000    mm39    195154279    +
```

**Column descriptions:**
- Column 1: Chromosome name (e.g., chr1, chr2)
- Column 2: Start position (0-indexed)
- Column 3: End position (0-indexed)
- Column 4: Name (**genome ID**)
- Column 5: Score (**chromosome size for proper IGV visualization**)
- Column 6: Strand (+ or -, **must match FASTA allele orientation**)

> [!NOTE]  
> For the score field (column 5), please enter the size of the chromosome specified in column 1.  
> While the original BED format limits scores to 1000, DAJIN2 accepts **chromosome sizes without any issue**.

> [!NOTE]
> Chromosome sizes can be found at:  
> `https://hgdownload.soe.ucsc.edu/goldenPath/[genome]/bigZips/[genome].chrom.sizes`  
> (e.g., https://hgdownload.soe.ucsc.edu/goldenPath/mm39/bigZips/mm39.chrom.sizes)

> [!IMPORTANT]  
> **Strand orientation must match**. The strand field (column 6: `+` or `-`) in your BED file **must match the strand orientation of your FASTA allele sequences**.  
> - If your FASTA allele sequence is on the **forward strand** (5' to 3'), use `+` in the BED file  
> - If your FASTA allele sequence is on the **reverse strand** (3' to 5'), use `-` in the BED file

> [!TIP]
> For detailed BED file usage, see [BED_COORDINATE_USAGE.md](docs/BED_COORDINATE_USAGE.md).


## Single Sample Analysis

DAJIN2 supports single-sample analysis (one sample vs one control).

```bash
DAJIN2 <-c|--control> <-s|--sample> <-a|--allele> <-n|--name> \
  [-g|--genome] [-b|--bed] [-t|--threads] [--no-filter] [-h|--help] [-v|--version]

Options:
-c, --control            Specify the path to the directory containing a control FASTQ/FASTA/BAM file.
-s, --sample             Specify the path to the directory containing a sample FASTQ/FASTA/BAM file.
-a, --allele             Specify the path to the FASTA file.
-n, --name (Optional)    Set the output directory name inside `DAJIN_Results`. An existing directory of the same name is replaced. Default: 'Results'.
-b, --bed (Optional)     Specify the path to a BED6 file containing genomic coordinates. Default: '' (empty string).
-g, --genome (Optional)  Specify the reference UCSC genome ID (e.g., hg38, mm39). Default: '' (empty string).
-t, --threads (Optional) Set the number of threads. Default: 1.
--no-filter (Optional)   Disable minor allele filtering (keep alleles below 0.5%). Default: False.
-h, --help               Display this help message and exit.
-v, --version            Display the version number and exit.
```

### Example

```bash
# Download the example dataset
curl -LJO https://github.com/akikuno/DAJIN2/raw/main/examples/example_single.tar.gz
tar -xf example_single.tar.gz

# Run DAJIN2
DAJIN2 \
    --control example_single/control \
    --sample example_single/sample \
    --allele example_single/stx2_deletion.fa \
    --name stx2_deletion \
    --bed example_single/stx2_deletion.bed \
    --threads 4
```



### Rare Mutation Detection with `--no-filter`

By default, DAJIN2 filters out alleles with read counts below 0.5% to reduce noise and improve accuracy. However, when analyzing rare mutations or somatic mosaicism where minor alleles may be present at very low frequencies, you can use the `--no-filter` option to disable this filtering.

This option also helps distinguish multiple alleles among reads assigned to the control reference when no knock-in sites are present. DAJIN2 checks recurring sequences, short insertions and combinations of substitutions before standard clustering. It checks support on both strands and uses the control to assess sequencing errors. When the evidence is insufficient, standard clustering still applies.

In 24 simulated samples with 20 or 30 alleles, DAJIN2 recovered all 600 expected sequences across samples. Each sample had 20,000 reads, 1,000 control reads and independent substitution errors at 1%. The alleles differed at five substitution sites or by a four-base insertion at one site. They were evenly represented or had 100 reads per minor allele. For alleles with 100 input reads, reported counts ranged from 91 to 175. In separate simulations with only 10 reads per minor allele, DAJIN2 recovered 16 of 57 substitution patterns and 17 of 57 insertion patterns. Detection and abundance estimates depend on the error profile and sequence context.

The 24 simulations shared three reference sequences. They included no insertion, deletion or site-specific sequencing errors. Of the 479,443 reads assigned to alleles, 8,182 (1.7%) went to the wrong allele. The performance of this multi-allele method on real samples remains unverified.

At 10 reads per minor allele, all 16 detected minor substitution patterns came from one of three samples. Two of the three insertion samples each produced one extra group. In 9 of the 17 detected minor insertion groups, most reads came from other alleles. Check the underlying reads before interpreting low read counts.

**When to use `--no-filter`:**
- Detecting rare somatic mutations (< 0.5% frequency)
- Analyzing samples with suspected low-level mosaicism
- Exploring samples that may contain many distinct alleles

**Usage:**
```bash
DAJIN2 \
    --control example_single/control \
    --sample example_single/sample \
    --allele example_single/stx2_deletion.fa \
    --name stx2_deletion \
    --bed example_single/stx2_deletion.bed \
    --threads 4 \
    --no-filter
```

> [!CAUTION]
> Using `--no-filter` may increase noise and false positives in the results.  
> We recommend validating rare alleles through additional experimental methods.  


## Batch Processing

By using the `batch` subcommand, you can process multiple samples simultaneously.  
For this purpose, a CSV or Excel file consolidating the sample information is required.  

> [!NOTE]
> For guidance on how to compile sample information, please refer to [this document](https://docs.google.com/presentation/d/e/2PACX-1vSMEmXJPG2TNjfT66XZJRzqJd82aAqO5gJrdEzyhn15YBBr_Li-j5puOgVChYf3jA/embed?start=false&loop=false&delayms=3000).

**Required columns:** `sample`, `control`, `allele`, `name`  
**Optional columns:** `genome`, `bed` (or `genome_coordinate`)

**Example CSV with BED files:**
```csv
sample,control,allele,name,bed
/path/to/sample1,/path/to/control1,/path/to/allele1.fa,experiment1,/path/to/coords1.bed
/path/to/sample2,/path/to/control2,/path/to/allele2.fa,experiment2,/path/to/coords2.bed
```

> [!TIP]
> **We recommend using the same name in the `name` column for sample sets you want to compare.**  
> Sample sets with the same value in the `name` column are treated as a single group, and their outputs can be consolidated into one.  
> Here is an example 👉 [batch.csv](https://github.com/akikuno/DAJIN2/blob/main/examples/example_batch/batch.csv)


```bash
DAJIN2 batch <-f|--file> [-t|--threads] [--no-filter] [-h]

Options:
  -f, --file                Specify the path to the CSV or Excel file.
  -t, --threads (Optional)  Set the number of threads. Default: 1.
  --no-filter (Optional)    Disable minor allele filtering (keep alleles below 0.5%). Default: False.
  -h, --help                Display this help message and exit.
```

### Example

```bash
# Download the example dataset
curl -LJO https://github.com/akikuno/DAJIN2/raw/main/examples/example_batch.tar.gz
tar -xf example_batch.tar.gz

# Run DAJIN2 batch
DAJIN2 batch --file example_batch/batch.csv --threads 4
```


## GUI (Graphical User Interface) Mode

DAJIN2 can launch a web app with the following command:

```bash
DAJIN2 gui
```

When executed, your default web browser will open and display the following GUI at `http://localhost:{PORT}/`.

<img src="https://raw.githubusercontent.com/akikuno/DAJIN2/refs/heads/main/image/dajin2-gui.png" width="75%">

> [!NOTE]
> If the browser does not launch automatically, please open your browser manually and navigate to `http://localhost:{PORT}/`.
>
> The GUI can be opened only on the computer where `DAJIN2 gui` is running. To use it on a remote computer, forward the port with SSH (e.g., `ssh -L {PORT}:localhost:{PORT} user@remote`), and open the same URL. Because the GUI has no authentication, other users of the same computer can also open it.

### Single Sample Analysis via GUI

1. **Project Setup**  
   - **Project Name**: Enter any analysis name  
   - **Directory Upload**: Select directories containing sample or control FASTQ/FASTA/BAM files  
   - **Allele FASTA**: Upload FASTA file containing expected allele sequences  
   - **BED File (optional)**: Upload BED6 format file to specify genomic coordinates  
   - **Reference Genome (optional)**: Specify UCSC genome ID (e.g., `hg38`, `mm39`)  

2. **Parameter Configuration**  
   - **Threads**: Set the number of CPU threads to use  
   - **No Filter**: Enable to detect rare mutations below 0.5% frequency

3. **Run Analysis**  
   Click "Start Analysis" and progress will be displayed in real time.

4. **View Results**  
   After completion, the output folder path will be displayed and result files will be accessible.

### Batch Processing via GUI

1. **Prepare Batch File**  
   Create a CSV or Excel file with columns: `sample`, `control`, `allele`, `name`.

2. **Upload Batch File**  
   Use the "Batch Processing" tab to upload your configuration file.

3. **Parameter Configuration**  
   - **Threads**: Set the number of CPU threads to use  
   - **No Filter**: Enable to detect rare mutations below 0.5% frequency

4. **Run Analysis**  
   Click "Start Analysis" and progress will be displayed in real time.

5. **View Results**  
   After completion, the output folder path will be displayed and result files will be accessible.

---

# 📈 Reports

DAJIN2 creates `DAJIN_Results/{NAME}` in the directory where you started the command. The completion message shows the full path to the report directory.
Inside the `DAJIN_Results/{NAME}` directory, the following files can be found:  

```
DAJIN_Results/tyr-substitution
├── BAM
│   ├── control
│   ├── tyr_c230gt_01
│   ├── tyr_c230gt_10
│   └── tyr_c230gt_50
├── DAJIN2_log_20260127_140954_076887.txt
├── FASTA
│   ├── tyr_c230gt_01
│   ├── tyr_c230gt_10
│   └── tyr_c230gt_50
├── HTML
│   ├── tyr_c230gt_01
│   ├── tyr_c230gt_10
│   └── tyr_c230gt_50
├── MUTATION_INFO
│   ├── tyr_c230gt_01.csv
│   ├── tyr_c230gt_10.csv
│   └── tyr_c230gt_50.csv
├── VCF
│   ├── tyr_c230gt_01
│   ├── tyr_c230gt_10
│   └── tyr_c230gt_50
├── launch_report_mac.command
├── launch_report_windows.bat
└── read_summary.xlsx
```

## 1. launch_report_windows.bat / launch_report_mac.command

On Windows, double-click `launch_report_windows.bat`.  
On macOS, double-click `launch_report_mac.command`.  
Your browser will open and display the report.

<img src="https://raw.githubusercontent.com/akikuno/logos/refs/heads/main/DAJIN2/DAJIN2-report.jpg" width="100%" />


Demo video:  

https://github.com/user-attachments/assets/e2de7b56-94c8-4361-a9d3-54c30d53720c

>[!TIP]
> **Clicking on an allele of interest in the stacked bar chart allows you to view detailed information on the mutation (the right panel in the figure above, and in the video)**.

In the report, **Allele type** indicates the allele category, and **Percent of reads** shows the proportion of reads.

**Allele type** categories:  
- **{Allele name}**: Alleles that perfectly match a user-defined allele in the FASTA file
- **{Allele name} with indels**: Alleles similar to a user-defined allele but with a few-base substitution, deletion, insertion, or inversion
- **unassigned insertion/deletion/inversion**: Alleles with deletions, insertions, or inversions of 10 bases or more that are not defined by the user

> [!WARNING]  
> In PCR amplicon sequencing, **Percent of reads** may not match the true allele proportions due to amplification bias.  
> This effect can be pronounced when large deletions are present, potentially distorting the actual allele ratios.

## 2. read_summary.xlsx

read_summary.xlsx lists the read counts and proportions for each allele.  
**Undetermined reads**, which match two or more alleles equally well (e.g., reads that do not reach the locus where the alleles differ), are not included in **Percent of reads**. Their number and their percentage of all the classified reads are shown in **Number of undetermined reads** and **Percent of undetermined reads** for each sample. **Alleles of undetermined reads** shows which alleles they match (e.g., `control / flox: 6`). When there are many undetermined reads, the percentages of these alleles can be underestimated.  
This exclusion applies when assigning reads to reference alleles before clustering. During subsequent clustering with `--no-filter`, a read equally close to multiple insertion or substitution patterns can still be assigned to one group.

The stacked bar chart in the report is a visualization of `read_summary.xlsx`.
Use it as a reference when preparing figures for publications.

The following columns help to judge whether an allele, especially a minor one, really exists in the sample. File names and charts do not include this information. Please check these columns for alleles of several percent or less, even if they are reported as `intact`.  

- **Percent of full-length reads**: the percentage of the reads that reach within 50 bases of both ends of the allele. In PCR amplicon sequencing, a much lower percentage than those of the other alleles suggests that the allele is derived from fragments of reads. This column is not informative for samples that are not amplified by PCR.  
- **Percent of reads with other large mutations**: the percentage of the reads with a deletion, insertion, or inversion of 50 bases or more that the allele does not have. A much higher percentage than that of the control sample suggests that diverse mutations, each of which is too rare to be reported as an allele, are included in the allele, even if it is reported as `intact`. When the percentage is high in a deletion allele, the allele is a collection of similar deletions, and its sequence represents only a part of the reads.  
- **Percent of sample reads with the same mutation** and **Percent of control reads with the same mutation**: the percentages of the reads that have the mutation of the allele, among the reads that have the mutation, the original sequence, or the sequence of another reported allele at the locus. Reads of all the alleles of the sample are included. These are estimates based on exact matches between a short sequence around the mutation and the bases of each read aligned to the locus, so that reads with a sequencing error in the short sequence are not included in either the numerator or the denominator. When an allele has several mutations, those shared with a more or equally abundant allele are excluded, and the one that is the most frequent in the control is shown. When a mutation is within 10 bases of an excluded one, the control reads that have only the former are counted. When all the mutations are shared with such alleles, the value of a shared mutation is shown, and it does not indicate whether the allele exists. The exception is an allele that shares a large insertion but has other mutations inside it. The value of the sample is that of the latter mutations, and the column of the control is empty because the control does not have the insertion. For an allele that has the same sequence as the control allele and is less abundant than a mutant allele, the column of the sample shows the percentage of the reads that have the original sequence at the mutations of the more abundant alleles, and the column of the control is empty. Otherwise, these columns are empty when the allele has the same sequence as the control allele, when no reads of the control can be evaluated at the locus, or when no short sequence is specific to the mutation (e.g. tandem duplications and shortened homopolymers).  
  When the percentage in the control is close to that in the sample (e.g. 9% and 3%), the mutation can be a sequencing error that is frequent at the locus, such as an indel in a homopolymer. When the percentage in the sample is much lower than **Percent of reads** (e.g. 0%), the reported sequence is likely to be a mixture of different sequences. The column of the sample is also 0% when no reads can be evaluated (e.g. all the reads have other errors or unread bases at the locus). When an allele has several mutations, these columns do not mean that the other mutations are also errors (e.g. a true large deletion with an error in a homopolymer). When the reads of the sample have more errors than those of the control (e.g. different sequencing runs), a sequencing error can also be much more frequent in the sample. Be careful with alleles of several percent or less in such a case. P values are not shown, because a slight difference in error rates between the sample and the control is significant when there are many reads.  
- **Possible sequencing errors of**: a more abundant mutant allele (10 times or more) from which the allele differs by only one or two bases. Sequencing errors in the reads of the abundant allele can be reported as such an allele. True mutations can also be similar to each other, so please check the BAM files. For an allele with the same sequence as the control allele, the abundant allele is shown only when it differs from the control by one base and the number of the reads can be explained by twice the average rate of the errors in the control that restore the original base, or when no reads have the original sequence. The original sequence is evaluated as a short sequence around the mutations. In the latter case, the allele can therefore be a mixture of reads with different errors at the mutations, even if it is reported as `control intact`, and the allele shown is not necessarily the origin of the reads. A true control allele can also meet these conditions, for example, when it is about 1% or less, or when all of its few reads have sequencing errors near the mutations.  
- **Consensus warning** flags an unsupported local combination, an unresolved insertion, or distinct common insertion patterns that remain pooled. DAJIN2 checks up to 1,000 error-corrected reads per cluster at all variable positions, grouping successive positions up to 30 bases apart. Even a rare alternative can trigger a warning. A replacement must occur in at least two reads and normally have at least 20% support at each position. When at least 80% of the reads support one insertion across the positions considered, DAJIN2 pools support by length and considers repeated patterns of the most frequent length, including ties. If no length reaches 80%, the report flags the uncertainty. The count covers the entire cluster. Check individual reads in the BAM file. An empty field does not guarantee full-length support.
- **Possible PCR chimera of**: two alleles, twice or more as abundant as the allele, whose first and second parts compose it (e.g. `Allele01 + Allele02` for an allele with only one of the two loxP sites). During PCR, an incompletely extended strand can anneal to another allele and produce such a sequence. True alleles can also have such sequences, and they cannot be distinguished from the reads alone. Please confirm the allele by another method, such as PCR with fewer cycles or the genotyping of the offspring.  

The comparison of mutations with the control is based on the ideas of [ampliCan](https://doi.org/10.1101/gr.244293.118) and [CRISPRLungo](https://doi.org/10.1038/s41551-026-01776-7), and the detection of chimeras from two more abundant sequences is based on that of [UCHIME](https://doi.org/10.1093/bioinformatics/btr381) and [DADA2](https://doi.org/10.1038/nmeth.3869). They were implemented independently in DAJIN2.  

### Detection limit

Standard clustering uses mutations that are significantly more frequent in the sample than in the control, except inside knock-in sequences and near the junctions of large mutations (described below). The detection limit depends on the read counts and the error rate at the position. With `--no-filter`, DAJIN2 can also group recurring sequences directly without requiring every position to pass this test. The detection limits below do not apply to this additional step.
The table shows the approximate percentage of an allele with a single-base substitution that passes this test with a probability of 95%, when the sample and the control have the same number of reads, the allele is 3,000 bases long, and the number of errors in the control is exactly as expected.  

| Reads (each of sample and control) | No error in the control | 0.5% error in the control |
| ---: | ---: | ---: |
| 200 | 11% | 13% |
| 1,000 | 2.3% | 3.9% |
| 5,000 | 0.5% | 1.6% |
| 10,000 | 0.2% | 1.2% |

These are theoretical values. The actual limit can be higher, because mutations are also examined for strand bias and errors in homopolymers, and reads are clustered afterwards. The table does not apply to insertions and deletions. Those of less than about 3% can be missed, and the limit is higher in homopolymers. A 1-base deletion in a homopolymer near another mutation (e.g. 10 bases away from a 5-base deletion) can be missed even when 20% of the reads have it, and these reads are included in the allele without it. **The absence of an allele in the report does not mean that the allele is absent from the sample.** Regardless of their percentages, alleles whose insertions at the same position differ only by a few bases (e.g. a 6-base insertion in 40% and a 5-base insertion in 30% of the reads) can be reported as one allele. To detect minor alleles, increase the numbers of reads of both the sample and the control.  

When most of the reads have a substitution (e.g. in homozygous samples), a small number of reads with the original base cannot be distinguished from sequencing errors. They are not reported as a separate allele when their percentage can be explained by twice the average rate of the same type of errors in the control. The limit is therefore higher when the reads have more errors, and lower when there are more reads. Near an insertion, a deletion, or substitutions within 10 bases of each other that many reads share, sequences that differ from a much more frequent one only by one or two bases (or by scattered differences in up to 10% of the bases, when many mutations are close to each other) are included in the latter, unless the reads with the difference are 5% or more (more for the loss of a base in two or more identical bases) relative to those of the more frequent sequence. Minor alleles of less than about 5% can therefore be missed there, even if the percentage exceeds that of the table. Reads that have the original bases at two or more substitutions of the major allele are not affected, unless another allele with only a part of the substitutions is frequent enough to produce them by a single error. The results near such mutations, including the percentages of the alleles, can also change when the FASTA sequences are reverse complemented, because the positions of insertions and deletions in repeated bases depend on the orientation.

Inside a knock-in sequence and within 10 bases of the junctions of large mutations, sequencing errors cannot be estimated from the control. The reads of the allele are therefore divided only by mutations that 20-80% of them have, and insertions and deletions in homopolymers (three or more identical bases) are not used. Other mutations in these regions are not reported as separate alleles, so check them in the BAM files.  

## 3. BAM and VCF

If the consensus contains an unread base (`N`) at a reference position, the VCF does not call a substitution there. Reconstructing the allele from the VCF may therefore give a reference base where the FASTA has `N`. Check the FASTA and read support before interpreting such positions.

The BAM and VCF directories contain BAM and VCF files classified by allele.  
In VCF files, `SVLEN` is written only for `<INS>` and `<DEL>`. For the other records with explicit `REF` and `ALT`, the net change in length is the difference in length between `ALT` and `REF`. The length of `<INV>` is `END - POS`.  

> [!NOTE]  
> If `--bed` or `--genome` is not specified, reads are aligned to the control allele in the input FASTA file.

## 4. FASTA and HTML

The FASTA directory stores FASTA files for each allele.  
The HTML directory stores per-allele HTML files with color-highlighted mutations.  
An example of a Tyr point mutation (green) is shown below:

<img src="https://raw.githubusercontent.com/akikuno/logos/refs/heads/main/DAJIN2/tyr-substitution.png" width="75%" />

DAJIN2 also extracts representative SV alleles (Insertion, Deletion, Inversion) in the sample and underlines SV regions.  
Below is an example where a deletion (light blue) and an insertion (red) are observed at both ends of an inversion (purple underline).

<img src="https://raw.githubusercontent.com/akikuno/logos/refs/heads/main/DAJIN2/cables2-inversion.png" width="75%" />


---

# 📣 Feedback and Support

We welcome your questions, bug reports, and feedback.  
Please use the following Google Form to submit your report:  
👉 [Google Form](https://forms.gle/r4YRs1th7NGHfDcS9)  

If you have a GitHub account, you can also submit reports via  
👉 [GitHub Issues](https://github.com/akikuno/DAJIN2/issues/new/choose)  

Please refer to [CONTRIBUTING](https://github.com/akikuno/DAJIN2/blob/main/docs/CONTRIBUTING.md) for instructions on contributing.  

> [!NOTE]
> For frequently asked questions, please refer to [this page](https://github.com/akikuno/DAJIN2/blob/main/docs/FAQ.md).

---

# 🤝 Code of Conduct

Please note that this project is released with a [Contributor Code of Conduct](https://github.com/akikuno/DAJIN2/blob/main/docs/CODE_OF_CONDUCT.md).  
By participating in this project you agree to abide by its terms.  

---

# 📄 References

For more information, please refer to the following publication:

[Kuno A, et al. (2022) DAJIN enables multiplex genotyping to simultaneously validate intended and unintended target genome editing outcomes. *PLoS Biology* 20(1): e3001507.](https://doi.org/10.1371/journal.pbio.3001507)
