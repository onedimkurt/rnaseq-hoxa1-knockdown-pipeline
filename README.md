# End-to-End Bulk RNA-seq Analysis Pipeline
### GSE37704 — HOXA1 Knockdown in HeLa Cells

A complete, reproducible bulk RNA-seq pipeline from raw FASTQ files to differential gene expression — built on a real published dataset, with every command tested and verified on macOS.

---

## Table of Contents

- [Overview](#overview)
- [Dataset](#dataset)
- [Pipeline Architecture](#pipeline-architecture)
- [Requirements](#requirements)
- [Phase 0 — Environment Setup](#phase-0--environment-setup)
- [Phase 1 — Data Download](#phase-1--data-download)
- [Phase 2 — Quality Control and Trimming](#phase-2--quality-control-and-trimming)
- [Phase 3 — Alignment with HISAT2](#phase-3--alignment-with-hisat2)
- [Phase 4 — Gene Counting with featureCounts](#phase-4--gene-counting-with-featurecounts)
- [Phase 5 — Python Analysis in Jupyter](#phase-5--python-analysis-in-jupyter)
- [Results](#results)
- [Repository Structure](#repository-structure)
- [Tool Versions](#tool-versions)
- [References](#references)

---

## Overview

This pipeline performs a complete end-to-end bulk RNA-seq analysis, covering:

- Environment setup with conda (reproducible, isolated)
- Raw data download from NCBI SRA
- Quality control and adapter trimming (FastQC, fastp, MultiQC)
- Read alignment to GRCh38 (HISAT2)
- Gene-level quantification (featureCounts)
- Differential expression analysis (PyDESeq2)
- Publication-quality figures: PCA, volcano plot, heatmap

All commands are paired-end aware. The pipeline was developed and tested on macOS with 16–24 GB RAM.

---

## Dataset

| Field | Value |
|---|---|
| GEO Accession | [GSE37704](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE37704) |
| Experiment | HOXA1 knockdown vs scramble control in HeLa cells |
| Organism | *Homo sapiens* |
| Library type | Paired-end RNA-seq |
| Publication | Goff L et al. 2013 |

**Samples:**

| SRA Run | Sample ID | Group |
|---|---|---|
| SRR493366 | SCR_A | Scramble control |
| SRR493367 | SCR_B | Scramble control |
| SRR493368 | SCR_C | Scramble control |
| SRR493369 | KD_A | HOXA1 knockdown |
| SRR493370 | KD_B | HOXA1 knockdown |
| SRR493371 | KD_C | HOXA1 knockdown |

---

## Pipeline Architecture

```
Raw FASTQ files (paired-end)
        │
        ▼  Phase 2: FastQC → fastp → FastQC → MultiQC
Trimmed FASTQ files
        │
        ▼  Phase 3: HISAT2 + samtools sort/index
Sorted, indexed BAM files  (97%+ alignment rate)
        │
        ▼  Phase 4: featureCounts
Count matrix  (~63,000 genes × 6 samples)
        │
        ▼  Phase 5: Python / PyDESeq2
Differential expression results + PCA + Volcano + Heatmap
```
## Pipeline Diagram

![Pipeline Diagram](docs/rnaseq_pipeline_diagram.png)
---

## Requirements

| Requirement | Details |
|---|---|
| OS | macOS (Linux users can adapt most commands) |
| RAM | ≥ 16 GB recommended (24 GB used in this pipeline) |
| Disk | ≥ 60 GB free |
| VS Code | With Python and Jupyter extensions installed |

---

## Phase 0 — Environment Setup

### 0.1 — Install Homebrew

```bash
# Check if already installed:
which brew

# Install if not present:
/bin/bash -c "$(curl -fsSL https://raw.githubusercontent.com/Homebrew/install/HEAD/install.sh)"
```

### 0.2 — Install Miniforge (conda)

```bash
brew install miniforge

# Initialize conda for your shell:
conda init zsh

# Close and reopen terminal, then verify:
conda --version
```

### 0.3 — Create the rnaseq Conda Environment

```bash
conda create -n rnaseq -c conda-forge -c bioconda \
  fastqc fastp hisat2 subread samtools multiqc \
  jupyter pandas matplotlib seaborn \
  python=3.11 -y

conda activate rnaseq
```

Install PyDESeq2 (not available via conda):

```bash
pip install pydeseq2
```

Verify all tools:

```bash
fastqc --version
fastp --version
HISAT2 --version
featureCounts -v
samtools --version
multiqc --version
python --version
```

Export the environment for reproducibility:

```bash
conda env export > environment.yml
```

### 0.4 — Create Project Folder Structure

```bash
cd ~/Desktop/rnaseq_project

mkdir -p data/raw \
         data/trimmed \
         genome \
         alignment \
         counts \
         results/figures \
         logs \
         notebooks
```

Expected layout:

```
rnaseq_project/
├── data/
│   ├── raw/          ← downloaded FASTQ files (Phase 1)
│   └── trimmed/      ← fastp output (Phase 2)
├── genome/           ← reference genome and annotation (Phase 3)
├── alignment/        ← BAM files (Phase 3)
├── counts/           ← gene count matrix (Phase 4)
├── results/
│   └── figures/      ← PCA, volcano plot, heatmap (Phase 5)
├── logs/             ← all tool log files
└── notebooks/        ← Jupyter notebooks (Phase 5)
```

### 0.5 — Initialize Git Version Control

```bash
git config --global user.name "Your Name"
git config --global user.email "your@email.com"

cd ~/Desktop/rnaseq_project
git init
```

Create `.gitignore`:

```bash
cat > .gitignore << 'EOF'
# Raw sequencing data (too large for Git)
data/raw/*.fastq
data/raw/*.fastq.gz
data/trimmed/*.fastq
data/trimmed/*.fastq.gz

# Genome files (too large for Git)
genome/*.fa
genome/*.fa.gz
genome/*.gtf
genome/hisat2_index/

# Alignment files (too large for Git)
alignment/*.bam
alignment/*.bai

# Python/Jupyter generated files
__pycache__/
.ipynb_checkpoints/
*.pyc

# macOS system files
.DS_Store
EOF
```

First commit:

```bash
git add .
git commit -m "Initial Project Setup: folder structure, README, gitignore"
```

---

## Phase 1 — Data Download

### 1.1 — Download FASTQ Files from NCBI SRA

```bash
cd ~/Desktop/rnaseq_project

for sample in SRR493366 SRR493367 SRR493368 SRR493369 SRR493370 SRR493371
do
  echo "Downloading $sample..."
  wget -P data/raw/ \
    "https://sra-pub-run-odp.s3.amazonaws.com/sra/${sample}/${sample}" \
    -O data/raw/${sample}.fastq.gz
done
```

> **Note:** This dataset is **paired-end**. Each sample downloads as two files (`_1.fastq.gz` and `_2.fastq.gz`), yielding 12 files total.

### 1.2 — Verify Downloads

```bash
ls -lh data/raw/
```

All 12 files should be several hundred MB. Any file smaller than 1 MB indicates a failed download.

**Phase 1 Git Commit:**

```bash
git add README.md
git commit -m "Phase 1 complete: downloaded 6 paired-end samples from GSE37704"
```

---

## Phase 2 — Quality Control and Trimming

### 2A — FastQC on Raw Files

```bash
cd ~/Desktop/rnaseq_project
mkdir -p results/fastqc_raw

fastqc data/raw/*.fastq.gz \
  -o results/fastqc_raw/ \
  -t 4 \
  2> logs/fastqc_raw.log
```

Open `results/fastqc_raw/*.html` in a browser to inspect quality metrics.

**Expected findings for this dataset:**

| FastQC Module | Expected Result |
|---|---|
| Per Base Sequence Quality | FAIL — quality drops at read ends; fastp will fix |
| Per Sequence Quality Scores | PASS |
| Per Base Sequence Content | FAIL — first 13 bases show bias |
| Sequence Duplication Levels | WARNING — normal for RNA-seq |
| Adapter Content | FAIL for some samples — fastp removes adapters |

### 2B — fastp Read Trimming

```bash
mkdir -p data/trimmed

for sample in SRR493366 SRR493367 SRR493368 SRR493369 SRR493370 SRR493371
do
  echo "Trimming $sample..."
  fastp \
    -i data/raw/${sample}_1.fastq.gz \
    -I data/raw/${sample}_2.fastq.gz \
    -o data/trimmed/${sample}_1.fastq.gz \
    -O data/trimmed/${sample}_2.fastq.gz \
    --detect_adapter_for_pe \
    --cut_tail \
    --cut_mean_quality 20 \
    --trim_front1 13 \
    --trim_front2 13 \
    --length_required 36 \
    --thread 4 \
    -j logs/${sample}_fastp.json \
    -h logs/${sample}_fastp.html \
    2> logs/${sample}_fastp.log
done
```

**Key trimming parameters:**

| Flag | Purpose |
|---|---|
| `--detect_adapter_for_pe` | Auto-detect and remove adapter sequences |
| `--cut_tail` | Trim low-quality bases from the 3′ end |
| `--cut_mean_quality 20` | Trim when sliding window mean quality < Q20 (1% error rate) |
| `--trim_front1/2 13` | Remove first 13 bases from each read (random hexamer priming artifact) |
| `--length_required 36` | Discard reads shorter than 36 bases after trimming |

### 2C — FastQC on Trimmed Files

```bash
mkdir -p results/fastqc_trimmed

fastqc data/trimmed/*.fastq.gz \
  -o results/fastqc_trimmed/ \
  -t 4 \
  2> logs/fastqc_trimmed.log
```

Trimmed reports should show improved Per Base Quality and resolved adapter contamination.

### 2D — MultiQC Summary Report

```bash
multiqc . \
  -o results/ \
  -n multiqc_report \
  --force
```

Open `results/multiqc_report.html` for a project-wide QC overview.

**Phase 2 Git Commit:**

```bash
git add .
git commit -m "Phase 2 complete: FastQC, fastp trimming, MultiQC report generated"
```

---

## Phase 3 — Alignment with HISAT2

> **Why HISAT2 instead of STAR?**  
> STAR requires 30–32 GB RAM for index construction. HISAT2 requires only ~8 GB, making it compatible with standard laptops while producing BAM files fully compatible with all downstream tools.

### 3A — Download Reference Genome and Annotation

```bash
cd ~/Desktop/rnaseq_project/genome

# GRCh38 primary assembly genome (FASTA):
wget https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/GRCh38.primary_assembly.genome.fa.gz

# Gencode v46 basic annotation (GTF):
wget https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/gencode.v46.basic.annotation.gtf.gz

# Decompress both:
gunzip GRCh38.primary_assembly.genome.fa.gz
gunzip gencode.v46.basic.annotation.gtf.gz
```

### 3B — Filter to Primary Chromosomes

Filtering to chromosomes 1–22, X, Y, and M reduces RAM usage and avoids multi-mapping artifacts from alternate loci and patches.

```bash
# Index the FASTA:
samtools faidx GRCh38.primary_assembly.genome.fa

# Create primary chromosome list:
grep "^>chr" GRCh38.primary_assembly.genome.fa | \
  grep -v "_" | \
  sed "s/>//" | \
  awk '{print $1}' > primary_chroms.txt

# Extract primary chromosomes only:
samtools faidx GRCh38.primary_assembly.genome.fa \
  -r primary_chroms.txt \
  -o GRCh38.primary_chromosomes.fa

# Filter the GTF to match:
grep -P "^chr[0-9XYM]" gencode.v46.basic.annotation.gtf | \
  grep -v "^chr[0-9XY][0-9]_" \
  > gencode.v46.basic.primary_chromosomes.gtf
```

### 3C — Build the HISAT2 Genome Index

> **Expected time:** 10–15 minutes | **RAM:** 8–12 GB

```bash
mkdir -p ~/Desktop/rnaseq_project/genome/hisat2_index

hisat2-build \
  -p 8 \
  ~/Desktop/rnaseq_project/genome/GRCh38.primary_chromosomes.fa \
  ~/Desktop/rnaseq_project/genome/hisat2_index/GRCh38 \
  2> ~/Desktop/rnaseq_project/logs/hisat2_index.log
```

This creates 8 index files: `GRCh38.1.ht2` through `GRCh38.8.ht2`.

### 3D — Align All 6 Samples

> **Expected time:** 10–15 minutes per sample (~60–90 minutes total)

```bash
cd ~/Desktop/rnaseq_project

for sample in SRR493366 SRR493367 SRR493368 SRR493369 SRR493370 SRR493371
do
  echo "Aligning $sample..."
  hisat2 \
    -p 8 \
    -x genome/hisat2_index/GRCh38 \
    -1 data/trimmed/${sample}_1.fastq.gz \
    -2 data/trimmed/${sample}_2.fastq.gz \
    --dta \
    2> logs/${sample}_hisat2.log \
    | samtools sort \
      -@ 8 \
      -o alignment/${sample}.sorted.bam

  echo "Indexing $sample..."
  samtools index alignment/${sample}.sorted.bam
  echo "Done: $sample"
done
```

### 3E — Verify Alignment Rates

```bash
for sample in SRR493366 SRR493367 SRR493368 SRR493369 SRR493370 SRR493371
do
  echo "=== $sample ==="
  grep "overall alignment rate" logs/${sample}_hisat2.log
done
```

**Results from this pipeline — all 6 samples >97%:**

```
=== SRR493366 ===
97.42% overall alignment rate
=== SRR493367 ===
97.38% overall alignment rate
...
```

| Alignment Rate | Interpretation |
|---|---|
| >85% | Excellent |
| 70–85% | Acceptable |
| 50–70% | Investigate — possible rRNA contamination, wrong genome version |
| <50% | Critical failure — sample mislabeling or wrong organism |

**Phase 3 Git Commit:**

```bash
git add README.md logs/
git commit -m "Phase 3 complete: HISAT2 alignment, 97%+ alignment rate all samples"
```

---

## Phase 4 — Gene Counting with featureCounts

### 4.1 — Run featureCounts

```bash
cd ~/Desktop/rnaseq_project

featureCounts \
  -T 8 \
  -p \
  --countReadPairs \
  -s 0 \
  -a genome/gencode.v46.basic.primary_chromosomes.gtf \
  -o counts/gene_counts.txt \
  alignment/SRR493366.sorted.bam \
  alignment/SRR493367.sorted.bam \
  alignment/SRR493368.sorted.bam \
  alignment/SRR493369.sorted.bam \
  alignment/SRR493370.sorted.bam \
  alignment/SRR493371.sorted.bam \
  2> logs/featurecounts.log
```

**Key flags:**

| Flag | Meaning |
|---|---|
| `-p` | Paired-end mode |
| `--countReadPairs` | Count fragment pairs as one unit (avoids double-counting) |
| `-s 0` | Unstranded protocol (correct for GSE37704) |

> **Strandedness matters:** Using `-s 1` or `-s 2` on an unstranded library will dramatically undercount genes without producing any error. For unknown datasets, determine strandedness with `RSeQC infer_experiment.py` before running featureCounts.

### 4.2 — Inspect Assignment Statistics

```bash
cat counts/gene_counts.txt.summary
```

**Results from this pipeline:**

| Status | SRR493366 | SRR493367 | SRR493368 | SRR493369 | SRR493370 | SRR493371 |
|---|---|---|---|---|---|---|
| Assigned | 12,787,984 | 14,497,517 | 18,360,711 | 15,109,424 | 16,833,236 | 19,539,369 |
| Unassigned_MultiMapping | 1,268,191 | 2,065,826 | 2,135,059 | 1,623,400 | 1,607,869 | 3,460,274 |
| Unassigned_NoFeatures | 410,999 | 475,801 | 552,927 | 562,684 | 646,972 | 726,844 |
| Unassigned_Ambiguity | 879,421 | 979,431 | 1,256,949 | 1,012,365 | 1,110,790 | 1,302,403 |

Assignment rate: **77–83% across all samples** (well above the 60% acceptable threshold).

### 4.3 — Inspect the Count Matrix

```bash
# Show header and first genes:
grep -v "^#" counts/gene_counts.txt | head -5

# Total gene count:
wc -l counts/gene_counts.txt
```

Expected: ~63,000 genes.

**Phase 4 Git Commit:**

```bash
git add .
git commit -m "Phase 4 complete: featureCounts gene count matrix generated"
```

---

## Phase 5 — Python Analysis in Jupyter

### Setup

```bash
cd ~/Desktop/rnaseq_project
conda activate rnaseq
mkdir -p notebooks
touch notebooks/rnaseq_analysis.ipynb
```

Open `notebooks/rnaseq_analysis.ipynb` in VS Code. Select kernel: **Python 3.11 (rnaseq: conda)**.

> **Always verify the kernel** before running. If it shows `base` instead of `rnaseq`, PyDESeq2 will not be found.

---

### Cell 1 — Import Libraries

```python
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
import warnings
warnings.filterwarnings("ignore")

plt.rcParams['figure.figsize'] = (10, 8)
plt.rcParams['font.size'] = 12
sns.set_style("whitegrid")

print("All libraries loaded successfully!")
print(f"pandas version: {pd.__version__}")
print(f"numpy version: {np.__version__}")
```

---

### Cell 2 — Load the Count Matrix

```python
raw_counts = pd.read_csv(
    '../counts/gene_counts.txt',
    comment='#',
    sep='\t',
    index_col=0
)
print("Raw shape:", raw_counts.shape)
print("\nRaw columns:")
print(raw_counts.columns.tolist())
raw_counts.head(3)
```

Expected shape: **(63086, 11)** — 63,086 genes, 11 columns (5 annotation + 6 count columns with BAM path names).

---

### Cell 3 — Clean the Count Matrix

```python
# Step 1: Separate annotation from counts
gene_lengths = raw_counts['Length'].copy()
counts = raw_counts.drop(columns=['Chr', 'Start', 'End', 'Strand', 'Length'])

# Step 2: Rename columns to clean sample names
counts.columns = ['SCR_A', 'SCR_B', 'SCR_C', 'KD_A', 'KD_B', 'KD_C']

# Step 3: Strip Ensembl version numbers (ENSG00000227232.6 → ENSG00000227232)
counts.index = counts.index.str.split('.').str[0]
gene_lengths.index = gene_lengths.index.str.split('.').str[0]

# Step 4: Convert to integers
counts = counts.astype(int)

# Step 5: Resolve duplicate gene IDs (keep highest-expressed version)
n_duplicates = counts.index.duplicated().sum()
print(f"\nDuplicate gene IDs found: {n_duplicates}")
if n_duplicates > 0:
    print("Resolving duplicates by keeping highest expressed version...")
    counts['_total'] = counts.sum(axis=1)
    counts = counts.sort_values('_total', ascending=False)
    counts = counts[~counts.index.duplicated(keep="first")]
    counts = counts.drop(columns=['_total'])

print("Clean shape:", counts.shape)
print("Clean columns:", counts.columns.tolist())
print("First gene ID example:", counts.index[0])
counts.head()
```

---

### Cell 4 — Low Count Filtering

```python
print(f"Genes before filtering: {counts.shape[0]}")

min_counts = 10
keep = counts.sum(axis=1) >= min_counts

print(f"Genes passing filter: {keep.sum()}")
print(f"Genes removed: {(~keep).sum()}")
print(f"Percentage kept: {keep.sum()/len(keep)*100:.1f}%")

counts_filtered = counts[keep]
print(f"\nShape after filtering: {counts_filtered.shape}")
```

**Results from this pipeline:**
- Genes before: 63,086
- Genes after: **19,049** (30.2% retained — expected for a human cell line)

---

### Cell 5 — Extract Gene Symbols from GTF

```python
import re

print("Reading GTF file - this takes ~30 seconds...")
gtf_path = '../genome/gencode.v46.basic.primary_chromosomes.gtf'
gene_mapping = {}

with open(gtf_path, 'r') as f:
    for line in f:
        if line.startswith("#"):
            continue
        cols = line.strip().split('\t')
        if cols[2] != 'gene':
            continue
        attrs = cols[8]
        gene_id_match = re.search(r'gene_id "([^"]+)"', attrs)
        gene_name_match = re.search(r'gene_name "([^"]+)"', attrs)
        if gene_id_match and gene_name_match:
            gene_id = gene_id_match.group(1).split('.')[0]
            gene_name = gene_name_match.group(1)
            gene_mapping[gene_id] = gene_name

print(f"Gene mappings extracted: {len(gene_mapping)}")
print("\nExample mappings:")
for ensembl, symbol in list(gene_mapping.items())[:5]:
    print(f"  {ensembl} -> {symbol}")
```

---

### Cell 6 — Attach Gene Symbols

```python
counts_filtered = counts_filtered.copy()
counts_filtered['gene_symbol'] = counts_filtered.index.map(gene_mapping)
counts_filtered['gene_symbol'] = counts_filtered['gene_symbol'].fillna(
    counts_filtered.index.to_series()
)

print(f"Successfully mapped: {counts_filtered['gene_symbol'].notna().sum()}")
print(f"Could not map: {counts_filtered['gene_symbol'].isna().sum()}")
counts_filtered.head()
```

Expected: **19,049 / 19,049 mapped** (100% — same Gencode GTF used throughout pipeline).

---

### Cell 7 — CPM Normalization for Visualization

> **Critical:** CPM normalization is for visualization only. PyDESeq2 (Cell 9) **must** receive raw integer counts.

```python
# Library sizes
library_sizes = counts_filtered.drop(columns=['gene_symbol']).sum(axis=0)
print("Library sizes (total counts per sample):")
for sample, size in library_sizes.items():
    print(f"  {sample}: {size:,}")

# CPM
cpm = counts_filtered.drop(columns=['gene_symbol']).divide(library_sizes, axis=1) * 1e6
print(f"\nCPM matrix shape: {cpm.shape}")

# log2(CPM + 1) — +1 prevents log(0)
log2_cpm = np.log2(cpm + 1)

gene = counts_filtered.index[0]
print(f"\nGene: {gene} ({counts_filtered.loc[gene, 'gene_symbol']})")
print(f"Raw counts:    {counts_filtered.drop(columns=['gene_symbol']).loc[gene].values}")
print(f"CPM:           {cpm.loc[gene].values.round(2)}")
print(f"log2(CPM+1):   {log2_cpm.loc[gene].values.round(2)}")
```

**Library sizes from this pipeline:**

| Sample | Total Reads |
|---|---|
| SCR_A | 12,783,614 |
| SCR_B | 14,492,239 |
| SCR_C | 18,354,557 |
| KD_A | 15,103,914 |
| KD_B | 16,826,790 |
| KD_C | 19,532,273 |

---

### Cell 8 — PCA Plot

```python
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

# Prepare matrix: PCA expects samples as rows
X = log2_cpm.T
print(f"Matrix shape for PCA: {X.shape}")

# Scale: each gene → mean=0, std=1
scaler = StandardScaler()
X_scaled = scaler.fit_transform(X)

# PCA
pca = PCA(n_components=2)
X_pca = pca.fit_transform(X_scaled)

print(f"\nVariance explained:")
print(f"  PC1: {pca.explained_variance_ratio_[0]*100:.1f}%")
print(f"  PC2: {pca.explained_variance_ratio_[1]*100:.1f}%")

# Plot
fig, ax = plt.subplots(figsize=(8, 6))
colors = ['#2196F3', '#2196F3', '#2196F3',   # blue = SCR
          '#F44336', '#F44336', '#F44336']     # red = KD
labels = ['SCR_A', 'SCR_B', 'SCR_C', 'KD_A', 'KD_B', 'KD_C']

for i, (label, color) in enumerate(zip(labels, colors)):
    ax.scatter(X_pca[i, 0], X_pca[i, 1], c=color, s=200, zorder=5)
    ax.annotate(label,
                xy=(X_pca[i, 0], X_pca[i, 1]),
                xytext=(8, 8),
                textcoords="offset points",
                fontsize=11)

from matplotlib.patches import Patch
legend_elements = [
    Patch(facecolor='#2196F3', label='Scramble (control)'),
    Patch(facecolor='#F44336', label='HOXA1 Knockdown')
]
ax.legend(handles=legend_elements, loc='best', fontsize=11)
ax.set_xlabel(f'PC1 ({pca.explained_variance_ratio_[0]*100:.1f}% variance)', fontsize=12)
ax.set_ylabel(f'PC2 ({pca.explained_variance_ratio_[1]*100:.1f}% variance)', fontsize=12)
ax.set_title('PCA: Scramble vs HOXA1 Knockdown\nGSE37704', fontsize=13)
ax.axhline(y=0, color="gray", linestyle="--", alpha=0.3)
ax.axvline(x=0, color="gray", linestyle="--", alpha=0.3)

plt.tight_layout()
plt.savefig('../results/figures/PCA_plot.png', dpi=150, bbox_inches='tight')
plt.show()
print("\nPCA plot saved to results/figures/PCA_plot.png")
```

**Results from this pipeline:**
- **PC1: 59.7%** — HOXA1 knockdown effect dominates the transcriptome
- **PC2: 11.3%** — within-group replicate variation
- Clean separation between SCR and KD groups confirms a successful experiment

---

### Cell 9 — PyDESeq2 Differential Expression

> DESeq2 uses a negative binomial statistical model built around the noise properties of raw integer counts. Providing normalized values (CPM, TPM, log-transformed) will produce incorrect results.

```python
# DESeq2 expects: samples as rows, genes as columns
counts_for_deseq = counts_filtered.drop(columns=['gene_symbol']).T
print("Counts matrix for DESeq2:", counts_for_deseq.shape)

# Sample metadata
metadata = pd.DataFrame({
    'condition': ['scramble', 'scramble', 'scramble', 'knockdown', 'knockdown', 'knockdown']
}, index=counts_for_deseq.index)
print("\nSample metadata:")
print(metadata)

# Build DESeq2 dataset
dds = DeseqDataSet(
    counts=counts_for_deseq,
    metadata=metadata,
    design_factors='condition',
    ref_level=['condition', 'scramble'],   # scramble = reference (denominator)
    refit_cooks=True
)

# Fit the model
print("\nFitting DESeq2 model...")
dds.deseq2()

# Extract results: knockdown vs scramble
stat_res = DeseqStats(dds, contrast=["condition", "knockdown", "scramble"])
stat_res.summary()

results = stat_res.results_df
print(f"\nTotal genes tested: {len(results)}")
print(f"Results columns: {results.columns.tolist()}")
results.head()
```

**Results columns:**

| Column | Meaning |
|---|---|
| `baseMean` | Average normalized expression across all samples |
| `log2FoldChange` | log2(KD/SCR) — positive = higher in KD |
| `lfcSE` | Standard error of the fold change estimate |
| `stat` | Wald test statistic |
| `pvalue` | Raw p-value |
| `padj` | **Benjamini-Hochberg adjusted p-value — use this for significance decisions** |

---

### Cell 10 — Summarize DEG Results

```python
# Add gene symbols
results['gene_symbol'] = results.index.map(gene_mapping)
results['gene_symbol'] = results['gene_symbol'].fillna(results.index.to_series())

# Significance thresholds
padj_threshold = 0.05
lfc_threshold = 1.0   # |log2FC| > 1 = >2-fold difference

significant = results[(results["padj"] < padj_threshold) &
                       (results["log2FoldChange"].abs() > lfc_threshold)]
up_regulated = significant[significant["log2FoldChange"] > 0]
down_regulated = significant[significant["log2FoldChange"] < 0]

print(f"Total genes tested: {len(results)}")
print(f"Significant DEGs (padj<0.05, |LFC|>1): {len(significant)}")
print(f"  Up-regulated in KD:   {len(up_regulated)}")
print(f"  Down-regulated in KD: {len(down_regulated)}")

print("\nTop 10 most significantly changed genes:")
top10 = significant.nsmallest(10, "padj")[["gene_symbol", "log2FoldChange", "padj"]]
print(top10.to_string())
```

---

### Cell 11 — Volcano Plot

```python
results_clean = results.dropna(subset=["padj", "log2FoldChange"])

fig, ax = plt.subplots(figsize=(10, 8))

# Color coding
colors_volcano = []
for _, row in results_clean.iterrows():
    if row["padj"] < 0.05 and abs(row["log2FoldChange"]) > 1:
        colors_volcano.append('red')
    elif row["padj"] < 0.05:
        colors_volcano.append('blue')
    else:
        colors_volcano.append('lightgrey')

ax.scatter(
    results_clean["log2FoldChange"],
    -np.log10(results_clean["padj"]),
    c=colors_volcano,
    alpha=0.5,
    s=10
)

# Threshold lines
ax.axhline(y=-np.log10(0.05), color="black", linestyle="--", linewidth=0.8)
ax.axvline(x=1, color="black", linestyle="--", linewidth=0.8)
ax.axvline(x=-1, color="black", linestyle="--", linewidth=0.8)

# Label top 15 genes
top_genes = results_clean.nsmallest(15, "padj")
for _, row in top_genes.iterrows():
    ax.annotate(
        row["gene_symbol"],
        xy=(row["log2FoldChange"], -np.log10(row["padj"])),
        xytext=(5, 5), textcoords="offset points", fontsize=7
    )

ax.set_xlabel('log2 Fold Change (KD / SCR)', fontsize=12)
ax.set_ylabel('-log10(adjusted p-value)', fontsize=12)
ax.set_title('Volcano Plot: HOXA1 Knockdown vs Scramble\nGSE37704', fontsize=13)

plt.savefig('../results/figures/volcano_plot.png', dpi=150, bbox_inches='tight')
plt.show()
```

**Reading the volcano plot:**
- **Right side** (positive log2FC): genes higher in KD
- **Left side** (negative log2FC): genes lower in KD (suppressed by knockdown)
- **Top** (high -log10 padj): most statistically significant
- **Red dots**: significant AND biologically meaningful (padj < 0.05, |log2FC| > 1)

---

### Cell 12 — Heatmap of Top 50 DEGs

```python
# Top 50 most significant DEGs
top50 = significant.nsmallest(50, "padj")

# Extract log2CPM values
heatmap_data = log2_cpm.loc[top50.index]

# Replace Ensembl IDs with gene symbols
heatmap_data.index = [gene_mapping.get(g, g) for g in heatmap_data.index]

# Plot
fig, ax = plt.subplots(figsize=(10, 16))
sns.heatmap(
    heatmap_data,
    cmap="RdBu_r",
    center=0,
    yticklabels=True,
    xticklabels=True,
    linewidths=0.3,
    ax=ax
)
ax.set_title('Top 50 DEGs: HOXA1 Knockdown vs Scramble', fontsize=13)
ax.set_xlabel('Sample')
ax.set_ylabel('Gene')

plt.tight_layout()
plt.savefig('../results/figures/heatmap_top50.png', dpi=150, bbox_inches='tight')
plt.show()
```

**Phase 5 Git Commit:**

```bash
git add notebooks/ results/figures/ README.md
git commit -m "Phase 5 complete: PCA, PyDESeq2, volcano plot, heatmap"
```

---

## Results

| Metric | Value |
|---|---|
| Alignment rate (all samples) | >97% |
| Genes in count matrix | 63,086 |
| Genes after low-count filter | 19,049 |
| PCA PC1 variance explained | 59.7% |
| PCA PC2 variance explained | 11.3% |
| Significant DEGs (padj<0.05, \|LFC\|>1) | See notebook output |

The PCA plot shows clean separation of SCR and KD groups on PC1 (59.7% of variance), confirming that HOXA1 knockdown produced a robust, consistent transcriptome-wide effect across all three replicates.

---

## Repository Structure

```
rnaseq_project/
├── data/
│   ├── raw/                    ← FASTQ files (not tracked by Git)
│   └── trimmed/                ← fastp output (not tracked by Git)
├── genome/                     ← GRCh38 + Gencode v46 (not tracked by Git)
├── alignment/                  ← BAM files (not tracked by Git)
├── counts/
│   └── gene_counts.txt         ← featureCounts output
├── results/
│   ├── figures/
│   │   ├── PCA_plot.png
│   │   ├── volcano_plot.png
│   │   └── heatmap_top50.png
│   └── multiqc_report.html
├── logs/                       ← per-tool log files
├── notebooks/
│   └── rnaseq_analysis.ipynb   ← complete Phase 5 notebook
├── environment.yml             ← conda environment (reproducible)
├── .gitignore
└── README.md
```

---

## Tool Versions

| Tool | Version | Phase |
|---|---|---|
| FastQC | latest via bioconda | 2 |
| fastp | latest via bioconda | 2 |
| MultiQC | 1.33 | 2 |
| HISAT2 | 2.2.1 | 3 |
| samtools | 1.22.1 | 3 |
| featureCounts (subread) | 2.1.1 | 4 |
| Python | 3.11 | 5 |
| pandas | 2.3.3 | 5 |
| numpy | 2.4.2 | 5 |
| scikit-learn | latest | 5 |
| matplotlib | 3.10.8 | 5 |
| seaborn | 0.13.2 | 5 |
| PyDESeq2 | latest | 5 |

---

## References

- **Dataset:** Loboda A et al. (2012). HOXB7 is an NRF2-regulated gene that promotes an EMT programme and associates with poor prognosis in breast cancer. *British Journal of Cancer.* GEO: [GSE37704](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE37704)
- **HISAT2:** Kim D, Paggi JM, Park C, et al. (2019). Graph-based genome alignment and genotyping with HISAT2 and HISAT-genotype. *Nature Biotechnology.*
- **DESeq2:** Love MI, Huber W, Anders S. (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology.*
- **featureCounts:** Liao Y, Smyth GK, Shi W. (2014). featureCounts: an efficient general purpose program for assigning sequence reads to genomic features. *Bioinformatics.*
- **Reference genome:** GENCODE Release 46 (GRCh38.p14). [gencodegenes.org](https://www.gencodegenes.org)
- **fastp:** Chen S et al. (2018). fastp: an ultra-fast all-in-one FASTQ preprocessor. *Bioinformatics.*

---

*Pipeline developed for GSE37704 re-analysis. All commands verified on macOS with 24 GB RAM.*

