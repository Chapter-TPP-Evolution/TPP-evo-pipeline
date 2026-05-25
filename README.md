# TPP Evolution Pipeline

> An integrative bioinformatics workflow for evolutionary reconstruction of the thiamine biosynthesis pathway

**Authors:**  Naiara A. de Toledo (Universidade of São Paulo), Marie-Anne Van Sluys (Universidade of São Paulo) and Henrique M. Dias (South Dakota State University) 
**Universities:** University of São Paulo (USP) and South Dakota State University (SDSU)  
**Last Updated:** March 2026

---

## Overview

This pipeline provides a reproducible, modular workflow for analyzing the evolutionary history of thiamine (Vitamin B1) biosynthesis genes and riboswitches across diverse organisms. It combines:

- **HMMER searches** against UniProt protein databases
- **RNA covariance model searches** (Infernal/cmsearch) for TPP riboswitch detection
- **Phylogenetic sequence preparation** and formatting
- **UniProt-based sequence annotation** for tree visualization

This toolkit is designed for researchers investigating:
- Thiamine biosynthesis pathway evolution
- Riboswitch distribution and function
- Comparative genomics of metabolic pathways
- Building species-specific phylogenetic datasets

---
## Documentation

- Hardware requirements: [`hardware_requirements.md`](hardware_requirements.md)  
- Software and dependencies: [`software_tools.md`](software_tools.md)
- Troubleshooting: [`troubleshooting_optimization.md`](troubleshooting_optimization.md)

## Pipeline Scripts

All scripts are located in the `scripts/` directory and should be executed in the following order:

---

### 1. **hmmer_query_to_fasta_multi_v3.py** (Step 1)
Runs HMMER homology searches of a query HMM profile against multiple protein databases.

**Input:**
- Query HMM profile(s) (e.g., THIC.hmm, THI4.hmm)
- Protein databases in FASTA format (UniProt or custom)

**Output:**
- Per-database tabular reports (tblout, domtblout)
- Filtered FASTA file with sequences passing cutoff criteria
- Run parameters for reproducibility

**Key Features:**
- Multi-database support (auto-detect or hard-coded list)
- Configurable E-value thresholds and coverage filters
- Domain and sequence-level filtering

**Usage Example:**
```bash
python scripts/hmmer_query_to_fasta_multi_v3.py \
  --hmm queries/THIC.hmm \
  --db_dir Databases/uniprot_fasta \
  --outdir results/01_hmmer \
  --cpu 8 \
  --e_seq 1e-10 \
  --e_dom 1e-6 \
  --min_query_cov 0.70
```

---

### 2. **rename_uniprot.py** (Step 2 — Optional)
Renames and annotates FASTA sequences with organism and taxonomic information retrieved from UniProt.

**Input:**
- FASTA file with UniProt accession numbers (output from Step 1)
- UniProt XML metadata files (optional; required only if you want automated taxonomic classification)

**Output:**
- Renamed FASTA file with standardized headers
- TSV annotation table (organism, kingdom, group)

**Taxonomic Groups Assigned:**
- Archaea
- Bacteria
- Fungi
- Plants and Algae
- Metazoa

**Output Header Format:**
```
>[GROUP]_[SPECIES_CODE]_[GENE_NAME]
```

**Usage Example:**
```bash
python scripts/rename_uniprot.py \
  --input results/01_hmmer/THI1__allDB__filtered.faa \
  --output results/02_renamed.fasta \
  --gene THI1 \
  --tsv results/02_annotations.tsv
```

**Optional Parameters:**
- `--metadata_tsv`: TSV file with additional metadata (columns: FASTA_ID, Species_Name)

**When to Skip:** If you don't need organism/taxonomic information in sequence headers, skip this step.

---

### 3. **fasta_to_phylip.py** (Step 3)
Converts multiple sequence alignments (MSAs) from FASTA to PHYLIP-relaxed format for phylogenetic analysis.

**Input:**
- Multiple sequence alignment in FASTA format (from Step 2 or Step 1)

**Output:**
- PHYLIP-relaxed format alignment (.phy)
- Optional conversion report

**Why PHYLIP-relaxed?**
- Preserves long sequence identifiers (classic PHYLIP truncates to 10 characters)
- Compatible with modern phylogenetic software (PhyML, IQTree, RAxML)
- Recommended for publication-quality phylogenetic analyses

**Usage Example:**
```bash
python scripts/fasta_to_phylip.py \
  --input results/03_aligned.fasta \
  --output results/03_aligned.phy
```

**Optional Parameters:**
- `--report`: Generate a text conversion report with sequence count and alignment length
- `--sanitize_ids`: Replace whitespace in sequence IDs with underscores

**Advanced Usage with Report:**
```bash
python scripts/fasta_to_phylip.py \
  --input results/03_aligned.fasta \
  --output results/03_aligned.phy \
  --report results/03_conversion_report.txt \
  --sanitize_ids
```

---

### 4. **run_riboswitch_detection.py** (Step 4)
Detects TPP riboswitches (RF00059) in genomic or transcriptomic sequences using Infernal cmsearch.

**Input:**
- Query FASTA files (must include UTR regions)
- RF00059.cm covariance model (from Rfam)

**Output:**
- Per-sample cmsearch results (tblout, full report)
- Consolidated TSV with all hits
- UTR context annotation (5'-UTR, 3'-UTR, or gene body)
- Human-readable summary with validation metrics

**Key Features:**
- Structural RNA detection using covariance models
- Automatic UTR region assessment
- Optional validation mode (compare against known positives/negatives)
- Computes sensitivity and specificity

**Usage Example:**
```bash
python scripts/run_riboswitch_detection.py \
  --seqdir results/01_hmmer/ \
  --outdir results/04_cmsearch/ \
  --cm cm_profiles/RF00059.cm \
  --cpu 8 \
  --cut_ga \
  --upstream 1500
```

**Threshold Options (mutually exclusive):**
- `--cut_ga`: Use Rfam gathering threshold (default; recommended, more stringent)
- `--cut_tc`: Use Rfam trusted cutoff (more permissive)

**With Validation:**
```bash
python scripts/run_riboswitch_detection.py \
  --seqdir results/01_hmmer/ \
  --outdir results/04_cmsearch/ \
  --cm cm_profiles/RF00059.cm \
  --positives Creinhardtii,Vcarteri,Ppatens \
  --negatives Athaliana,Osativa,Zmays
```

---

## Project Structure

```
TPP_evo_pipeline/
├── README.md                                 # This file
│
├── scripts/
│   ├── hmmer_query_to_fasta_multi_v3.py     # Step 1: HMMER search & extraction
│   ├── rename_uniprot.py                     # Step 2 (Optional): UniProt annotation
│   ├── fasta_to_phylip.py                    # Step 3: FASTA → PHYLIP conversion
│   └── run_riboswitch_detection.py           # Step 4: TPP riboswitch detection
│
├── Databases/
│   ├── Reference Proteomes Used in This Study.md  # Reference proteome documentation
│   └── uniprot_fasta/                              # Downloaded UniProt FASTA files (organized by taxonomy)
│       ├── uniprot_bacteria.fasta
│       ├── uniprot_archaea.fasta
│       ├── uniprot_fungi.fasta
│       ├── uniprot_plants_and_algae.fasta
│       └── uniprot_metazoa.fasta
│
└── envs/
    ├── evo_thiamine_env_linux.yml           # Linux/HPC conda environment
    └── evo_thiamine_env_macOs.yml           # macOS conda environment
```

---

## Installation

### Requirements

- **Python:** ≥ 3.9
- **HMMER:** ≥ 3.4
- **Infernal:** ≥ 1.1.4
- **Biopython, Pandas** (for sequence processing)
- **RF00059.cm** from Rfam (pressed with cmpress)

### Option 1: Conda (Recommended)

```bash
# Create environment from file
conda env create -f envs/evo_thiamine_env_linux.yml

# Activate environment
conda activate evo_thiamine_env
```

**Included Packages:**
- biopython=1.85
- hmmer=3.4
- infernal=1.1.5
- iqtree=3.0.1
- mafft=7.526
- cd-hit=4.8.1
- and dependencies

### Option 2: Manual Installation

```bash
# Install bioinformatics tools
conda install -c bioconda hmmer infernal iqtree mafft cd-hit biopython pandas

# Or on Linux/HPC:
apt-get install hmmer infernal
```

### Option 3: Docker (Future)

A Dockerfile may be available for reproducible containerized execution. Check for `Dockerfile` in the repository.

---

## Setting up Databases

### Organizing UniProt Reference Proteomes

Before running the pipeline, you need to download and organize protein sequence databases into the `Databases/uniprot_fasta/` directory.

**Step 1: Identify Your Target Proteomes**

Refer to [Databases/Reference Proteomes Used in This Study.md](Databases/Reference%20Proteomes%20Used%20in%20This%20Study.md) for a curated list of UniProt proteome accession numbers organized by taxonomic group (Bacteria, Fungi, Plants and Algae, Metazoa, Archaea).

**Step 2: Download FASTA Files**

For each proteome, download the FASTA format file from UniProt. There are several options:

**Option A: Manual Download (Web Interface)**

1. Go to the proteome's UniProt page (e.g., https://www.uniprot.org/proteomes/UP000001429)
2. Click **Download** → Select **Format: FASTA** → Download
3. Save to `Databases/uniprot_fasta/`

**Option B: Command Line (Automated)**

```bash
# Example: Download Candida albicans proteome
wget -O Databases/uniprot_fasta/uniprot_fungi.fasta \
  'https://rest.uniprot.org/uniprotkb/stream?query=proteome:UP000001429&format=fasta'

# For multiple proteomes, adapt the proteome ID (e.g., UP000001429 for Candida)
```

Consult [UniProt REST API documentation](https://www.uniprot.org/help/api) for advanced queries.

**Step 3: Organize Files by Taxonomic Group**

Organize downloaded FASTA files into logically grouped files. Recommended naming:

```
Databases/uniprot_fasta/
├── uniprot_bacteria.fasta           # All bacterial proteomes
├── uniprot_archaea.fasta            # All archaeal proteomes
├── uniprot_fungi.fasta              # All fungal proteomes
├── uniprot_plants_and_algae.fasta   # All plant and algae proteomes
└── uniprot_metazoa.fasta            # All animal proteomes
```

To combine multiple FASTA files:

```bash
# Concatenate multiple proteome downloads into one file
cat proteome_1.fasta proteome_2.fasta > Databases/uniprot_fasta/uniprot_bacteria.fasta
```

**Step 4: (Optional) Enrich Databases with Additional Sources**

You are not limited to UniProt! The pipeline supports any FASTA format database:

- **Custom proteomes** from your own research
- **Alternative databases**: NCBI RefSeq, IMG/VR, or other repositories
- **Merged datasets**: Combine UniProt with other sources for comprehensive coverage

Simply place your FASTA files in `Databases/uniprot_fasta/` and adjust the `--db_dir` parameter accordingly.

**Example: Mix UniProt and Custom Data**

```bash
Databases/uniprot_fasta/
├── uniprot_bacteria.fasta       # From UniProt
├── custom_thermophiles.fasta    # Your own data
└── refseq_archaea.fasta         # From NCBI RefSeq
```

The HMMER search will process all files in the directory automatically.

---

## Quick Start Workflow

### Step 1: Run HMMER Search
```bash
python scripts/hmmer_query_to_fasta_multi_v3.py \
  --hmm queries/THI1.hmm \
  --db_dir Databases/uniprot_fasta \
  --outdir results/01_hmmer
```

### Step 2: Annotate with UniProt Information (Optional)
```bash
python scripts/rename_uniprot.py \
  --input results/01_hmmer/THI1__allDB__filtered.faa \
  --output results/02_renamed.fasta \
  --gene THI1 \
  --tsv results/02_annotations.tsv
```

*Skip this step if you don't need organism/taxonomic information.*

### Step 3: Align and Convert to PHYLIP Format
```bash
# Multiple sequence alignment (using MAFFT)
mafft --auto results/02_renamed.fasta > results/03_aligned.fasta

# Convert to PHYLIP format
python scripts/fasta_to_phylip.py \
  --input results/03_aligned.fasta \
  --output results/03_aligned.phy
```

### Step 4: Build Phylogenetic Tree
```bash
# Using IQTree
iqtree -s results/03_aligned.phy -m MFP -B 1000 -alrt 1000
```

### Step 5: Detect TPP Riboswitches (Optional)
```bash
python scripts/run_riboswitch_detection.py \
  --seqdir results/01_hmmer/ \
  --outdir results/04_cmsearch/ \
  --cm cm_profiles/RF00059.cm \
  --cpu 8 \
  --cut_ga \
  --upstream 1500
```

---

## Troubleshooting

### Issue: "cmsearch not found"
**Solution:** Ensure Infernal is installed and your conda environment is activated:
```bash
conda activate evo_thiamine_env
cmsearch -h
```

### Issue: "No FASTA files found"
**Solution:** Check file extensions. Supported: `.fa`, `.faa`, `.fasta`, `.fa.gz`, `.fasta.gz`

### Issue: "Zero hits in all samples"
**Possible causes:**
- Input sequences may not include UTR regions
- Try `--cut_tc` for more permissive threshold
- Confirm RF00059.cm was indexed: `ls -la cm_profiles/RF00059.cm.i1f`

### Issue: "FASTA headers don't match target IDs"
**Solution:** Ensure FASTA record IDs are the first token before whitespace (space or tab). Example:
```fasta
>P12345_valid_header
MKVL...
```
NOT:
```fasta
>P12345|Protein Name|OS=Organism
MKVL...
```

### Issue: Very few or no sequences extracted from HMMER
**Solutions:**
- Increase stringency: lower `--e_seq` / `--e_dom`
- Relax coverage thresholds: decrease `--min_query_cov`
- Check that query HMM is of high quality (has sufficient information content)

---

## Citation

If you use this pipeline in your research, please cite:

> Toledo et al. (2026). Evolutionary reconstruction of thiamine biosynthesis pathway: an integrative bioinformatics workflow. *Methods in Enzymology*, Chapter 2, Volume 735:258. DOI: [DOI_PLACEHOLDER]

---

## Contact & Support

**Maintainer:** Henrique M. Dias and Naiara A. de Toledo  
**Email:** henrique.dias@sdstate.edu, naitoledo@usp.br  
**Affiliations:** South Dakota State University (SDSU), University of São Paulo (USP)

For questions, issues, or suggestions, please open an issue on GitHub or contact the maintainer.


---

## Acknowledgments

- Rfam database (covariance models)
- UniProt consortium (protein sequences and metadata)
- HMMER and Infernal developers
- Biopython community
