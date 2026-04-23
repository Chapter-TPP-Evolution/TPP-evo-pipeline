# Software Tools and Environment

**Table S2. Software tools, versions, and purposes used in this workflow.** All tools are freely available for academic use and can be installed via Conda (bioconda channel) unless otherwise indicated.

| Tool | Version | Purpose | Conda Channel | Reference |
|------|---------|---------|----------------|------------|
| **HMMER** | 3.4 | Profile-based homolog discovery (hmmsearch, hmmbuild) | bioconda | Finn et al., 2011 |
| **MAFFT** | 7.526 | Multiple sequence alignment | bioconda | Katoh and Standley, 2013 |
| **trimAl** | 1.5.1 | Automated alignment trimming and column filtering | bioconda | Capella-Gutiérrez et al., 2009 |
| **PhyML** | 3.x | Maximum-likelihood phylogenetic inference with SMS model selection (web server; not included in YAML) | n/a (web server) | Guindon et al., 2010 |
| **Infernal** | 1.1.5 | Covariance model-based RNA structure search (cmsearch, cmpress) | bioconda | Nawrocki and Eddy, 2013 |
| **Python** | 3.9.20 | Core scripting language for all companion scripts | conda-forge | Python Software Foundation |
| **Biopython** | 1.85 | Sequence parsing and alignment I/O (e.g., `fasta_to_phylip.py`) | conda-forge | Cock et al., 2009 |
| **pandas** | 2.3.3 | Tabular data processing (e.g., `hmmer_query_to_fasta_multi_v3.py`) | conda-forge | Proc SciPy |
| **Conda** | ≥23.x | Environment and package manager (required to install environment; not included in YAML) | n/a | Anaconda Inc. |