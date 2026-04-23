# Hardware Requirements by Workflow Step

**Table S1. Recommended hardware specifications for each workflow step.** Minimum requirements reflect the smallest configuration on which each step has been successfully executed. Recommended specifications are advised for routine use with typical dataset sizes. Steps are ordered according to their appearance in the text, and section numbers refer to the corresponding descriptions in the manuscript.

| Step | Section | Minimum RAM | Recommended RAM | CPU Cores | Storage | Notes |
|------|---------|------------|-----------------|-----------|---------|-------|
| **Seed query curation (SQC)** | 3.2 | 4 GB | 8 GB | 1–2 | 10 GB | Minimal; primarily web-based (UniProt/InterPro). Local storage needed for HMM profiles. |
| **HMMER searches (PHD)** | 3.3 | 8 GB | 16–32 GB | 4–8 | 50 GB | Scales with number and size of proteome databases. Individual FASTA files may range from ~100 MB to 2 GB. |
| **MAFFT alignment (PR)** | 3.4 | 8 GB | 32 GB | 8 | 10 GB | L-INS-i mode is memory-intensive for >500 sequences; consider `--auto` for large datasets. |
| **trimAl trimming (PR)** | 3.4 | 2 GB | 4 GB | 1 | 5 GB | Lightweight; no significant hardware constraints for typical dataset sizes. |
| **PhyML tree inference (PR)** | 3.4 | 4 GB | 16–32 GB | 4–8 | 5 GB | Web server option available; local execution recommended for large datasets (>500 sequences). |
| **Infernal cmsearch (RSA)** | 3.5.1 | 4 GB | 8 GB | 4–8 | 5 GB | Full covariance model (`--nohmmonly`) is slower than HMM-only mode but required for accurate riboswitch detection. |

---

## Additional Notes
 **Note 1** For analyses involving >5,000 protein sequences per family, use of an HPC environment is recommended, with at least 32 GB RAM, 16 CPU cores, and ≥100 GB of scratch storage. |
 **Note 2**  Python-based scripts (e.g., using pandas and Biopython) are used across all steps and typically require 4–8 GB RAM, 1–4 CPU cores, and ~5 GB of storage, with minimal memory overhead. |