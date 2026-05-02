# 🔧 Troubleshooting & Optimization

## Profile-based Homolog Discovery (PHD)

Issues during HMM-based sequence retrieval are often related to parameter choice, input formatting, or environment configuration.

### Common issues

- **No sequences recovered in the output FASTA**  
  This usually indicates a mismatch between identifiers. Ensure that FASTA record IDs correspond exactly to the values in the `target` column of the HMMER output (i.e., the first token before any whitespace in the header).

- **Too many hits or too few/no hits detected**  
  Adjust stringency parameters as needed:
  - `--e_seq`
  - `--e_dom`
  - `--min_query_cov`  

  Always reassess the quality and representativeness of the HMM profile used.

- **Unexpected recovery of single-domain sequences**  
  This is typically controlled by domain filters. Check:
  - `--min_domains`  
    (e.g., setting `TMP-TENI=0` allows partial/domain-only matches)

- **`hmmsearch` not found / HMMER not available**  
  Confirm that HMMER is installed and accessible in your environment (`PATH`).  
  Running the workflow in a Linux or WSL environment is recommended.

---

## Phylogenetic Reconstruction (PR)

Errors at this stage are usually related to sequence formatting, alignment quality, or metadata consistency.

### Common issues

- **Sequences have different lengths when generating PHYLIP files**  
  The input FASTA is not a valid multiple sequence alignment.  
  Align sequences first (e.g., with MAFFT).

- **No records found in FASTA input**  
  Verify that the input file is not empty and that sequences are correctly formatted.

- **Issues with sequence names in downstream analyses**  
  Replace whitespace and problematic characters using:
  ```
  --sanitize_ids
  ```

---

## Optional Adjustment Step

Additional steps involving renaming and API queries may introduce specific issues.

### Common issues

- **Connection errors or failed API requests**  
  Confirm that external services (e.g., UniProt REST API) are accessible.

- **Invalid or missing UniProt accessions**  
  Check FASTA headers and query IDs to ensure valid and correctly formatted accessions.

- **Slow execution with large datasets**  
  Runtime may increase substantially. Consider:
  - Subsampling datasets  
  - Parallelization  

- **Duplicate or ambiguous sequence identifiers**  
  Inspect the output FASTA for repeated or non-unique species codes and adjust naming.

  Example naming strategy:
  ```python
  return genus[:2] + species[:3]
  ```

  ```
  Oryza glumipatula → P_Orglu-GeneName  
  Oryza glaberrima → P_Orgla-GeneName
  ```

- **Missing required columns in annotation tables**  
  Ensure that the TSV file contains the exact headers:
  - `FASTA_ID`
  - `Species_Name`

- **Mismatch between FASTA_ID and FASTA headers**  
  Ensure consistency between identifier columns and FASTA headers  
  (e.g., UniProt accession or first token).

- **Incorrect species classification or unexpected grouping (e.g., "Other")**  
  Check whether `Species_Name` values are correctly formatted and recognized by UniProt.

---

## Regulatory Sequence Analyses (RSA)

Riboswitch detection issues are commonly associated with missing tools, incorrect inputs, or inappropriate thresholds.

### Common issues

- **`cmsearch` not found**  
  Confirm that Infernal is installed and the conda environment is activated (Section 3.1C).

- **No records found in FASTA input**  
  Verify that the input file is not empty and correctly formatted.

- **Issues with sequence names in downstream analyses**  
  Use:
  ```
  --sanitize_ids
  ```

- **No FASTA files detected in `--seqdir`**  
  Ensure supported extensions:
  ```
  .fa, .faa, .fasta, .fa.gz, .fasta.gz
  ```

- **Zero hits across all samples**  
  Often caused by missing untranslated regions (UTRs).  
  Riboswitch detection requires UTR-containing sequences, not CDS-only inputs.

  Possible solutions:
  - Use a more permissive threshold:
    ```
    --cut_tc
    ```
  - Confirm covariance model indexing (e.g., presence of `RF00059.cm.i1f`)

- **Unexpected hits in known negative groups (e.g., seed plants)**  
  Evaluate hit reliability:
  - Compare scores to GA threshold  
  - Inspect model coverage  
  - Check `utr_context` in `hits_annotated.tsv`  

  Hits within coding regions are less likely to be functional riboswitches.

- **Known positives not detected using `--cut_ga`**  
  - Use `--cut_tc`  
  - Verify sufficient UTR context:
    - **5′-UTR species (e.g., chlorophytes):** ≥1500 bp upstream  
    - **3′-UTR species (e.g., embryophytes):** ≥1500 bp downstream  
