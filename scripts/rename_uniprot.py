#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
================================================================================
UniProt-based FASTA annotation and renaming for phylogenetic tree visualization
================================================================================

Citation
--------
If you use this script in your work, please cite:

Toledo et al. (2026). Evolutionary reconstruction of thiamine biosynthesis
pathway: an integrative bioinformatics workflow. Methods in Enzymology, Chapter 2, Volume 735:258.
DOI: [DOI_PLACEHOLDER]

------------------------------
University of São Paulo (USP)
South Dakota State University (SDSU)
January 2026


Purpose
-------

This script facilitates the visualization and organization of protein sequences
in phylogenetic trees.

It reads a FASTA file containing UniProt accession numbers, retrieves organism
and taxonomic information from UniProt, and classifies each sequence into major
biological groups:
    Archaea, Cyanobacteria, Bacteria, Plantae, Fungi, or Metazoa.

Based on this information, the script generates standardized sequence names
composed of:
    Group identifier
    Species abbreviation
    User-defined gene name


Based on this information, the script generates standardized sequence names
composed of:
    Group identifier
    Species abbreviation
    User-defined gene name

A TSV file containing the annotations is also generated.

Although optional, this step improves sequence traceability and facilitates the
interpretation of evolutionary relationships in phylogenetic trees.

Inputs
------
FASTA file containing UniProt accessions

Requirements:
- FASTA format
- Headers must contain valid UniProt accession numbers

Optional metadata TSV:
An optional tab-separated metadata file may be provided to override organism names
and supply additional annotations. The file must contain at least:
    FASTA_ID
    Species_Name

If provided, the script matches FASTA headers to FASTA_ID values, uses the
corresponding Species_Name for sequence renaming, and attempts to recover
taxonomic lineage from UniProt based on the species name. Additional metadata
columns are preserved in the output TSV.

User-defined gene name:
The gene name must be specified below and will be appended to all renamed sequences.

--g or --gene      Gene name to append to renamed sequences [REQUIRED]
--i or --input     Input FASTA file [REQUIRED]
--t or --tsv       Output TSV annotation file [REQUIRED]
--o or --output    Output renamed FASTA file [REQUIRED]

Output
------
1) Renamed FASTA file containing taxonomy-aware sequence identifiers
2) TSV annotation file containing:
   UniProt ID
   Organism name
   Taxonomic group
   Newly assigned sequence name
   Additional metadata columns (if provided)

Requirements
------------
Python >= 3.8
Biopython
requests
Internet connection is required to query the UniProt REST API.

Usage
-----
python Rename_uniprot_sequences.py \\
    --gene TH1 \\
    --input r"C:\Examples\multiHMM__allDB__filtered.faa.txt" \\
    --tsv uniprot_annotation_TH1.tsv \\
    --output renamed_sequences_TH1.fasta
Optional metadata TSV usage:
python Rename_uniprot_sequences.py \
    --gene TH1 \
    --input "C:\\Examples\\multiHMM__allDB__filtered.faa.txt" \
    --tsv uniprot_annotation_TH1.tsv \
    --output renamed_sequences_TH1.fasta \
    --"C:\\Examples\\metadata_tsv species_metadata.tsv"
    
================================================================================
Naming Scheme
================================================================================
Sequences are renamed using the format:
    <GroupLetter>_<SpeciesCode>-<GeneName>

GroupLetter:
    A = Archaea
    Cy = Cyanobacteria
    B = Bacteria
    P = Plantae
    F = Fungi
    M = Metazoa  
    O = Other

SpeciesCode:
    First two letters of the genus + first letter of the species

Duplicate names are automatically numbered to ensure uniqueness.

Troubleshooting
---------------
Common issues and how to resolve them:

Connection errors during execution
    Observe error messages or failed API requests.
    Ensure that a stable internet connection is available, as UniProt queries
    require online access.

Invalid or missing UniProt accessions
    Inspect FASTA headers or IDs used in queries.
    Verify that accession numbers are valid and present in the UniProt database.

Slow execution for large datasets
    Monitor runtime when processing many sequences.
    Note that performance may decrease for large datasets, as UniProt API queries
    are performed sequentially.

Duplicate or ambiguous sequence names
    Inspect the output FASTA for repeated species codes (e.g., identical genus/species abbreviations).
    Sequences sharing the same abbreviation are automatically indexed to ensure unique identifiers.

    Example:
    Oryza glumipatula  → P_Org-GeneName
    Oryza glaberrima   → P_Org-GeneName

Required columns not detected
    Confirm that the metadata TSV contains the exact headers:
        FASTA_ID
        Species_Name
    Column names are case-sensitive and must match exactly.

FASTA_ID mismatch with FASTA headers
    Compare FASTA headers with the FASTA_ID column.
    Ensure that FASTA_ID corresponds exactly to the identifier extracted from each FASTA header
    (e.g., UniProt accession or first token).

Species not classified correctly or assigned to "Other"
    Inspect Species_Name values in the metadata TSV and check if they are abbreviated.
    Also verify whether the species name can be recognized by UniProt.
    Use full scientific names (e.g., Arabidopsis thaliana) to ensure correct taxonomic classification.


If necessary, modify the abbreviation rule.
"""


import sys
import csv
import time
import argparse
import requests
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

# ============================================================
# CONSTANTS
# ============================================================

UNIPROT_REST_API_URL = "https://rest.uniprot.org/uniprotkb/[id].json"
UNIPROT_SEARCH_API_URL = "https://rest.uniprot.org/uniprotkb/search"
DELAY = 0.3
REQUEST_TIMEOUT = 30


# ================================================================================
# Functions
# ================================================================================

def parse_arguments():

    parser = argparse.ArgumentParser(
        description="Rename UniProt FASTA sequences with taxonomy information"
    )

    parser.add_argument(
        "-g", "--gene",
        required=True,
        help="Gene name to append to renamed sequences"
    )

    parser.add_argument(
        "-i", "--input",
        required=True,
        help="Input FASTA file"
    )

    parser.add_argument(
        "-t", "--tsv",
        required=True,
        help="Output TSV annotation file"
    )

    parser.add_argument(
        "-o", "--output",
        required=True,
        help="Output renamed FASTA file"
    )
    
    parser.add_argument(
        "--metadata_tsv",
        required=False,
        default=None,
        help="Optional TSV file with FASTA_ID, Species_Name, and extra metadata"
    )

    return parser.parse_args()

def extract_fasta_id(header):
    """
    Extract identifier from FASTA header.

    For UniProt headers like:
        sp|Q9ZCZ1|NAME
    returns:
        Q9ZCZ1

    For generic FASTA headers:
        >gene_001 something
    returns:
        gene_001
    """
    if "|" in header:
        parts = header.split("|")
        if len(parts) > 1:
            return parts[1].strip()

    return header.split()[0].strip()

def query_uniprot_by_accession(uniprot_id):
    #Query UniProt REST API#

    url = UNIPROT_REST_API_URL.replace("[id]", uniprot_id)

    try:
        r = requests.get(url, timeout=REQUEST_TIMEOUT)
        if r.status_code != 200:
            return "Unknown", []

        data = r.json()
        org = data.get("organism", {})
        return org.get("scientificName", "Unknown"), org.get("lineage", [])

    except requests.RequestException:
        return "Unknown", []


def query_uniprot_by_species(species_name):
    """
    Query UniProt by species name and return:
        scientific_name, lineage

    This is used when the user provides a metadata TSV.
    """
    params = {
        "query": f'organism_name:"{species_name}"',
        "fields": "organism_name,lineage",
        "format": "json",
        "size": 1
    }

    try:
        r = requests.get(UNIPROT_SEARCH_API_URL, params=params, timeout=REQUEST_TIMEOUT)
        if r.status_code != 200:
            return species_name, []

        data = r.json()
        results = data.get("results", [])

        if not results:
            return species_name, []

        organism = results[0].get("organism", {})
        return organism.get("scientificName", species_name), organism.get("lineage", [])

    except requests.RequestException:
        return species_name, []


def classify_group(lineage):
    """
    Classify organism into major taxonomic group.

    Cyanobacteria is checked before Bacteria so it becomes its own group.
    """
    if not lineage:
        return "Other", "O"

    if "Cyanobacteria" in lineage:
        return "Cyanobacteria", "Cy"

    if "Archaea" in lineage:
        return "Archaea", "A"

    if "Bacteria" in lineage:
        return "Bacteria", "B"

    if "Viridiplantae" in lineage:
        return "Viridiplantae", "P"

    if "Fungi" in lineage:
        return "Fungi", "F"

    if "Metazoa" in lineage:
        return "Metazoa", "M"

    return "Other", "O"


def make_species_code(name):
    """
    Generate species abbreviation:
        first two letters of genus + first letter of species

    Examples:
        Arabidopsis thaliana -> Art
        Oryza sativa -> Ors
    """
    if not name or name == "Unknown":
        return "Unk"

    parts = name.strip().split()

    if len(parts) >= 2:
        genus = parts[0]
        species = parts[1]
        return genus[:2] + species[:1]

    return name[:3]


def load_metadata_tsv(tsv_file):
    """
    Load optional metadata TSV.

    Required columns:
        FASTA_ID
        Species_Name

    Additional columns are allowed and preserved.
    """
    metadata = {}
    extra_columns = []

    if not tsv_file:
        return metadata, extra_columns

    with open(tsv_file, "r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")

        if reader.fieldnames is None:
            raise ValueError("Metadata TSV appears to be empty or malformed.")

        required = {"FASTA_ID", "Species_Name"}
        missing = required - set(reader.fieldnames)

        if missing:
            raise ValueError(
                f"Metadata TSV is missing required columns: {', '.join(sorted(missing))}"
            )

        extra_columns = [
            col for col in reader.fieldnames
            if col not in {"FASTA_ID", "Species_Name"}
        ]

        for row in reader:
            fasta_id = str(row["FASTA_ID"]).strip()
            if fasta_id:
                metadata[fasta_id] = row

    return metadata, extra_columns


def main():
    args = parse_arguments()

    gene_name = args.gene
    input_fasta = args.input
    output_tsv = args.tsv
    renamed_fasta = args.output
    metadata_tsv = args.metadata_tsv

    metadata, extra_columns = load_metadata_tsv(metadata_tsv)

    results = []
    renamed_records = []
    name_counter = {}

    for record in SeqIO.parse(input_fasta, "fasta"):
        fasta_id = extract_fasta_id(record.id)
        print(f"Checking {fasta_id}...")

        organism = "Unknown"
        lineage = []
        group = "Other"
        letter = "O"
        extra_values = [""] * len(extra_columns)

        # Priority 1: metadata TSV
        if fasta_id in metadata:
            row = metadata[fasta_id]
            species_name = str(row["Species_Name"]).strip()

            # Keep exact TSV species name for renaming if provided
            organism = species_name if species_name else "Unknown"

            # Try to recover taxonomy from UniProt using species name
            _, lineage = query_uniprot_by_species(species_name)

            group, letter = classify_group(lineage)
            species_code = make_species_code(organism)

            extra_values = [str(row.get(col, "")).strip() for col in extra_columns]

        # Priority 2: original accession-based lookup
        else:
            organism, lineage = query_uniprot_by_accession(fasta_id)
            group, letter = classify_group(lineage)
            species_code = make_species_code(organism)

        base_name = f"{letter}_{species_code}"

        # Remove duplicates
        if base_name in name_counter:
            name_counter[base_name] += 1
            base_name = f"{base_name}{name_counter[base_name]}"
        else:
            name_counter[base_name] = 1

        final_name = f"{base_name}-{gene_name}"

        results.append([fasta_id, organism, group, final_name] + extra_values)

        renamed_records.append(
            SeqRecord(record.seq, id=final_name, description="")
        )

        time.sleep(DELAY)

    with open(output_tsv, "w", encoding="utf-8", newline="") as out:
        header = ["FASTA_ID", "Organism", "Group", "New_Name"] + extra_columns
        out.write("\t".join(header) + "\n")

        for row in results:
            out.write("\t".join(row) + "\n")

    SeqIO.write(renamed_records, renamed_fasta, "fasta")
    print("Files were generated successfully!")


if __name__ == "__main__":
    main()