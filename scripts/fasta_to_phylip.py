#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
================================================================================
FASTA alignment to PHYLIP-relaxed converter for PhyML
================================================================================

Citation
--------
If you use this script in your work, please cite:

Toledo et al. (2026). Evolutionary reconstruction of thiamine biosynthesis
pathway: an integrative bioinformatics workflow. Methods in Enzymology, Chapter 2, Volume 735:258.
DOI: [DOI_PLACEHOLDER]

------------------
University of São Paulo (USP)
South Dakota State University (SDSU)
January 2026

Purpose
-------
This script converts a multiple sequence alignment from FASTA format to
PHYLIP-relaxed format, suitable for downstream phylogenetic analyses
with programs such as PhyML.

Why PHYLIP-relaxed?
-------------------
The classic PHYLIP format truncates sequence IDs to 10 characters, which may
cause ambiguity or loss of information when sequence names are long.
PHYLIP-relaxed preserves longer sequence identifiers and is therefore
recommended for most modern phylogenetic workflows.

Inputs
------
1) Input alignment in FASTA format:
   - Must be an aligned FASTA file
   - All sequences must have the same length
   - Gap characters are allowed

Outputs
-------
The script writes:
- A PHYLIP-relaxed alignment file (.phy)

Optionally, it can also write:
- A simple conversion report (.txt)

Requirements
------------
- Python >= 3.8
- Biopython

Usage
-----
Basic example:
  python workflow/scripts/fasta_to_phy.py \\
    --input results/alignments/ThiC_nr80_trimmed.fasta \\
    --output results/alignments/ThiC_nr80_trimmed.phy

With report file:
  python workflow/scripts/fasta_to_phy.py \\
    --input results/alignments/ThiC_nr80_trimmed.fasta \\
    --output results/alignments/ThiC_nr80_trimmed.phy \\
    --report results/alignments/ThiC_nr80_trimmed_conversion_report.txt

Automatic output name:
  python workflow/scripts/fasta_to_phy.py \\
    --input results/alignments/ThiC_nr80_trimmed.fasta

Notes
-----
- This script is intended for aligned FASTA files only.
- If your input FASTA is not aligned, run a multiple sequence alignment step
  first (e.g., MAFFT, MUSCLE, Clustal Omega).
- Sequence IDs containing spaces may be problematic in downstream programs.
  This script can optionally replace spaces with underscores.

Reproducibility notes
---------------------
- The script reports the number of sequences and alignment length.
- It can generate a small text report with input/output metadata.

Troubleshooting
---------------
1) Error: sequences have different lengths
   - Your FASTA file is not a valid alignment.
   - Align the sequences first.

2) Error: no records found
   - Check whether the input FASTA file is empty or malformed.

3) Downstream issues with sequence names
   - Use --sanitize_ids to replace whitespace with underscores.

Contact
-------
Henrique M. Dias, henrique.dias@sdstate.edu
================================================================================
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import List

from Bio import AlignIO, SeqIO
from Bio.SeqRecord import SeqRecord

INPUT_FORMAT_FASTA="fasta"
TREE_FORMAT=".phy"

def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Convert an aligned FASTA file to PHYLIP-relaxed format."
    )
    parser.add_argument(
        "--input", "-i",
        required=True,
        help="Input aligned FASTA file."
    )
    parser.add_argument(
        "--output", "-o",
        default=None,
        help="Output PHYLIP-relaxed file. If omitted, uses input stem + .phy"
    )
    parser.add_argument(
        "--report",
        default=None,
        help="Optional text report file."
    )
    parser.add_argument(
        "--sanitize_ids",
        action="store_true",
        help="Replace whitespace in sequence IDs/descriptions with underscores."
    )
    return parser.parse_args()


def sanitize_record_ids(records: List[SeqRecord]) -> List[SeqRecord]:
    sanitized = []
    for record in records:
        new_id = record.id.replace(" ", "_")
        new_name = record.name.replace(" ", "_") if record.name else new_id
        new_description = record.description.replace(" ", "_") if record.description else new_id

        record.id = new_id
        record.name = new_name
        record.description = new_description
        sanitized.append(record)
    return sanitized


def validate_alignment(records: List[SeqRecord]) -> int:
    if not records:
        raise ValueError("No sequences were found in the input FASTA file.")

    lengths = {len(record.seq) for record in records}
    if len(lengths) != 1:
        raise ValueError(
            "Input FASTA does not appear to be a valid alignment: "
            "sequences have different lengths."
        )

    return lengths.pop()


def write_temp_fasta(records: List[SeqRecord], temp_fasta: Path) -> None:
    SeqIO.write(records, temp_fasta, INPUT_FORMAT_FASTA)


def write_report(
    report_path: Path,
    input_path: Path,
    output_path: Path,
    n_sequences: int,
    alignment_length: int,
    sanitize_ids: bool
) -> None:
    with open(report_path, "w"  , encoding="utf-8") as fh:
        fh.write("FASTA to PHYLIP-relaxed conversion report\n")
        fh.write("=========================================\n\n")
        fh.write(f"Input file          : {input_path}\n")
        fh.write(f"Output file         : {output_path}\n")
        fh.write(f"Number of sequences : {n_sequences}\n")
        fh.write(f"Alignment length    : {alignment_length}\n")
        fh.write(f"Sanitized IDs       : {'yes' if sanitize_ids else 'no'}\n")


def main() -> None:
    args = parse_args()

    input_path = Path(args.input).resolve()
    if not input_path.exists():
        sys.exit(f"ERROR: Input file not found: {input_path}")

    if args.output is None:
        output_path = input_path.with_suffix(TREE_FORMAT)
    else:
        output_path = Path(args.output).resolve()

    output_path.parent.mkdir(parents=True, exist_ok=True)

    try:        
        records = list(SeqIO.parse(str(input_path), INPUT_FORMAT_FASTA))
        alignment_length = validate_alignment(records)

        if args.sanitize_ids:
            records = sanitize_record_ids(records)

        # If sanitization happened, rewrite a temporary FASTA and convert from it.
        # Otherwise, convert directly from the original file.
        if args.sanitize_ids:
            default_output_file=".tmp_sanitized.fasta"
            temp_fasta = output_path.with_suffix(default_output_file)
            write_temp_fasta(records, temp_fasta)
            input_for_conversion = temp_fasta
        else:
            input_for_conversion = input_path
        
        
        OUTPUT_FORMAT_PHYLIP_RELAXED="phylip-relaxed"

        n_alignments = AlignIO.convert(
            str(input_for_conversion),
            INPUT_FORMAT_FASTA,
            str(output_path),
            OUTPUT_FORMAT_PHYLIP_RELAXED
        )

        if args.sanitize_ids and input_for_conversion.exists():
            input_for_conversion.unlink()

        if n_alignments == 0:
            sys.exit("ERROR: Conversion failed. No alignment was written.")

        print("Conversion completed successfully.")
        print(f"Input FASTA         : {input_path}")
        print(f"Output PHYLIP       : {output_path}")
        print(f"Number of sequences : {len(records)}")
        print(f"Alignment length    : {alignment_length}")

        if args.report:
            report_path = Path(args.report).resolve()
            report_path.parent.mkdir(parents=True, exist_ok=True)
            write_report(
                report_path=report_path,
                input_path=input_path,
                output_path=output_path,
                n_sequences=len(records),
                alignment_length=alignment_length,
                sanitize_ids=args.sanitize_ids
            )
            print(f"Report file         : {report_path}")

    except Exception as exc:
        sys.exit(f"ERROR: {exc}")


if __name__ == "__main__":
    main()