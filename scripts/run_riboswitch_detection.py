#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
================================================================================
TPP riboswitch detection — cmsearch + results parsing (RF00059)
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
March 2026

Purpose
-------
Runs Infernal cmsearch with the RF00059 covariance model (TPP riboswitch)
against all FASTA files in a user-specified directory, then immediately
parses and summarizes the results in a single step.

For each FASTA file, the script:
  1) Runs cmsearch with the specified threshold (--cut_ga or --cut_tc)
  2) Parses per-sample hit tables
  3) Assesses the UTR context of each hit (5'-UTR, 3'-UTR, or gene body)
  4) Produces a consolidated TSV and a human-readable summary report

Optionally, if known positive and negative sample names are provided
(--positives / --negatives), the script computes sensitivity and
specificity and generates a ready-to-use Methods sentence for the
manuscript.

This script is platform-independent (Mac, Linux, Windows WSL, HPC).

Inputs
------
--seqdir      Directory containing input FASTA files
              Supported extensions: .fa .faa .fasta .fa.gz .fasta.gz
--cm          RF00059.cm covariance model file (from Rfam, pressed with cmpress)
--outdir      Output directory (created automatically if it does not exist)
--cpu         Number of CPU threads passed to cmsearch (default: 4)
--cut_ga      Use Rfam gathering threshold [DEFAULT — recommended]
--cut_tc      Use Rfam trusted cutoff (more permissive than --cut_ga)
--upstream    Upstream window used in 01_prepare_sequences.py (default: 1500 bp)
              Used to assess whether hits fall in the expected UTR region.
--positives   Comma-separated sample names known to have riboswitches (optional)
--negatives   Comma-separated sample names known to lack riboswitches (optional)

Outputs
-------
<outdir>/<sample>.tblout          Per-sample raw cmsearch hit table
<outdir>/<sample>.report          Per-sample full Infernal report
<outdir>/summary_report.tsv       Consolidated hit table (all samples)
<outdir>/hits_annotated.tsv       Hits annotated with UTR context and
                                  bits above threshold
<outdir>/summary_report.txt       Human-readable summary + validation verdict

Requirements
------------
- Python >= 3.9 (stdlib only, no external dependencies)
- Infernal >= 1.1.4 (cmsearch must be available in PATH)
- RF00059.cm downloaded from Rfam and indexed with cmpress
  Run 00_setup.sh to install Infernal and download the model.

Recommended installation (Conda)
---------------------------------
  # Create environment from file
conda env create -f envs/evo_thiamine_env_linux.yml

# Activate environment
conda activate evo_thiamine_env

Usage
-----
Basic:
  python run_riboswitch_detection.py --seqdir sequences/

Full example:
  python run_riboswitch_detection.py \\
      --seqdir sequences/ \\
      --outdir results/cmsearch/ \\
      --cm cm_profiles/RF00059.cm \\
      --cpu 8 \\
      --cut_tc \\
      --upstream 1500

With validation (known positives and negatives):
  python run_riboswitch_detection.py \\
      --seqdir sequences/ \\
      --outdir results/cmsearch/ \\
      --cm cm_profiles/RF00059.cm \\
      --positives Creinhardtii,Vcarteri,Ppatens,Smoellendorffii \\
      --negatives Athaliana,Osativa,Zmays,Slycopersicum

Parameter definitions
---------------------
--cut_ga
  Use the Rfam gathering threshold (GA) as the score cutoff. This is the
  threshold used by Rfam curators to define true family members and is the
  recommended default for reproducible searches.

--cut_tc
  Use the Rfam trusted cutoff (TC), slightly more permissive than GA.
  Use when known positives are missed at --cut_ga. Inspect hits carefully.

--nohmmonly (hardcoded)
  Forces use of the full covariance model rather than the HMM approximation.
  Essential for structural RNA families like riboswitches, where base-pair
  covariation is the primary detection signal. Always enabled.

--upstream
  Upstream window size used when preparing sequences with
  01_prepare_sequences.py. Used here only to assess whether hits fall
  in the expected 5'-UTR or 3'-UTR region of the extracted sequence.
  Does not affect cmsearch behavior.

--positives / --negatives
  Optional comma-separated lists of sample names for validation mode.
  Sample names must match the FASTA filename stem (e.g., 'Ppatens' for
  Ppatens.fa). When provided, the script computes true/false positive
  rates and prints a ready-to-use Methods sentence.

Troubleshooting
---------------
1) cmsearch not found:
   Confirm Infernal is installed and the conda environment is activated:
     conda activate thiamine_workflow
     cmsearch -h

2) No FASTA files found in --seqdir:
   Confirm files use supported extensions: .fa .faa .fasta .fa.gz .fasta.gz

3) Zero hits in all samples:
   - Check that input sequences include UTR regions (not CDS-only).
   - Try --cut_tc for a more permissive threshold.
   - Confirm RF00059.cm was indexed: check for RF00059.cm.i1f in cm_profiles/

4) Unexpected hits in seed plants (known negatives):
   - Inspect score relative to the GA threshold (printed in summary).
   - Hits close to the threshold with low model coverage may be spurious.
   - Check the utr_context column in hits_annotated.tsv: gene-body hits
     are less likely to be functional riboswitches.

5) All positives missed at --cut_ga:
   - Try --cut_tc and compare hit scores.
   - Verify input sequences include adequate UTR coverage:
     5'-UTR species (chlorophytes): need >= 1500 bp upstream
     3'-UTR species (embryophytes): need >= 1500 bp downstream

Contact
-------
Henrique M. Dias, henrique.dias@sdstate.edu
================================================================================
"""

import argparse
import gzip
import shutil
import subprocess
import sys
from collections import defaultdict
from datetime import datetime
from pathlib import Path


# ============================================================
# CONSTANTS
# ============================================================

FASTA_EXTENSIONS   = (".fa", ".faa", ".fasta", ".fa.gz", ".fasta.gz")
RF00059_MODEL_LEN  = 79   # RF00059 consensus length (for model coverage %)
SEPARATOR          = "=" * 60
DIVIDER            = "-" * 60


# ============================================================
# UTILITIES
# ============================================================

def check_cmsearch():
    """Verify cmsearch is available in PATH. Exit with informative message if not."""
    if shutil.which("cmsearch") is None:
        print("ERROR: cmsearch not found in PATH.")
        print("       Install Infernal via conda:")
        print("         conda install -c bioconda infernal")
        print("       Then activate your environment before running this script.")
        sys.exit(1)


def get_gathering_threshold(cm_path):
    """Read sequence-level gathering threshold (GA) from a Rfam CM file."""
    with open(cm_path) as f:
        for line in f:
            if line.startswith("GA "):
                return float(line.strip().split()[1])
    return None


def count_sequences(fasta_path):
    """Count sequences in a FASTA file (handles gzip transparently)."""
    opener = gzip.open if str(fasta_path).endswith(".gz") else open
    count = 0
    with opener(fasta_path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith(">"):
                count += 1
    return count


def collect_fasta_files(seqdir):
    """Collect and sort all FASTA files in a directory (non-recursive)."""
    return sorted(
        p for p in Path(seqdir).iterdir()
        if p.is_file() and p.name.endswith(FASTA_EXTENSIONS)
    )


def sample_name(fasta_path):
    """Derive a clean sample name by stripping all known extensions."""
    name = fasta_path.name
    for ext in FASTA_EXTENSIONS:
        if name.endswith(ext):
            return name[: -len(ext)]
    return name


# ============================================================
# CMSEARCH
# ============================================================

def run_cmsearch(cm_profile, fasta_path, tblout, report, cpu, threshold_flag):
    """
    Run cmsearch for one FASTA file.
    --nohmmonly is always set to force the full covariance model,
    which is required for structural RNA families like riboswitches.
    """
    cmd = [
        "cmsearch",
        threshold_flag,
        "--nohmmonly",
        "--cpu", str(cpu),
        "--tblout", str(tblout),
        "-o", str(report),
        str(cm_profile),
        str(fasta_path),
    ]
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        print(f"  ERROR: cmsearch failed for {fasta_path.name}")
        print(result.stderr[-500:])
        sys.exit(1)


def parse_tblout(tblout_path, sample):
    """
    Parse cmsearch --tblout output into a list of hit dicts.

    Relevant tblout columns (0-indexed, space-delimited):
      0   target name
      5   mdl from
      6   mdl to
      7   seq from
      8   seq to
      9   strand
      14  score (bits)
      15  E-value
      16  inc (! = significant, ? = borderline)
    """
    hits = []
    with open(tblout_path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.split()
            if len(parts) < 17:
                continue
            mdl_from = int(parts[5])
            mdl_to   = int(parts[6])
            mdl_cov  = round((mdl_to - mdl_from + 1) * 100 / RF00059_MODEL_LEN, 1)
            hits.append({
                "sample":      sample,
                "target":      parts[0],
                "strand":      parts[9],
                "seq_from":    int(parts[7]),
                "seq_to":      int(parts[8]),
                "score_bits":  float(parts[14]),
                "evalue":      float(parts[15]),
                "inc":         parts[16],
                "mdl_from":    mdl_from,
                "mdl_to":      mdl_to,
                "mdl_cov_pct": mdl_cov,
            })
    return hits


# ============================================================
# UTR CONTEXT ASSESSMENT
# ============================================================

def assess_utr_context(seq_from, seq_to, upstream_bp):
    """
    Estimate the UTR context of a riboswitch hit based on its position
    in the extracted sequence window.

    Logic (assumes sequences prepared with 01_prepare_sequences.py):
      - First ~upstream_bp nt  → upstream / 5'-UTR region
      - Last  ~500 nt          → downstream / 3'-UTR region
      - Middle                 → gene body or intronic

    Returns: '5UTR_likely', '3UTR_likely', or 'gene_body'
    """
    hit_mid = (seq_from + seq_to) / 2
    if hit_mid <= upstream_bp * 1.1:
        return "5UTR_likely"
    elif seq_from >= upstream_bp * 1.5:
        return "3UTR_likely"
    else:
        return "gene_body"


# ============================================================
# OUTPUT WRITERS
# ============================================================

def write_summary_tsv(path, all_hits):
    """Write consolidated raw hit table (one row per hit, all samples)."""
    with open(path, "w") as f:
        f.write(
            "sample\ttarget_sequence\tstrand\tseq_from\tseq_to\t"
            "score_bits\tevalue\tinc\tmdl_from\tmdl_to\tmdl_coverage_pct\n"
        )
        for h in all_hits:
            f.write(
                f"{h['sample']}\t{h['target']}\t{h['strand']}\t"
                f"{h['seq_from']}\t{h['seq_to']}\t"
                f"{h['score_bits']}\t{h['evalue']:.2e}\t{h['inc']}\t"
                f"{h['mdl_from']}\t{h['mdl_to']}\t{h['mdl_cov_pct']}\n"
            )


def write_annotated_tsv(path, all_hits, ga_threshold, upstream_bp):
    """Write annotated hit table with UTR context and bits-above-GA columns."""
    with open(path, "w") as f:
        f.write(
            "sample\ttarget_sequence\tstrand\tseq_from\tseq_to\t"
            "score_bits\tbits_above_GA\tevalue\tinc\t"
            "mdl_from\tmdl_to\tmdl_coverage_pct\tutr_context\n"
        )
        for h in sorted(all_hits, key=lambda x: (x["sample"], -x["score_bits"])):
            ctx   = assess_utr_context(h["seq_from"], h["seq_to"], upstream_bp)
            above = h["score_bits"] - ga_threshold
            f.write(
                f"{h['sample']}\t{h['target']}\t{h['strand']}\t"
                f"{h['seq_from']}\t{h['seq_to']}\t"
                f"{h['score_bits']:.2f}\t{above:.2f}\t{h['evalue']:.2e}\t{h['inc']}\t"
                f"{h['mdl_from']}\t{h['mdl_to']}\t{h['mdl_cov_pct']:.1f}\t{ctx}\n"
            )


# ============================================================
# REPORTING
# ============================================================

def build_report(args, ga_threshold, fasta_files, sample_stats,
                 all_hits, upstream_bp, positives, negatives):
    """Build the full human-readable report as a list of lines."""
    lines = []
    a = lines.append
    hits_by_sample = defaultdict(list)
    for h in all_hits:
        hits_by_sample[h["sample"]].append(h)

    total_seqs = sum(s["n_seqs"] for s in sample_stats.values())
    total_hits = sum(s["n_hits"] for s in sample_stats.values())

    # ---- Header ----
    a(SEPARATOR)
    a(" TPP Riboswitch Detection Report — RF00059")
    a(SEPARATOR)
    a(f" Date        : {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    a(f" CM profile  : {args.cm}")
    a(f" Threshold   : {args.threshold}  (GA = {ga_threshold} bits)")
    a(f" Sequence dir: {args.seqdir}")
    a(f" CPU threads : {args.cpu}")
    a(SEPARATOR)
    a("")

    # ---- Overall ----
    a("OVERALL")
    a("-------")
    a(f"  Total FASTA files processed : {len(fasta_files)}")
    a(f"  Total sequences searched    : {total_seqs}")
    a(f"  Total hits above threshold  : {total_hits}")
    a("")

    # ---- Per-sample table ----
    a("PER-SAMPLE RESULTS")
    a("------------------")
    a(f"  {'Sample':<35} {'Seqs':>6}  {'Hits':>6}  {'Hit rate':>9}")
    a(f"  {'-'*35} {'-'*6}  {'-'*6}  {'-'*9}")
    for sname in sorted(sample_stats):
        s = sample_stats[sname]
        rate = f"{s['n_hits']*100/s['n_seqs']:.1f}%" if s["n_seqs"] > 0 else "N/A"
        mark = "  ✓" if s["n_hits"] > 0 else ""
        a(f"  {sname:<35} {s['n_seqs']:>6}  {s['n_hits']:>6}  {rate:>9}{mark}")
    a("")

    # ---- Hit details ----
    a("HIT DETAILS")
    a("-----------")
    if not all_hits:
        a("  No hits found above threshold.")
    else:
        for h in sorted(all_hits, key=lambda x: (x["sample"], -x["score_bits"])):
            ctx   = assess_utr_context(h["seq_from"], h["seq_to"], upstream_bp)
            above = h["score_bits"] - ga_threshold
            a(f"  Sample  : {h['sample']}")
            a(f"  Target  : {h['target']}")
            a(f"  Position: {h['seq_from']}–{h['seq_to']} (strand {h['strand']})")
            a(f"  Score   : {h['score_bits']:.1f} bits  (+{above:.1f} above GA threshold)")
            a(f"  E-value : {h['evalue']:.2e}")
            a(f"  Model   : {h['mdl_from']}–{h['mdl_to']} ({h['mdl_cov_pct']:.0f}% of RF00059)")
            a(f"  Context : {ctx}")
            a(f"  {'─'*55}")
    a("")

    # ---- Validation verdict (optional) ----
    if positives or negatives:
        a("VALIDATION VERDICT")
        a("------------------")

        pos_with_hits = [s for s in positives if hits_by_sample.get(s)]
        neg_with_hits = [s for s in negatives if hits_by_sample.get(s)]
        tpr = len(pos_with_hits) / len(positives) if positives else 0
        fpr = len(neg_with_hits) / len(negatives) if negatives else 0

        a(f"  Known positives : {len(positives)}")
        a(f"  Recovered       : {len(pos_with_hits)}  (sensitivity = {tpr*100:.0f}%)")
        for s in sorted(pos_with_hits):
            best = max(hits_by_sample[s], key=lambda h: h["score_bits"])
            a(f"    ✓  {s}  ({best['score_bits']:.1f} bits)")
        for s in sorted(set(positives) - set(pos_with_hits)):
            a(f"    ✗  {s}  (missed — check UTR coverage)")

        a(f"\n  Known negatives : {len(negatives)}")
        a(f"  False positives : {len(neg_with_hits)}  (FPR = {fpr*100:.0f}%)")
        for s in sorted(neg_with_hits):
            best = max(hits_by_sample[s], key=lambda h: h["score_bits"])
            a(f"    !  {s}  ({best['score_bits']:.1f} bits — inspect manually)")

        # Verdict
        if tpr >= 0.80 and fpr == 0.0:
            verdict = "PASS — cmsearch --cut_ga performs well. Use as the protocol."
        elif tpr >= 0.60 and fpr == 0.0:
            verdict = ("PARTIAL PASS — most positives recovered, no false positives. "
                       "Check missed sequences for UTR completeness.")
        elif tpr >= 0.80 and fpr > 0.0:
            verdict = ("CAUTION — good sensitivity but false positives detected. "
                       "Inspect false positive scores; consider manual review.")
        else:
            verdict = ("INCOMPLETE — check that input sequences include UTR regions. "
                       "Try --cut_tc or increase --downstream in 01_prepare_sequences.py.")

        a(f"\n  Verdict: {verdict}")

        # Methods sentence
        all_pos_hits = [h for s in pos_with_hits for h in hits_by_sample[s]]
        if all_pos_hits:
            scores = [h["score_bits"] for h in all_pos_hits]
            score_range = f"{min(scores):.1f}–{max(scores):.1f}"
        else:
            score_range = "[no hits]"

        a(f"""
  Suggested Methods sentence:
  {'─'*57}
  "Validation against {len(positives)} known riboswitch-positive THI1 homologs
  (Dias et al. 2024) confirmed that cmsearch (Infernal v1.1.4) with --cut_ga
  recovered {len(pos_with_hits)}/{len(positives)} hits, with bit scores of
  {score_range} bits (RF00059 gathering threshold: {ga_threshold} bits).
  No hits were detected in {len(negatives)} seed plant THI1 sequences where
  the TPP riboswitch is known to be absent (Bocobza et al. 2007;
  Dias et al. 2024)."
  {'─'*57}""")
        a("")

    # ---- Output files ----
    a("OUTPUT FILES")
    a("------------")
    a(f"  Per-sample tblout    : {args.outdir}/<sample>.tblout")
    a(f"  Per-sample report    : {args.outdir}/<sample>.report")
    a(f"  Consolidated TSV     : {args.outdir}/summary_report.tsv")
    a(f"  Annotated hits TSV   : {args.outdir}/hits_annotated.tsv")
    a(f"  This report          : {args.outdir}/summary_report.txt")

    return "\n".join(lines)


# ============================================================
# ARGUMENT PARSER
# ============================================================

def build_parser():
    parser = argparse.ArgumentParser(
        prog="run_riboswitch_detection.py",
        description=(
            "Run Infernal cmsearch (RF00059) against all FASTA files in a directory "
            "and parse results in a single step. "
            "See script header for full documentation."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--seqdir", required=True,
        help="Directory containing input FASTA files (.fa .faa .fasta .fa.gz .fasta.gz)."
    )
    parser.add_argument(
        "--cm", default="cm_profiles/RF00059.cm",
        help="RF00059.cm covariance model file (default: cm_profiles/RF00059.cm)."
    )
    parser.add_argument(
        "--outdir", default="results/cmsearch",
        help="Output directory (default: results/cmsearch)."
    )
    parser.add_argument(
        "--cpu", type=int, default=4,
        help="CPU threads for cmsearch (default: 4)."
    )
    parser.add_argument(
        "--upstream", type=int, default=1500,
        help="Upstream window used in 01_prepare_sequences.py (default: 1500). "
             "Used to assess UTR context of hits."
    )
    parser.add_argument(
        "--positives", default=None,
        help="Comma-separated sample names known to have riboswitches (optional)."
    )
    parser.add_argument(
        "--negatives", default=None,
        help="Comma-separated sample names known to lack riboswitches (optional)."
    )
    threshold = parser.add_mutually_exclusive_group()
    threshold.add_argument(
        "--cut_ga", action="store_true", default=True,
        help="Use Rfam gathering threshold [DEFAULT — recommended]."
    )
    threshold.add_argument(
        "--cut_tc", action="store_true", default=False,
        help="Use Rfam trusted cutoff (more permissive than --cut_ga)."
    )
    return parser


# ============================================================
# MAIN
# ============================================================

def main():
    parser = build_parser()
    args = parser.parse_args()

    # Resolve threshold flag
    args.threshold = "--cut_tc" if args.cut_tc else "--cut_ga"

    # Parse optional validation lists
    positives = [s.strip() for s in args.positives.split(",")] if args.positives else []
    negatives = [s.strip() for s in args.negatives.split(",")] if args.negatives else []

    # Validate inputs
    check_cmsearch()

    cm_path = Path(args.cm)
    if not cm_path.exists():
        print(f"ERROR: CM profile not found: {args.cm}")
        print("       Run 00_setup.sh to download and index RF00059.cm")
        sys.exit(1)

    seqdir = Path(args.seqdir)
    if not seqdir.exists():
        print(f"ERROR: Sequence directory not found: {args.seqdir}")
        sys.exit(1)

    fasta_files = collect_fasta_files(seqdir)
    if not fasta_files:
        print(f"ERROR: No FASTA files found in {args.seqdir}")
        print(f"       Supported extensions: {', '.join(FASTA_EXTENSIONS)}")
        sys.exit(1)

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    ga_threshold = get_gathering_threshold(cm_path) or 0.0

    # ---- Print run header ----
    print(SEPARATOR)
    print(" TPP Riboswitch Detection — cmsearch + parsing (RF00059)")
    print(SEPARATOR)
    print(f" CM profile : {args.cm}")
    print(f" Threshold  : {args.threshold}  (GA = {ga_threshold} bits)")
    print(f" Sequences  : {args.seqdir}  ({len(fasta_files)} files found)")
    print(f" Output     : {args.outdir}")
    print(f" CPU        : {args.cpu}")
    print(SEPARATOR)
    print()

    # ---- Run cmsearch per file ----
    all_hits     = []
    sample_stats = {}

    for fasta_path in fasta_files:
        sname  = sample_name(fasta_path)
        tblout = outdir / f"{sname}.tblout"
        report = outdir / f"{sname}.report"

        print(DIVIDER)
        print(f" Processing: {fasta_path.name}  →  sample: {sname}")

        n_seqs = count_sequences(fasta_path)
        print(f" Sequences : {n_seqs}")

        run_cmsearch(cm_path, fasta_path, tblout, report, args.cpu, args.threshold)

        hits = parse_tblout(tblout, sname)
        all_hits.extend(hits)

        n_hits = len(hits)
        sample_stats[sname] = {"n_seqs": n_seqs, "n_hits": n_hits}

        print(f" Hits above threshold: {n_hits}{'  ✓' if n_hits > 0 else ''}")

    # ---- Write output files ----
    summary_tsv    = outdir / "summary_report.tsv"
    annotated_tsv  = outdir / "hits_annotated.tsv"
    summary_txt    = outdir / "summary_report.txt"

    write_summary_tsv(summary_tsv, all_hits)
    write_annotated_tsv(annotated_tsv, all_hits, ga_threshold, args.upstream)

    # ---- Build and print report ----
    print()
    print(SEPARATOR)
    print(" Parsing results...")
    print(SEPARATOR)
    print()

    report_str = build_report(
        args, ga_threshold, fasta_files, sample_stats,
        all_hits, args.upstream, positives, negatives
    )
    print(report_str)

    with open(summary_txt, "w") as f:
        f.write(report_str + "\n")

    print()
    print("Done.")


if __name__ == "__main__":
    main()
