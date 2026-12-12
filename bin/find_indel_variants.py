#!/usr/bin/env python3
"""
Find common variants in exonic regions shared by all transcripts (indel strategy).

Runs on one batch of genes from a single chromosome. For each gene it writes
{gene}.indels.tsv (columns: chrom, pos; header only if none are found), and it
writes one summary row per gene to the batch summary file.

Replaces the core of scripts/get_common_vars/exon_disruption/get_common_vars.py.
"""

import argparse
import sys
from itertools import product

import numpy as np
import pandas as pd

DEFAULT_BIOTYPES = "protein_coding,nonsense_mediated_decay,non_stop_decay,lncRNA,miRNA"
AF_COLUMNS = ["chr", "pos", "ref", "alt", "ac", "an", "af",
              "afr_af", "amr_af", "eas_af", "eur_af", "sas_af"]


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--exon_file", required=True,
                   help="Exon/transcript CSV for one batch of genes (one chromosome)")
    p.add_argument("--af_file", required=True,
                   help="Allele-frequency file for the batch's chromosome (TGP_chr{N}_afs.txt)")
    p.add_argument("--chrom", required=True,
                   help="Chromosome of the batch, e.g. 8 or chr8")
    p.add_argument("--af_limit", type=float, required=True,
                   help="Keep variants with af_limit <= AF <= 1 - af_limit")
    p.add_argument("--biotypes", default=DEFAULT_BIOTYPES,
                   help="Comma-separated transcript biotypes to include")
    p.add_argument("--summary_out", default="indels_summary.tsv",
                   help="Name of the batch summary file")
    return p.parse_args()


def load_common_variants(af_file, af_limit):
    """Return a sorted array of unique positions whose AF passes the threshold.

    A position is kept if ANY allele at it passes (multiallelic sites have one
    row per alternate allele); each position appears only once in the result.
    """
    afs = pd.read_csv(af_file, sep=" ", names=AF_COLUMNS, usecols=["pos", "af"])
    passing = afs[(afs["af"] >= af_limit) & (afs["af"] <= 1 - af_limit)]
    return np.unique(passing["pos"].to_numpy())


def shared_exonic_regions(gene_exons, biotypes):
    """Return the exonic regions shared by ALL of a gene's transcripts.

    gene_exons: the exon-file rows for ONE gene (all its transcripts and exons)
    biotypes:   transcript biotypes to include (others are ignored)
    Returns a list of (start, end) tuples; empty if the gene has no transcripts
    with these biotypes, or if its transcripts share no exonic sequence.
    """
    coding = gene_exons[gene_exons["transcript_biotype"].isin(biotypes)]
    transcripts = coding["ensembl_transcript_id"].unique()
    if len(transcripts) == 0:
        return []

    exons_by_transcript = {
        t: list(zip(coding.loc[coding["ensembl_transcript_id"] == t, "exon_chrom_start"],
                    coding.loc[coding["ensembl_transcript_id"] == t, "exon_chrom_end"]))
        for t in transcripts
    }

    shared = exons_by_transcript[transcripts[0]]
    for t in transcripts[1:]:
        if not shared:
            break
        overlaps = []
        for (t2_start, t2_end), (s_start, s_end) in product(exons_by_transcript[t], shared):
            start, end = max(s_start, t2_start), min(s_end, t2_end)
            if end - start > 0:
                overlaps.append((start, end))
        shared = overlaps
    return shared


def variants_in_regions(regions, common_positions):
    """Return the sorted unique positions that fall inside any region (inclusive)."""
    found = []
    for start, end in regions:
        lo = np.searchsorted(common_positions, start, side="left")   # first position >= start
        hi = np.searchsorted(common_positions, end, side="right")    # first position > end
        found.append(common_positions[lo:hi])
    if not found:
        return np.array([], dtype=int)
    return np.unique(np.concatenate(found))


def main():
    args = parse_args()
    chrom = args.chrom.removeprefix("chr")              # exon file uses 8, not chr8
    biotypes = [b.strip() for b in args.biotypes.split(",") if b.strip()]

    # check input validity
    if args.af_limit<0 or args.af_limit>0.5:
        sys.exit(f"--af_limit (Minor allele frequency threshold) must be between 0-0.5 (inclusive), got {args.af_limit}.")

    exons = pd.read_csv(args.exon_file, index_col=0, dtype={"chromosome_name": "str"})
    # check that biotypes are valid
    if not biotypes or args.biotypes.strip().lower() in ("null", "none"):
        sys.exit("ERROR: --biotypes is empty; give a comma-separated list of transcript biotypes")

    present = set(exons["transcript_biotype"].dropna().unique())
    unknown = [b for b in biotypes if b not in present]
    if len(unknown) == len(biotypes):
        sys.exit(f"ERROR: none of the --biotypes {biotypes} appear in {args.exon_file} "
                 f"(biotypes in the file: {sorted(present)})")
    if unknown:
        print(f"Note: biotypes not present in this batch: {unknown}", file=sys.stderr)

    # filter for the current chromosome
    genes = sorted(exons.loc[exons["chromosome_name"] == chrom, "hgnc_symbol"].unique())
    if not genes:
        sys.exit(f"ERROR: no genes on chromosome '{chrom}' in {args.exon_file} "
                 f"(found: {sorted(exons['chromosome_name'].unique())})")

    common_positions = load_common_variants(args.af_file, args.af_limit)
    print(f"chr{chrom}: {len(common_positions)} common positions, {len(genes)} genes",
          file=sys.stderr)

    summary_rows = []
    for gene in genes:
        gene_exons = exons[exons["hgnc_symbol"] == gene]
        n_transcripts = gene_exons.loc[gene_exons["transcript_biotype"].isin(biotypes),
                                       "ensembl_transcript_id"].nunique()
        regions = shared_exonic_regions(gene_exons, biotypes)
        positions = variants_in_regions(regions, common_positions)

        pd.DataFrame({"chrom": chrom, "pos": positions}).to_csv(
            f"{gene}.indels.tsv", sep="\t", index=False)

        if n_transcripts == 0:
            status = "no_transcripts"
        elif not regions:
            status = "no_shared_exonic_regions"
        else:
            status = "ok"
        summary_rows.append({"gene": gene, "chrom": chrom, "n_transcripts": n_transcripts,
                             "n_shared_regions": len(regions),
                             "n_common_vars": len(positions), "status": status})

    pd.DataFrame(summary_rows).to_csv(args.summary_out, sep="\t", index=False)
    print(f"Wrote {len(genes)} gene files and {args.summary_out}", file=sys.stderr)


if __name__ == "__main__":
    main()