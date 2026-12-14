#!/usr/bin/env python3
"""Find common variants inside each gene's excision window.

Replaces scripts/get_common_vars/excision/find_excision_commonVars.py. Reads the
window table produced by find_excision_window.py rather than recomputing
coordinates, and takes one chromosome's allele frequency file like the other
strategies.

Outputs:

    {gene}.window_vars.tsv            chrom, pos, af -- one file per gene, always,
                                      header-only when the gene has no variants
    excision_variants_summary.tsv     one row per gene, every gene included

Every gene gets a file whether or not it has any variants, because the per-gene
merge across strategies uses groupTuple(size: <number of strategies>) and only
emits groups that reach that size. A gene missing one strategy's file would be
dropped from the merge silently rather than reported. The summary's `status`
column is what records whether a gene can actually form a pair; stage 3 reads
the file and short-circuits when there are fewer than two rows.

ORDERING, IMPORTANT: the rows of {gene}.window_vars.tsv are NOT sorted by
position. When --top_n_common_snps truncates a gene's variants, the original
sorts the list by closeness to allele frequency 0.5 and keeps the head, leaving
the list in allele-frequency order. Stage 3 builds its SNP pairs from this order
with itertools.combinations, so the order is part of the behaviour, not an
accident of formatting. Sorting here would silently change which pairs stage 3
forms. See find_excision_pairs.py's --normalize_snp_pairs for the toggle that
addresses that downstream.
"""

import argparse
import sys

import numpy as np
import pandas as pd

AF_COLUMNS = [
    "chrom", "pos", "ref", "alt", "ac", "an", "af",
    "afr_af", "amr_af", "eas_af", "eur_af", "sas_af",
]

WINDOW_COLUMNS = [
    "hgnc_symbol", "chrom", "new_excision_start", "new_excision_end",
    "gene_start", "gene_end", "good_excision_candidate",
]

SUMMARY_COLUMNS = [
    "hgnc_symbol", "chrom", "good_excision_candidate",
    "new_excision_start", "new_excision_end",
    "num_common_vars_in_excision_window",
    "num_vars_before_start", "num_vars_after_end", "status",
]

# Excision cuts between two variants, so a gene needs at least this many to be
# worth carrying forward. The original applied it as an awk filter on the
# summary file before launching the per-gene pair-filter array job.
MIN_VARS_FOR_PAIR = 2


# ---------------------------------------------------------------------------
def load_common_variants_with_af(af_file, af_limit):
    """Load one chromosome's common variants, keeping allele frequencies.

    Mirrors the AF block of the original, with the one agreed change:
    multiallelic positions are kept ONCE rather than dropped entirely. The
    original used

        drop_duplicates(subset='pos', keep=False)

    which discarded any position with two or more alleles passing the filter.
    The indel, CRISPRoff and base-edit strategies all keep such positions
    deduplicated, and this now matches them.

    Returns (positions, afs), two aligned arrays sorted by position.
    """
    df = pd.read_csv(af_file, sep=" ", names=AF_COLUMNS)
    df = df[(df.af >= af_limit) & (df.af <= 1 - af_limit)]
    df = df.drop_duplicates(subset="pos", keep="first")
    df = df.sort_values("pos")
    return df["pos"].to_numpy(), df["af"].to_numpy()


def variants_in_window(positions, afs, start, end):
    """Variants with start <= pos <= end, in ascending position order.

    The original filtered with two boolean masks over the whole table and then
    walked the result with iterrows, which yields ascending positions because
    the allele frequency file is position-sorted. A binary search gives the
    identical inclusive slice; only the cost differs.
    """
    lo = np.searchsorted(positions, start, side="left")
    hi = np.searchsorted(positions, end, side="right")
    return positions[lo:hi], afs[lo:hi]


def rank_by_af_closeness(variants, top_n):
    """Keep the top N variants ranked by closeness to allele frequency 0.5.

    Verbatim from the original, including two details that matter:

    * The sort only runs when the gene has MORE than top_n variants. A gene at
      or below the threshold keeps its position ordering untouched.
    * list.sort is stable, so variants equidistant from 0.5 stay in position
      order relative to each other.

    `variants` is a list of [pos, af]; returned in allele-frequency order when
    truncation happens, otherwise unchanged.
    """
    if top_n is None or len(variants) <= top_n:
        return variants
    variants = list(variants)
    variants.sort(key=lambda x: abs(x[1] - 0.5))
    return variants[:top_n]


def tally_around_gene(variants, gene_start, gene_end):
    """Count variants falling before the gene body and after it.

    Verbatim from the original, including the `elif`: a variant inside the gene
    counts toward neither tally.
    """
    before = after = 0
    for pos, _af in variants:
        if pos < gene_start:
            before += 1
        elif pos > gene_end:
            after += 1
    return before, after


def is_candidate(value):
    """Interpret good_excision_candidate, which the window step writes as a bool
    when neighbour trimming is on and as the int 1 when it is off.

    The original tested `(x == True) or (x == 1)` for the same reason. Strings
    are handled too, since a round trip through TSV can turn either into text.
    """
    if isinstance(value, str):
        return value.strip().lower() in ("true", "1")
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return False
    return bool(value)


def load_windows(window_file, chrom):
    """Read the excision window table and filter it to one chromosome."""
    windows = pd.read_table(window_file, dtype={"chrom": "str"})

    missing = [c for c in WINDOW_COLUMNS if c not in windows.columns]
    if missing:
        sys.exit(
            f"ERROR: {window_file} is missing required column(s): "
            f"{', '.join(missing)}. Was it produced by find_excision_window.py?"
        )

    windows = windows[windows["chrom"] == chrom]
    if windows.empty:
        sys.exit(f"ERROR: no genes on chromosome {chrom} in {window_file}.")
    return windows


def parse_args():
    parser = argparse.ArgumentParser(
        description="Find common variants inside each gene's excision window."
    )
    parser.add_argument("--window_file", required=True,
                        help="Excision window TSV from find_excision_window.py.")
    parser.add_argument("--af_file", required=True,
                        help="Allele frequency file for this chromosome.")
    parser.add_argument("--chrom", required=True,
                        help="Chromosome to process, with or without a 'chr' prefix.")
    parser.add_argument("--af_limit", type=float, default=0.1,
                        help="Minimum allele frequency for a variant to count as common.")
    parser.add_argument("--top_n_common_snps", type=int, default=None,
                        help="If set, keep only the top N common variants per gene, "
                             "ranked by closeness to allele frequency 0.5. Leaves the "
                             "gene's variants in allele-frequency order when it fires.")
    parser.add_argument("--summary", default="excision_variants_summary.tsv",
                        help="Summary TSV path.")
    return parser.parse_args()


# ---------------------------------------------------------------------------
def main():
    args = parse_args()

    chrom = args.chrom.removeprefix("chr")

    if args.af_limit < 0 or args.af_limit > 0.5:
        sys.exit(
            f"ERROR: --af_limit must be between 0-0.5 (inclusive), got {args.af_limit}."
        )
    if args.top_n_common_snps is not None and args.top_n_common_snps < MIN_VARS_FOR_PAIR:
        sys.exit(
            f"ERROR: --top_n_common_snps must be at least {MIN_VARS_FOR_PAIR}, got "
            f"{args.top_n_common_snps}. Excision cuts between two variants, so a "
            f"smaller cap leaves no gene able to form a pair."
        )

    windows = load_windows(args.window_file, chrom)
    positions, afs = load_common_variants_with_af(args.af_file, args.af_limit)

    summary_rows = []
    for window in windows.itertuples(index=False):
        gene = window.hgnc_symbol

        if is_candidate(window.good_excision_candidate):
            window_positions, window_afs = variants_in_window(
                positions, afs, window.new_excision_start, window.new_excision_end
            )
            variants = [[int(p), float(a)] for p, a in zip(window_positions, window_afs)]
            variants = rank_by_af_closeness(variants, args.top_n_common_snps)
            before, after = tally_around_gene(
                variants, window.gene_start, window.gene_end
            )
            n_vars = len(variants)
            if n_vars == 0:
                status = "no_common_vars"
            elif n_vars < MIN_VARS_FOR_PAIR:
                status = "too_few_for_pair"
            else:
                status = "ok"
        else:
            # The original looked for no variants at all here, and recorded the
            # count as None rather than 0. There is also no window to query:
            # a fully blocked gene has no coordinates.
            variants = []
            before = after = 0
            n_vars = None
            status = "not_excision_candidate"

        summary_rows.append({
            "hgnc_symbol": gene,
            "chrom": chrom,
            "good_excision_candidate": window.good_excision_candidate,
            "new_excision_start": window.new_excision_start,
            "new_excision_end": window.new_excision_end,
            "num_common_vars_in_excision_window": n_vars,
            "num_vars_before_start": before,
            "num_vars_after_end": after,
            "status": status,
        })

        # One file per gene, ALWAYS -- header-only when there are no variants.
        # The per-gene merge uses groupTuple(size: <number of strategies>), which
        # only emits groups that reach that size, so a missing file would drop
        # the gene from the merge without a word. `status` in the summary is what
        # records whether the gene can form a pair.
        #
        # NOT sorted -- see the module docstring. The order is what stage 3
        # pairs from.
        pd.DataFrame(
            [{"chrom": chrom, "pos": pos, "af": af} for pos, af in variants],
            columns=["chrom", "pos", "af"],
        ).to_csv(f"{gene}.window_vars.tsv", sep="\t", index=False)

    summary = pd.DataFrame(summary_rows, columns=SUMMARY_COLUMNS)
    # Genes that are not excision candidates have no window and no variant
    # count, and a plain NaN would turn these columns into floats -- the
    # original wrote "3.0" where it meant 3. Nullable Int64 keeps them integers
    # with a blank for the missing entries. Values are unchanged; only the text
    # representation differs.
    for column in ("new_excision_start", "new_excision_end",
                   "num_common_vars_in_excision_window",
                   "num_vars_before_start", "num_vars_after_end"):
        summary[column] = pd.to_numeric(summary[column], errors="coerce").astype("Int64")
    summary.to_csv(args.summary, sep="\t", index=False)

    n_ok = sum(1 for r in summary_rows if r["status"] == "ok")
    print(
        f"{len(summary_rows)} genes, {n_ok} with at least {MIN_VARS_FOR_PAIR} "
        f"common variants -> {args.summary}",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()