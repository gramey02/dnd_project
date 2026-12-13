#!/usr/bin/env python3
"""Find common variants that could disrupt splice acceptor or donor sites via base editing.

Combines the logic of the two original scripts

    scripts/get_common_vars/ss_disruption/get_acceptor_splice_site_vars.py
    scripts/get_common_vars/ss_disruption/get_donor_splice_site_vars.py

into a single pass. Acceptor and donor sites are evaluated completely
independently -- each site type has its own editor windows and its own set of
transcript-shared ("universal") regions -- and only the final per-gene variant
list is a union of the two.

Outputs, written to the current working directory:

    {gene}.base_edits.tsv      chrom, pos  (union of acceptor + donor, deduplicated)
    base_edits_summary.tsv     one row per gene per site type
    base_edits_variants.tsv    one row per variant per site type, with base-editor metadata
"""

import argparse
import sys

import numpy as np
import pandas as pd

AF_COLUMNS = [
    "chrom", "pos", "ref", "alt", "ac", "an", "af",
    "afr_af", "amr_af", "eas_af", "eur_af", "sas_af",
]

REQUIRED_EXON_COLUMNS = [
    "hgnc_symbol", "ensembl_transcript_id", "ensembl_exon_id", "chromosome_name",
    "transcript_biotype", "strand", "rank", "exon_chrom_start", "exon_chrom_end",
]

VALID_BASE_EDITORS = ("ABE", "CBE", "both", "ABE/CBE")

SITE_TYPES = ("acceptor", "donor")


# ----------------------------------------------------------------------------
# variant loading
# ----------------------------------------------------------------------------
def load_common_variants_with_af(af_file, af_limit):
    """Load common variants for one chromosome, keeping allele frequencies.

    Mirrors the AF loading block of both original scripts, with one deliberate
    change agreed up front: multiallelic positions are kept ONCE rather than
    dropped entirely. The originals used

        df.drop_duplicates(subset='pos', keep=False)

    which discards any position with two or more alleles passing the AF filter.
    That was unintentional (confirmed), and the indel and CRISPRoff strategies
    already keep such positions deduplicated, so this does the same.

    Returns (positions, afs): two aligned numpy arrays sorted by position.
    """
    df = pd.read_csv(af_file, sep=" ", names=AF_COLUMNS)
    df = df[(df.af >= af_limit) & (df.af <= 1 - af_limit)]
    df = df.drop_duplicates(subset="pos", keep="first")
    df = df.sort_values("pos")
    return df["pos"].to_numpy(), df["af"].to_numpy()


def variants_in_window(positions, afs, start, end):
    """Indices of variants with start <= pos <= end.

    The originals used a boolean mask over the whole table:

        vcf_df[(vcf_df.pos >= start) & (vcf_df.pos <= end)]

    Because `positions` is sorted, a binary search gives the identical
    inclusive slice in O(log n) instead of O(n). Only the cost changes.
    """
    lo = np.searchsorted(positions, start, side="left")
    hi = np.searchsorted(positions, end, side="right")
    return positions[lo:hi], afs[lo:hi]


# ----------------------------------------------------------------------------
# editor windows  (original STEP 1)
# ----------------------------------------------------------------------------
def acceptor_windows(exon_chrom_start, exon_chrom_end, strand, lb, ub):
    """Editor windows flanking an exon's splice acceptor boundary.

    Verbatim from get_acceptor_splice_site_vars.py STEP 1. Two windows of equal
    width sit on OPPOSITE sides of the boundary, and the editor is determined by
    which side a window is on; the sides swap with the strand.

    Returns a list of (start, end, editor, boundary) tuples.
    """
    if strand == 1:
        anchor = exon_chrom_start
        editor1, editor2 = "CBE", "ABE"
    else:
        anchor = exon_chrom_end
        editor1, editor2 = "ABE", "CBE"

    return [
        (anchor - ub, anchor - lb, editor1, anchor),
        (anchor + lb, anchor + ub, editor2, anchor),
    ]


def donor_windows(exon_chrom_start, exon_chrom_end, strand, lb, ub):
    """Editor windows at an exon's splice donor boundary.

    Verbatim from get_donor_splice_site_vars.py STEP 1. Unlike the acceptor
    case, both windows sit on the SAME side of the boundary and are
    distinguished by a one-base offset:

        ABE spans lb     .. ub - 1
        CBE spans lb + 1 .. ub

    This asymmetry between acceptor and donor is deliberate biology (confirmed),
    not drift between the two scripts, so the two branches are kept separate
    rather than unified behind a parameter.

    Returns a list of (start, end, editor, boundary) tuples.
    """
    abe_lb, abe_ub = lb, ub - 1
    cbe_lb, cbe_ub = lb + 1, ub

    if strand == 1:
        anchor = exon_chrom_end
        return [
            (anchor - abe_ub, anchor - abe_lb, "ABE", anchor),
            (anchor - cbe_ub, anchor - cbe_lb, "CBE", anchor),
        ]

    anchor = exon_chrom_start
    return [
        (anchor + abe_lb, anchor + abe_ub, "ABE", anchor),
        (anchor + cbe_lb, anchor + cbe_ub, "CBE", anchor),
    ]


WINDOW_BUILDERS = {"acceptor": acceptor_windows, "donor": donor_windows}


# ----------------------------------------------------------------------------
# transcript-shared regions  (original STEP 4)
# ----------------------------------------------------------------------------
def acceptor_shared_ranges(exon_chrom_start, exon_chrom_end, strand, lb, ub):
    """The two acceptor ranges an exon contributes to the shared-region search.

    Verbatim from get_acceptor_splice_site_vars.py STEP 4. These coincide with
    the acceptor editor windows by construction in the original; the invariant
    is asserted by a test rather than enforced by sharing one code path, so each
    block stays traceable to its source.
    """
    anchor = exon_chrom_start if strand == 1 else exon_chrom_end
    return [
        (anchor - ub, anchor - lb),
        (anchor + lb, anchor + ub),
    ]


def donor_shared_ranges(exon_chrom_start, exon_chrom_end, strand, lb, ub):
    """The single donor range an exon contributes to the shared-region search.

    Verbatim from get_donor_splice_site_vars.py STEP 4. Note this spans the full
    lb..ub width, NOT the editor-specific widths used for the donor windows, and
    an exon contributes ONE range here where an acceptor exon contributes two.
    """
    if strand == 1:
        anchor = exon_chrom_end
        return [(anchor - ub, anchor - lb)]

    anchor = exon_chrom_start
    return [(anchor + lb, anchor + ub)]


SHARED_RANGE_BUILDERS = {
    "acceptor": acceptor_shared_ranges,
    "donor": donor_shared_ranges,
}


def intersect_region_lists(regions_a, regions_b):
    """Pairwise overlaps between two lists of inclusive ranges.

    Reproduces the `product(...)` / overlap block of both originals. An overlap
    is kept only when `end - start > 0`, i.e. a single shared base does NOT
    count. The original's comment says the opposite of what its code does; the
    code is authoritative and matches the exon-overlap rule used elsewhere in
    the pipeline.
    """
    out = []
    for b_start, b_end in regions_b:
        for a_start, a_end in regions_a:
            start = max(a_start, b_start)
            end = min(a_end, b_end)
            if end - start > 0:
                out.append((start, end))
    return out


def shared_snp_regions(transcript_ranges):
    """Intersect each transcript's ranges down to the regions common to all.

    `transcript_ranges` maps transcript id -> list of (start, end). Starts from
    the first transcript's ranges and folds in the rest, exactly as the
    originals do. A gene with a single transcript keeps that transcript's own
    ranges. Returns a set, so duplicate and reordered overlaps collapse the same
    way the originals' `set(...)` does.
    """
    transcripts = list(transcript_ranges)
    if not transcripts:
        return set()

    shared = list(transcript_ranges[transcripts[0]])
    for transcript in transcripts[1:]:
        if not shared:
            break
        shared = intersect_region_lists(shared, transcript_ranges[transcript])

    return set(shared)


def snp_in_regions(snp_pos, regions):
    """Verbatim from both originals: inclusive membership in any region."""
    return any(start <= snp_pos <= end for start, end in regions)


# ----------------------------------------------------------------------------
# distances  (original STEP 2)
# ----------------------------------------------------------------------------
def compute_distance(pos, boundary, strand):
    """Signed distance from an exon boundary, oriented by strand.

    Verbatim from both originals. On the forward strand a variant downstream of
    the boundary is positive; on the reverse strand the sign is flipped so that
    "downstream" stays positive in transcript orientation.
    """
    if strand == 1:
        return pos - boundary
    else:
        return boundary - pos


# ----------------------------------------------------------------------------
# per-gene, per-site-type evaluation
# ----------------------------------------------------------------------------
def collect_window_hits(gene_exons, site_type, lb, ub, positions, afs, base_editor):
    """Attach variants and distances to every editor window of one site type.

    Combines the originals' STEP 1 (build windows), STEP 2 (attach SNPs and
    distances) and STEP 3 (optional base-editor filter).

    The base-editor filter is applied when the window is built rather than after
    variants are attached. `editor` is fixed at window-construction time, so the
    set of surviving rows is identical either way; doing it early just avoids
    variant lookups for windows that are about to be discarded.

    Returns a list of (pos, af, distance, editor) tuples, one per variant per
    window -- the equivalent of the originals' `explode_parallel_lists` output.
    """
    build_windows = WINDOW_BUILDERS[site_type]
    hits = []

    for transcript, transcript_exons in gene_exons.groupby("ensembl_transcript_id", sort=False):
        strand = transcript_exons["strand"].values[0]
        transcript_exons = transcript_exons.sort_values("rank")

        for row in transcript_exons.itertuples(index=False):
            windows = build_windows(
                row.exon_chrom_start, row.exon_chrom_end, strand, lb, ub
            )

            for start, end, editor, boundary in windows:
                if base_editor in ("ABE", "CBE") and editor != base_editor:
                    continue

                window_positions, window_afs = variants_in_window(
                    positions, afs, start, end
                )
                for pos, af in zip(window_positions, window_afs):
                    hits.append(
                        (int(pos), float(af), compute_distance(pos, boundary, strand), editor)
                    )

    return hits


def build_shared_regions(gene_exons, site_type, lb, ub):
    """Shared regions across all of a gene's transcripts for one site type."""
    build_ranges = SHARED_RANGE_BUILDERS[site_type]
    transcript_ranges = {}

    for transcript, transcript_exons in gene_exons.groupby("ensembl_transcript_id", sort=False):
        strand = transcript_exons["strand"].values[0]
        transcript_exons = transcript_exons.sort_values("rank")

        ranges = []
        for row in transcript_exons.itertuples(index=False):
            ranges.extend(
                build_ranges(row.exon_chrom_start, row.exon_chrom_end, strand, lb, ub)
            )
        transcript_ranges[transcript] = ranges

    return shared_snp_regions(transcript_ranges)


def summarize_variants(hits, shared_regions):
    """Aggregate per-variant base-editor metadata, as the originals' STEP 5 does.

    Note which rows feed the metadata: `hits` covers EVERY window containing the
    variant, including windows belonging to transcripts whose exon is not in a
    shared region. The shared-region check decides only whether a variant is
    kept, not which windows describe it. That is the original behaviour.

    Returns a list of dicts sorted by position. Variants are iterated in sorted
    order rather than set order so the output is byte-reproducible run to run.
    """
    by_pos = {}
    for pos, af, distance, editor in hits:
        entry = by_pos.setdefault(pos, {"af": af, "distances": set(), "editors": set()})
        entry["distances"].add(distance)
        entry["editors"].add(editor)

    records = []
    for pos in sorted(by_pos):
        if not snp_in_regions(pos, shared_regions):
            continue

        entry = by_pos[pos]
        editors = entry["editors"]
        editor = "both ABE and CBE" if len(editors) == 2 else next(iter(editors))

        distances = sorted(entry["distances"])
        records.append(
            {
                "pos": pos,
                "af": entry["af"],
                # Serialized as a sorted ';'-joined list rather than letting
                # pandas write Python's set repr ("{3, 5}"). Same values, same
                # ordering guarantees, but parseable downstream.
                "distance_to_exon_boundary": ";".join(str(d) for d in distances),
                "avg_dist": sum(distances) / len(distances),
                "editor": editor,
            }
        )

    return records


# ----------------------------------------------------------------------------
# input loading and validation
# ----------------------------------------------------------------------------
def parse_snp_region(value, flag):
    """Parse a 'lb-ub' window string into two ints."""
    parts = value.split("-")
    if len(parts) != 2:
        sys.exit(f"ERROR: {flag} must look like 'lb-ub', e.g. '3-21', got {value!r}.")
    try:
        lb, ub = int(parts[0]), int(parts[1])
    except ValueError:
        sys.exit(f"ERROR: {flag} bounds must be integers, got {value!r}.")

    if lb < 0:
        sys.exit(f"ERROR: {flag} lower bound cannot be negative, got {lb}.")
    if ub <= lb:
        sys.exit(
            f"ERROR: {flag} upper bound must be greater than the lower bound, "
            f"got {value!r}. The donor windows span lb..ub-1 and lb+1..ub, which "
            f"are empty unless ub > lb."
        )
    return lb, ub


def exon_table(exon_file, chrom, biotypes):
    """Load the exon file, filter to the requested biotypes and chromosome."""
    exons = pd.read_csv(exon_file, index_col=0, dtype={"chromosome_name": "str"})

    missing = [c for c in REQUIRED_EXON_COLUMNS if c not in exons.columns]
    if missing:
        sys.exit(f"ERROR: {exon_file} is missing required column(s): {', '.join(missing)}.")

    present = set(exons["transcript_biotype"].unique())
    unseen = [b for b in biotypes if b not in present]
    if len(unseen) == len(biotypes):
        sys.exit(
            f"ERROR: none of the requested biotypes ({', '.join(biotypes)}) appear in "
            f"{exon_file}. Found: {', '.join(sorted(present))}."
        )
    if unseen:
        print(
            f"NOTE: these biotypes do not appear in {exon_file}: {', '.join(unseen)}",
            file=sys.stderr,
        )

    exons = exons[exons["transcript_biotype"].isin(biotypes)]
    exons = exons[exons["chromosome_name"] == chrom]

    if exons.empty:
        sys.exit(
            f"ERROR: no genes on chromosome {chrom} in {exon_file} after biotype "
            f"filtering."
        )
    return exons


def parse_args():
    parser = argparse.ArgumentParser(
        description="Find common variants that disrupt splice acceptor or donor "
        "sites via base editing."
    )
    parser.add_argument("--exon_file", required=True,
                        help="Exon annotation CSV for this batch of genes.")
    parser.add_argument("--af_file", required=True,
                        help="Allele frequency file for this chromosome.")
    parser.add_argument("--chrom", required=True,
                        help="Chromosome to process, with or without a 'chr' prefix.")
    parser.add_argument("--af_limit", type=float, default=0.1,
                        help="Minimum allele frequency for a variant to count as common.")
    parser.add_argument("--biotypes", required=True,
                        help="Comma-separated transcript biotypes to keep.")
    parser.add_argument("--acceptor_snp_region", default="4-21",
                        help="Window relative to the acceptor boundary, e.g. '4-21'.")
    parser.add_argument("--donor_snp_region", default="3-21",
                        help="Window relative to the donor boundary, e.g. '3-21'.")
    parser.add_argument("--base_editor", default="both",
                        help="Restrict to one editor: ABE, CBE, both, or ABE/CBE.")
    return parser.parse_args()


# ----------------------------------------------------------------------------
def main():
    args = parse_args()

    chrom = args.chrom.removeprefix("chr")

    if args.af_limit < 0 or args.af_limit > 0.5:
        sys.exit(
            f"ERROR: --af_limit must be between 0-0.5 (inclusive), got {args.af_limit}."
        )
    if args.base_editor not in VALID_BASE_EDITORS:
        sys.exit(
            f"ERROR: --base_editor must be one of {', '.join(VALID_BASE_EDITORS)}, "
            f"got {args.base_editor!r}."
        )

    biotypes = [b.strip() for b in args.biotypes.split(",") if b.strip()]
    if not biotypes:
        sys.exit("ERROR: --biotypes cannot be empty.")

    bounds = {
        "acceptor": parse_snp_region(args.acceptor_snp_region, "--acceptor_snp_region"),
        "donor": parse_snp_region(args.donor_snp_region, "--donor_snp_region"),
    }

    exons = exon_table(args.exon_file, chrom, biotypes)
    positions, afs = load_common_variants_with_af(args.af_file, args.af_limit)

    summary_rows = []
    variant_rows = []

    for gene, gene_exons in exons.groupby("hgnc_symbol", sort=True):
        n_transcripts = gene_exons["ensembl_transcript_id"].nunique()
        gene_positions = set()

        for site_type in SITE_TYPES:
            lb, ub = bounds[site_type]

            shared_regions = build_shared_regions(gene_exons, site_type, lb, ub)
            hits = collect_window_hits(
                gene_exons, site_type, lb, ub, positions, afs, args.base_editor
            )

            if not hits:
                status = "no_variants_in_windows"
                records = []
            elif not shared_regions:
                status = "no_shared_regions"
                records = []
            else:
                records = summarize_variants(hits, shared_regions)
                status = "ok" if records else "no_variants_in_shared_regions"

            summary_rows.append(
                {
                    "gene": gene,
                    "chrom": chrom,
                    "site_type": site_type,
                    "n_transcripts": n_transcripts,
                    "n_shared_regions": len(shared_regions),
                    "n_common_vars": len(records),
                    "status": status,
                }
            )

            for record in records:
                variant_rows.append(
                    {
                        "gene": gene,
                        "chrom": chrom,
                        "site_type": site_type,
                        "snp": record["pos"],
                        "af": record["af"],
                        "distance_to_exon_boundary": record["distance_to_exon_boundary"],
                        "avg_dist": record["avg_dist"],
                        "editor": record["editor"],
                    }
                )
                gene_positions.add(record["pos"])

        gene_variants = pd.DataFrame(
            {"chrom": chrom, "pos": sorted(gene_positions)},
            columns=["chrom", "pos"],
        )
        gene_variants.to_csv(f"{gene}.base_edits.tsv", sep="\t", index=False)

    pd.DataFrame(
        summary_rows,
        columns=["gene", "chrom", "site_type", "n_transcripts", "n_shared_regions",
                 "n_common_vars", "status"],
    ).to_csv("base_edits_summary.tsv", sep="\t", index=False)

    pd.DataFrame(
        variant_rows,
        columns=["gene", "chrom", "site_type", "snp", "af",
                 "distance_to_exon_boundary", "avg_dist", "editor"],
    ).to_csv("base_edits_variants.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()