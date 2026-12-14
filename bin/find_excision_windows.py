#!/usr/bin/env python3
"""Compute each gene's excision window.

Replaces the window half of scripts/format_variants/find_variant_region.py. The
GTF parsing it used to do inline now happens upstream in extract_gene_bodies.py;
this script reads that table instead.

Each gene gets a flank upstream and downstream of its body, oriented by strand.
When a gene body table is supplied, the window is then trimmed to avoid
overlapping other protein-coding genes, and the gene is marked as a good
excision candidate only if the trimmed window still fully contains at least one
of its exons.

Output (TSV, one row per gene):

    hgnc_symbol  chrom  excision_start  excision_end  new_excision_start
    new_excision_end  gene_start  gene_end  strand  ensembl_gene_id
    good_excision_candidate  excision_window_size  status
"""

import argparse
import sys

import numpy as np
import pandas as pd

GENE_COLUMNS = [
    "hgnc_symbol", "chromosome_name", "start_position", "end_position",
    "strand", "ensembl_gene_id",
]

EXON_COORD_COLUMNS = ["exon_chrom_start", "exon_chrom_end"]

GENE_BODY_COLUMNS = ["chrom", "start", "end", "gene_name", "gene_id_base"]

OUTPUT_COLUMNS = [
    "hgnc_symbol", "chrom", "excision_start", "excision_end",
    "new_excision_start", "new_excision_end", "gene_start", "gene_end",
    "strand", "ensembl_gene_id", "good_excision_candidate",
    "excision_window_size", "status",
]


# ---------------------------------------------------------------------------
# window geometry
# ---------------------------------------------------------------------------
def excision_window(start_position, end_position, strand,
                    upstream_excision_dist, downstream_excision_dist):
    """Flank a gene body, oriented by strand.

    Verbatim from find_variant_region.py. On the forward strand the upstream
    flank extends below start_position; on the reverse strand upstream is the
    high-coordinate side, so the two distances swap.

    Note that both distances are 50000 in the shipped params, which makes the
    two branches compute identical numbers -- a swapped branch would be
    invisible in a default run. The tests use asymmetric distances.
    """
    if strand == 1:
        return (start_position - upstream_excision_dist,
                end_position + downstream_excision_dist)
    return (start_position - downstream_excision_dist,
            end_position + upstream_excision_dist)


def overlaps(a, b):
    """Return True if two ranges (start, end) overlap at all. Verbatim."""
    return not (a[1] < b[0] or b[1] < a[0])


def encompasses(a, b):
    """Return True if range a is fully encompassed by range b. Verbatim."""
    return (a[0] >= b[0] and a[1] <= b[1])


def restrict_window(goi_start, goi_end, window_start, window_end, other_genes):
    """Trim the window so it avoids other gene bodies.

    Verbatim from find_variant_region.py. Merges the other genes' intervals,
    subtracts them from the window, keeps the leftover subranges that still
    overlap the gene of interest, and returns the widest one -- which may
    exclude part of the gene itself. Returns None when nothing overlapping the
    gene survives.
    """
    other_genes = sorted(other_genes, key=lambda x: x[0])
    merged = []
    for s, e in other_genes:
        if not merged or s > merged[-1][1]:
            merged.append([s, e])
        else:
            merged[-1][1] = max(merged[-1][1], e)

    intervals = [(window_start, window_end)]
    for s, e in merged:
        new_intervals = []
        for a, b in intervals:
            if e < a or s > b:
                new_intervals.append((a, b))
            else:
                if s > a:
                    new_intervals.append((a, s - 1))
                if e < b:
                    new_intervals.append((e + 1, b))
        intervals = new_intervals

    goi_intervals = []
    for a, b in intervals:
        if b >= goi_start and a <= goi_end:
            goi_intervals.append((a, b))

    if not goi_intervals:
        return None

    return max(goi_intervals, key=lambda x: x[1] - x[0])


def encompasses_key_exon(excision_range, exon_starts, exon_ends):
    """Return True if the window fully contains at least one of the gene's exons.

    The original looped transcript by transcript and returned on the first
    encompassed exon, so the grouping never affected the answer: a gene passes
    if ANY of its exons fits inside the window, whichever transcript it belongs
    to. (The `num_exons = max(rank)` line in that loop was computed and never
    used.) Vectorized here over the gene's exons directly.

    Note this is the opposite quantifier from the stage 3 pair filter, which
    requires an exon in EVERY transcript -- a permissive screen followed by a
    strict one.
    """
    window_start, window_end = excision_range
    return bool(np.any((exon_starts >= window_start) & (exon_ends <= window_end)))


# ---------------------------------------------------------------------------
# gene body lookup
# ---------------------------------------------------------------------------
def load_gene_bodies(gene_body_file, genes):
    """Load the gene body table and drop the genes of interest from it.

    Mirrors the original's two exclusions: a gene body is external if its
    gene_name is not among the analysed genes' symbols AND its versionless
    Ensembl id is not among their gene ids.

    `genes` must cover EVERY gene in the analysis, not just the batch being
    processed. The original ran over the whole exon file at once, so all
    analysed genes were excluded together and none could trim another's window.
    Passing only the batch would leave every gene in every other batch looking
    external, and they would trim each other.
    """
    bodies = pd.read_table(gene_body_file)

    missing = [c for c in GENE_BODY_COLUMNS if c not in bodies.columns]
    if missing:
        sys.exit(
            f"ERROR: {gene_body_file} is missing required column(s): "
            f"{', '.join(missing)}. Was it produced by extract_gene_bodies.py?"
        )

    bodies = bodies[~bodies["gene_name"].isin(genes["hgnc_symbol"])]
    bodies = bodies[~bodies["gene_id_base"].isin(genes["ensembl_gene_id"])]

    # One sorted array pair per chromosome. The original rebuilt the full list
    # of gene ranges for the chromosome inside the per-gene loop, which is
    # quadratic; the overlap test below is the same predicate, vectorized.
    by_chrom = {}
    for chrom, chrom_bodies in bodies.groupby("chrom", sort=False):
        by_chrom[chrom] = (
            chrom_bodies["start"].to_numpy(),
            chrom_bodies["end"].to_numpy(),
        )
    return by_chrom


def overlapping_gene_bodies(by_chrom, chrom, window_start, window_end):
    """Gene bodies on `chrom` that overlap the window, as (start, end) tuples.

    `overlaps(a, b)` is `not (a[1] < b[0] or b[1] < a[0])`, which for a gene body
    against a window is `end >= window_start and start <= window_end`. That is
    what the mask computes, so the surviving set is identical to the original's
    list comprehension.
    """
    key = f"chr{chrom}"
    if key not in by_chrom:
        return []
    starts, ends = by_chrom[key]
    mask = (ends >= window_start) & (starts <= window_end)
    return list(zip(starts[mask].tolist(), ends[mask].tolist()))


# ---------------------------------------------------------------------------
# input loading
# ---------------------------------------------------------------------------
def load_exons(exon_file):
    """Read the exon file and return (gene table, exon coordinates by gene).

    No biotype filter is applied, matching the original: stage 1 considers every
    transcript in the file, including non-coding ones, when deciding whether the
    window encompasses an exon.
    """
    exons = pd.read_csv(exon_file, index_col=0, dtype={"chromosome_name": "str"})

    needed = GENE_COLUMNS + EXON_COORD_COLUMNS
    missing = [c for c in needed if c not in exons.columns]
    if missing:
        sys.exit(
            f"ERROR: {exon_file} is missing required column(s): {', '.join(missing)}."
        )

    genes = exons[GENE_COLUMNS].drop_duplicates()

    bad_strand = sorted(set(genes["strand"].unique()) - {1, -1})
    if bad_strand:
        sys.exit(
            f"ERROR: {exon_file} has strand values that are neither 1 nor -1: "
            f"{bad_strand}. The original silently dropped these genes."
        )

    duplicated = genes["hgnc_symbol"][genes["hgnc_symbol"].duplicated()].unique()
    if len(duplicated):
        sys.exit(
            f"ERROR: these genes have more than one set of gene-level coordinates "
            f"in {exon_file}: {', '.join(sorted(duplicated)[:10])}."
        )

    exon_coords = {
        gene: (
            gene_exons["exon_chrom_start"].to_numpy(),
            gene_exons["exon_chrom_end"].to_numpy(),
        )
        for gene, gene_exons in exons.groupby("hgnc_symbol", sort=False)
    }
    return genes, exon_coords


def load_analysed_genes(all_genes_file):
    """Read just the identifier columns of the full exon file.

    Only hgnc_symbol and ensembl_gene_id are needed, so the exon coordinates --
    the bulk of the file -- are never read.
    """
    ident = ["hgnc_symbol", "ensembl_gene_id"]
    try:
        genes = pd.read_csv(all_genes_file, usecols=ident)
    except ValueError as exc:
        sys.exit(
            f"ERROR: {all_genes_file} is missing hgnc_symbol or ensembl_gene_id "
            f"({exc})."
        )
    return genes.drop_duplicates()


def parse_args():
    parser = argparse.ArgumentParser(
        description="Compute each gene's excision window."
    )
    parser.add_argument("--exon_file", required=True,
                        help="Exon annotation CSV for this batch of genes.")
    parser.add_argument("--all_genes_file", default=None,
                        help="Exon annotation CSV covering EVERY gene in the "
                             "analysis, used only to exclude the genes of "
                             "interest from the neighbour list. Defaults to "
                             "--exon_file, which is correct when that file "
                             "already holds the full gene set.")
    parser.add_argument("--upstream_excision_dist", type=int, required=True,
                        help="Bases to extend upstream of the gene body.")
    parser.add_argument("--downstream_excision_dist", type=int, required=True,
                        help="Bases to extend downstream of the gene body.")
    parser.add_argument("--gene_body_file", default=None,
                        help="Gene body TSV from extract_gene_bodies.py. Supplying "
                             "it turns on trimming around neighbouring genes; "
                             "leaving it out keeps the plain flanked window.")
    parser.add_argument("--output", default="excision_coords.tsv",
                        help="Output TSV path.")
    return parser.parse_args()


# ---------------------------------------------------------------------------
def main():
    args = parse_args()

    if args.upstream_excision_dist < 0 or args.downstream_excision_dist < 0:
        sys.exit(
            f"ERROR: excision distances cannot be negative, got "
            f"{args.upstream_excision_dist} and {args.downstream_excision_dist}."
        )

    genes, exon_coords = load_exons(args.exon_file)

    by_chrom = None
    if args.gene_body_file:
        # The exclusion list must cover the whole analysis, not just this batch,
        # or genes in other batches get treated as external and trim each other.
        analysed = load_analysed_genes(args.all_genes_file or args.exon_file)
        if not set(genes["hgnc_symbol"]).issubset(set(analysed["hgnc_symbol"])):
            missing = sorted(set(genes["hgnc_symbol"]) - set(analysed["hgnc_symbol"]))
            sys.exit(
                f"ERROR: --all_genes_file does not contain every gene in "
                f"--exon_file; missing {', '.join(missing[:10])}. It must cover "
                f"the full analysis, otherwise the neighbour list is wrong."
            )
        by_chrom = load_gene_bodies(args.gene_body_file, analysed)

    rows = []
    for gene in genes.itertuples(index=False):
        window_start, window_end = excision_window(
            gene.start_position, gene.end_position, gene.strand,
            args.upstream_excision_dist, args.downstream_excision_dist,
        )

        if by_chrom is None:
            # No trimming: the window stands as flanked and every gene is a
            # candidate, matching the original's else branch.
            new_start, new_end = window_start, window_end
            good_candidate = 1
            status = "no_restriction"
        else:
            others = overlapping_gene_bodies(
                by_chrom, gene.chromosome_name, window_start, window_end
            )
            restricted = restrict_window(
                gene.start_position, gene.end_position,
                window_start, window_end, others,
            )
            if restricted is None:
                new_start, new_end = None, None
                good_candidate = False
                status = "window_blocked_by_neighbours"
            else:
                new_start, new_end = restricted
                starts, ends = exon_coords[gene.hgnc_symbol]
                good_candidate = encompasses_key_exon(restricted, starts, ends)
                status = "ok" if good_candidate else "no_exon_in_window"

        rows.append({
            "hgnc_symbol": gene.hgnc_symbol,
            "chrom": gene.chromosome_name,
            "excision_start": window_start,
            "excision_end": window_end,
            "new_excision_start": new_start,
            "new_excision_end": new_end,
            "gene_start": gene.start_position,
            "gene_end": gene.end_position,
            "strand": gene.strand,
            "ensembl_gene_id": gene.ensembl_gene_id,
            "good_excision_candidate": good_candidate,
            "excision_window_size": (
                None if new_start is None else new_end - new_start
            ),
            "status": status,
        })

    table = pd.DataFrame(rows, columns=OUTPUT_COLUMNS)
    # A gene whose window is fully blocked has no coordinates, and a plain NaN
    # would turn these columns into floats for every gene in the batch. Nullable
    # Int64 keeps them integers with a blank for the missing entries.
    for column in ("new_excision_start", "new_excision_end", "excision_window_size"):
        table[column] = pd.to_numeric(table[column], errors="coerce").astype("Int64")
    # Sorted by gene so the output is byte-reproducible. The original emitted
    # reverse-strand genes first, then forward-strand, as an artifact of
    # concatenating the two frames.
    table = table.sort_values("hgnc_symbol")
    table.to_csv(args.output, sep="\t", index=False)

    # `== True` matches both the bool and the int 1 the two branches produce,
    # since True == 1 in Python; counting them separately would double count.
    n_good = int((table["good_excision_candidate"] == True).sum())
    print(
        f"{len(table)} genes, {n_good} good excision candidates -> {args.output}",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()