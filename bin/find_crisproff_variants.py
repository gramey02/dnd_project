#!/usr/bin/env python3
"""Find common variants in gene promoters targetable by CRISPRoff (epigenetic silencing).

Runs on one batch of genes from a single chromosome. For each gene it computes the
promoter region shared by all of its transcripts, gates the gene on promoter GC
content or CpG-island overlap, and reports the common variants inside that region.
Writes {gene}.crisproff.tsv (chrom, pos; header only if none) and a batch summary.

Replaces the core of scripts/get_common_vars/epi_silencing/promoter_common_vars.py.

Two deliberate changes from that script:
  - multiallelic positions are kept once rather than dropped entirely, matching
    find_indel_variants.py
  - a shared promoter region requires an overlap > 0, not >= 0, matching the
    shared-exon rule in find_indel_variants.py
"""

import argparse
import sys

import numpy as np
import pandas as pd
import pysam

from find_indel_variants import load_common_variants, variants_in_regions

DEFAULT_BIOTYPES = "protein_coding,nonsense_mediated_decay,non_stop_decay,lncRNA,miRNA"
CPG_COLUMNS = ["chrom", "chromStart", "chromEnd", "cpg_name", "length",
               "cpgNum", "gcNum", "perCpg", "perGc", "obsExp"]
SUMMARY_COLUMNS = ["gene", "chrom", "n_transcripts", "promoter_start", "promoter_end",
                   "avg_promoter_gc_percent", "overlaps_cpg_island", "n_common_vars", "status"]


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--exon_file", required=True,
                   help="Exon/transcript CSV for one batch of genes (one chromosome)")
    p.add_argument("--af_file", required=True,
                   help="Allele-frequency file for the batch's chromosome")
    p.add_argument("--chrom", required=True, help="Chromosome of the batch, e.g. 8 or chr8")
    p.add_argument("--af_limit", type=float, required=True,
                   help="Keep variants with af_limit <= AF <= 1 - af_limit")
    p.add_argument("--cpg_file", required=True, help="CpG island intervals (UCSC format)")
    p.add_argument("--ref_genome_fasta", required=True,
                   help="Reference genome FASTA; its .fai index must sit alongside it")
    p.add_argument("--promoter_ud", type=int, required=True,
                   help="Bases upstream of the TSS where the promoter starts")
    p.add_argument("--promoter_dd", type=int, required=True,
                   help="Bases downstream of the TSS where the promoter ends")
    p.add_argument("--intersection", type=int, required=True,
                   help="Minimum overlap with a CpG island to count as overlapping")
    p.add_argument("--gc_threshold", type=float, required=True,
                   help="Minimum average promoter GC percent when --use_islands is false")
    p.add_argument("--use_islands", default="False",
                   help="Gate genes on CpG-island overlap (True) or GC content (False)")
    p.add_argument("--biotypes", default=DEFAULT_BIOTYPES,
                   help="Comma-separated transcript biotypes to include")
    p.add_argument("--summary_out", default="crisproff_summary.tsv",
                   help="Name of the batch summary file")
    return p.parse_args()


def promoter_window(tss, strand, promoter_ud, promoter_dd):
    """Return the (start, end) promoter window around a transcription start site.

    "Upstream" is lower coordinates on the + strand and higher on the - strand, so
    the two distances trade places. This matches promoter_common_vars.py exactly.
    """
    if strand == 1:
        return tss - promoter_ud, tss + promoter_dd
    return tss - promoter_dd, tss + promoter_ud


def shared_promoter_region(promoter_starts, promoter_ends):
    """Return the (start, end) promoter region shared by all of a gene's transcripts.

    Returns None when the transcripts' promoters do not overlap by more than one base.
    """
    start, end = max(promoter_starts), min(promoter_ends)
    if end - start > 0:
        return int(start), int(end)
    return None


def promoter_gc_percent(chrom, start, end, fasta):
    """Return the GC percentage of a region, read from an open pysam FASTA object."""
    seq = fasta.fetch(start=start, end=end, region=str(chrom)).lower()
    return (seq.count("c") + seq.count("g")) / (end - start) * 100


def overlaps_cpg_island(region, cpg_islands, intersection):
    """True when the region overlaps any CpG island by at least `intersection` bases."""
    if cpg_islands.empty:
        return False
    start, end = region
    overlap = (np.minimum(cpg_islands["chromEnd"], end)
               - np.maximum(cpg_islands["chromStart"], start))
    return bool((overlap >= intersection).any())


def transcript_table(exon_file, chrom, biotypes):
    """Read the batch exon file and collapse it to one row per transcript."""
    df = pd.read_csv(exon_file, index_col=0, dtype={"chromosome_name": "str"})
    df = df[df["chromosome_name"] == chrom]
    if df.empty:
        sys.exit(f"ERROR: no genes on chromosome '{chrom}' in {exon_file}")
    df = df[df["transcript_biotype"].isin(biotypes)]
    keep = ["hgnc_symbol", "ensembl_gene_id", "ensembl_transcript_id", "chromosome_name",
            "strand", "transcription_start_site"]
    return df[keep].drop_duplicates().reset_index(drop=True)


def main():
    args = parse_args()
    chrom = args.chrom.removeprefix("chr")
    biotypes = [b.strip() for b in args.biotypes.split(",") if b.strip()]
    if not biotypes or args.biotypes.strip().lower() in ("null", "none"):
        sys.exit("ERROR: --biotypes is empty; give a comma-separated list of transcript biotypes")
    use_islands = str(args.use_islands).strip().lower() in ("true", "1", "yes")

    # check validity of inputs
    if args.promoter_dd<0 or args.promoter_ud<0:
        sys.exit(f"ERROR: --promoter_dd and promoter_ud (Promoter distance) cannot be negative, got {args.promoter_dd} and {args.promoter_ud}.")
    if args.intersection<0:
        sys.exit(f"ERROR: --intersection (Minimum intersection between CpG islands and promoters) cannot be negative, got {args.intersection}.")
    if args.gc_threshold<0 or args.gc_threshold>100:
        sys.exit(f"ERROR: --gc_threshold (GC content threshold for promoter) must be a percentage between 0-100, got {args.gc_threshold}.")
    if args.af_limit<0 or args.af_limit>0.5:
        sys.exit(f"ERROR: --af_limit (Minor allele frequency threshold) must be between 0-0.5 (inclusive), got {args.af_limit}.")
    if args.promoter_ud + args.promoter_dd == 0:
        sys.exit("ERROR: --promoter_ud and --promoter_dd cannot both be 0; the promoter window would have zero width.")

    transcripts = transcript_table(args.exon_file, chrom, biotypes)

    cpg = pd.read_table(args.cpg_file, header=0, names=CPG_COLUMNS)
    for col in ("chromStart", "chromEnd"):
        if not pd.api.types.is_numeric_dtype(cpg[col]):
            sys.exit(f"ERROR: {args.cpg_file} column {col} is not numeric; "
                     f"is the header line being read as data?")
    cpg = cpg[cpg["chrom"] == f"chr{chrom}"]

    common_positions = load_common_variants(args.af_file, args.af_limit)
    fasta = pysam.Fastafile(args.ref_genome_fasta)

    # promoter window and GC content per transcript
    windows = [promoter_window(row.transcription_start_site, row.strand,
                               args.promoter_ud, args.promoter_dd)
               for row in transcripts.itertuples()]
    transcripts["promoter_start"] = [w[0] for w in windows]
    transcripts["promoter_end"] = [w[1] for w in windows]
    transcripts["gc_percent"] = [
        promoter_gc_percent(row.chromosome_name, row.promoter_start, row.promoter_end, fasta)
        for row in transcripts.itertuples()]

    rows = []
    for gene in sorted(transcripts["hgnc_symbol"].unique()):
        gene_rows = transcripts[transcripts["hgnc_symbol"] == gene]
        avg_gc = gene_rows["gc_percent"].mean()
        region = shared_promoter_region(gene_rows["promoter_start"], gene_rows["promoter_end"])

        on_island = False
        positions = np.array([], dtype=int)
        if region is None:
            status = "no_shared_promoter_region"
        else:
            on_island = overlaps_cpg_island(region, cpg, args.intersection)
            if use_islands and not on_island:
                status = "no_cpg_island_overlap"
            elif not use_islands and avg_gc < args.gc_threshold:
                status = "fails_gc_threshold"
            else:
                status = "ok"
                positions = variants_in_regions([region], common_positions)

        pd.DataFrame({"chrom": chrom, "pos": positions}).to_csv(
            f"{gene}.crisproff.tsv", sep="\t", index=False)
        rows.append({"gene": gene, "chrom": chrom, "n_transcripts": len(gene_rows),
                     "promoter_start": region[0] if region else None,
                     "promoter_end": region[1] if region else None,
                     "avg_promoter_gc_percent": round(avg_gc, 2),
                     "overlaps_cpg_island": int(on_island),
                     "n_common_vars": len(positions), "status": status})

    pd.DataFrame(rows, columns=SUMMARY_COLUMNS).to_csv(args.summary_out, sep="\t", index=False)
    print(f"chr{chrom}: {len(common_positions)} common positions, {len(rows)} genes",
          file=sys.stderr)


if __name__ == "__main__":
    main()