#!/usr/bin/env python3
"""Keep only indel variants that consistently induce NMD across a gene's transcripts.

Runs on one batch of genes from a single chromosome. Reads the per-gene variant
files from find_indel_variants.py and, for each gene, checks every variant against
the five NMD-escape rules in every coding transcript. Writes
{gene}.indels_nmd.tsv (chrom, pos) and a per-variant summary.

Replaces scripts/NMD/Annot_NMD_escape.py.

NMD escape rules (a variant escapes NMD in a transcript if ANY of these hold):
  1. it falls in the last exon
  2. it falls in the last --penultimate_rule bases of the penultimate exon
  3. it falls within --cds_rule bases of the coding start site
  4. the transcript has a single exon
  5. it falls in an exon longer than --exon_length_rule
A variant that satisfies none of them induces NMD in that transcript.

A gene with no coding transcript cannot undergo NMD at all, so its variants are
carried forward unchanged and marked no_coding_transcripts in the summary.
"""

import argparse
import sys
from pathlib import Path
import pandas as pd

DEFAULT_BIOTYPES = "protein_coding,nonsense_mediated_decay,non_stop_decay,lncRNA,miRNA"
SUMMARY_COLUMNS = ["gene", "chrom", "pos", "n_transcripts",
                   "n_inducing", "n_escaping", "call"]


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--exon_file", required=True,
                   help="Exon/transcript CSV for one batch of genes (one chromosome)")
    p.add_argument("--variant_files", required=True, nargs="+",
                   help="Per-gene variant files from find_indel_variants.py")
    p.add_argument("--chrom", required=True, help="Chromosome of the batch, e.g. 8 or chr8")
    p.add_argument("--penultimate_rule", type=int, required=True,
                   help="Bases at the end of the penultimate exon that escape NMD (rule 2)")
    p.add_argument("--cds_rule", type=int, required=True,
                   help="Bases after the coding start site that escape NMD (rule 3)")
    p.add_argument("--exon_length_rule", type=int, required=True,
                   help="Variants in exons longer than this escape NMD (rule 5)")
    p.add_argument("--biotypes", default=DEFAULT_BIOTYPES,
                   help="Comma-separated transcript biotypes to include")
    p.add_argument("--keep_inconsistent", action="store_true",
                   help="Also carry forward variants that induce NMD in some transcripts "
                        "but escape in others (default: drop them). Variants in genes with "
                        "no coding transcript are always carried forward, since NMD cannot "
                        "be evaluated for them.")
    p.add_argument("--summary_out", default="indels_nmd_summary.tsv",
                   help="Name of the batch summary file")
    return p.parse_args()


def load_gene_variants(variant_files):
    """Return {gene: sorted list of positions} from per-gene variant TSVs.

    The gene name is taken from the file name, so DOCK5.indels.tsv -> DOCK5.
    A file with only a header gives an empty list, which is a valid result.
    """
    variants = {}
    for path in variant_files:
        gene = Path(path).name.split(".")[0]
        df = pd.read_csv(path, sep="\t")
        variants[gene] = sorted(int(p) for p in df["pos"].unique())
    return variants


def coding_transcripts(gene_exons):
    """Return [(transcript_id, its exon rows), ...] for transcripts with a coding sequence.

    Transcripts with no coding sequence (lncRNA, miRNA and similar) cannot undergo
    NMD, so they are excluded rather than voting on whether a variant induces it.
    """
    out = []
    for transcript, rows in gene_exons.groupby("ensembl_transcript_id", sort=True):
        if rows["genomic_coding_start"].notna().any() and rows["genomic_coding_end"].notna().any():
            out.append((transcript, rows))
    return out


def nmd_escape_reasons(transcript_exons, positions,
                       penultimate_rule, cds_rule, exon_length_rule):
    """Return {position: set of escape-rule numbers it satisfies}.

    An empty set means the variant induces NMD in this transcript.
    transcript_exons must be the exon rows of ONE coding transcript.
    """
    reasons = {pos: set() for pos in positions}
    if not positions:
        return reasons

    ranks = transcript_exons["rank"]
    total_exons = int(ranks.max())
    strand = int(transcript_exons["strand"].iloc[0])

    # Rule 4: a single-exon transcript has no exon junctions, so nothing induces NMD
    if total_exons <= 1:
        for pos in positions:
            reasons[pos].add(4)
        return reasons

    # Rule 1: the last exon
    last = transcript_exons[ranks == total_exons]
    last_start = last["exon_chrom_start"].iloc[0]
    last_end = last["exon_chrom_end"].iloc[0]
    for pos in positions:
        if last_start <= pos <= last_end:
            reasons[pos].add(1)

    # Rule 2: the last penultimate_rule bases of the penultimate exon, in transcript direction
    penult = transcript_exons[ranks == total_exons - 1]
    if not penult.empty:
        p_start = penult["exon_chrom_start"].iloc[0]
        p_end = penult["exon_chrom_end"].iloc[0]
        if strand == 1:
            low, high = p_end - penultimate_rule, p_end
        else:
            low, high = p_start, p_start + penultimate_rule
        for pos in positions:
            if low <= pos <= high:
                reasons[pos].add(2)

    # Rule 3: within cds_rule bases of the coding start, in transcript direction
    if strand == 1:
        coding_start = transcript_exons["genomic_coding_start"].dropna().min()
        low, high = coding_start, coding_start + cds_rule
    else:
        coding_start = transcript_exons["genomic_coding_end"].dropna().max()
        low, high = coding_start - cds_rule, coding_start
    if pd.isna(coding_start):
        raise ValueError("nmd_escape_reasons needs a coding transcript; "
                         "filter with coding_transcripts() first")
    for pos in positions:
        if low <= pos <= high:
            reasons[pos].add(3)

    # Rule 5: the exon containing the variant is longer than exon_length_rule
    for pos in positions:
        containing = transcript_exons[(transcript_exons["exon_chrom_start"] <= pos)
                                      & (pos <= transcript_exons["exon_chrom_end"])]
        if containing.empty:
            raise ValueError(
                f"position {pos} falls outside every exon of transcript "
                f"{transcript_exons['ensembl_transcript_id'].iloc[0]}; variants should come "
                f"from regions shared by all transcripts")
        length = containing["exon_chrom_end"].iloc[0] - containing["exon_chrom_start"].iloc[0]
        if length > exon_length_rule:
            reasons[pos].add(5)

    return reasons


def classify_gene_variants(transcripts, positions,
                           penultimate_rule, cds_rule, exon_length_rule):
    """Return a DataFrame with one row per position: how many transcripts it induces
    NMD in, how many it escapes in, and the overall call.

    call is induces_nmd or escapes_nmd only when every coding transcript agrees;
    otherwise inconsistent. A gene with no coding transcripts gets
    no_coding_transcripts, meaning NMD could not be evaluated for that variant.
    """
    induces = {pos: 0 for pos in positions}
    escapes = {pos: 0 for pos in positions}
    for _, rows in transcripts:
        for pos, fired in nmd_escape_reasons(rows, positions, penultimate_rule,
                                             cds_rule, exon_length_rule).items():
            if fired:
                escapes[pos] += 1
            else:
                induces[pos] += 1

    n_transcripts = len(transcripts)
    rows = []
    for pos in sorted(positions):
        if n_transcripts == 0:
            call = "no_coding_transcripts"
        elif induces[pos] == n_transcripts:
            call = "induces_nmd"
        elif escapes[pos] == n_transcripts:
            call = "escapes_nmd"
        else:
            call = "inconsistent"
        rows.append({"pos": pos, "n_transcripts": n_transcripts,
                     "n_inducing": induces[pos], "n_escaping": escapes[pos], "call": call})
    return pd.DataFrame(rows, columns=["pos", "n_transcripts",
                                       "n_inducing", "n_escaping", "call"])


def main():
    args = parse_args()
    chrom = args.chrom.removeprefix("chr")
    biotypes = [b.strip() for b in args.biotypes.split(",") if b.strip()]
    if not biotypes or args.biotypes.strip().lower() in ("null", "none"):
        sys.exit("ERROR: --biotypes is empty; give a comma-separated list of transcript biotypes")

    exons = pd.read_csv(args.exon_file, index_col=0, dtype={"chromosome_name": "str"})
    exons = exons[exons["chromosome_name"] == chrom]
    if exons.empty:
        sys.exit(f"ERROR: no genes on chromosome '{chrom}' in {args.exon_file}")
    exons = exons[exons["transcript_biotype"].isin(biotypes)]

    # NMD cannot be evaluated without a coding transcript, so those variants pass
    # through unfiltered rather than being dropped
    carried = {"induces_nmd", "no_coding_transcripts"}
    if args.keep_inconsistent:
        carried.add("inconsistent")

    variants = load_gene_variants(args.variant_files)
    summaries = []
    for gene in sorted(variants):
        gene_exons = exons[exons["hgnc_symbol"] == gene]
        if gene_exons.empty and variants[gene]:
            print(f"WARNING: {gene} has variants but no rows in the exon file; "
                  f"its variants are carried through unfiltered", file=sys.stderr)

        transcripts = coding_transcripts(gene_exons)
        calls = classify_gene_variants(transcripts, variants[gene], args.penultimate_rule,
                                       args.cds_rule, args.exon_length_rule)

        kept = calls.loc[calls["call"].isin(carried), "pos"]
        pd.DataFrame({"chrom": chrom, "pos": kept}).to_csv(
            f"{gene}.indels_nmd.tsv", sep="\t", index=False)

        calls.insert(0, "chrom", chrom)
        calls.insert(0, "gene", gene)
        summaries.append(calls)
        print(f"{gene}: {len(transcripts)} coding transcripts, "
              f"{len(variants[gene])} variants in, {len(kept)} kept", file=sys.stderr)

    summary = (pd.concat(summaries, ignore_index=True) if summaries
               else pd.DataFrame(columns=SUMMARY_COLUMNS))
    summary.to_csv(args.summary_out, sep="\t", index=False)
    print(f"Wrote {len(variants)} gene files and {args.summary_out}", file=sys.stderr)


if __name__ == "__main__":
    main()