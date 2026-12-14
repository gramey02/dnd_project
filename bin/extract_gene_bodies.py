#!/usr/bin/env python3
"""Extract protein-coding gene bodies from a GENCODE GTF.

Splits the GTF-parsing half out of the original
scripts/format_variants/find_variant_region.py, which parsed the annotation
inline on every run. The output is a small table that the window step reads
instead, so the annotation is parsed once and reused.

Only the parsing is moved. Which rows survive is unchanged: reference
chromosomes, feature == 'gene', gene_type == 'protein_coding'. Excluding the
genes of interest themselves stays in the window step, because that depends on
the exon file rather than on the annotation.

Output (TSV, one row per gene):

    chrom  start  end  gene_name  gene_id_base
"""

import argparse
import sys

import pandas as pd

GTF_COLUMNS = [
    "chrom", "source", "feature", "start", "end",
    "score", "strand", "frame", "attribute",
]

# chr1..chr22 plus chrX, as in the original
DEFAULT_REF_CHROMS = [f"chr{n}" for n in range(1, 23)] + ["chrX"]

OUTPUT_COLUMNS = ["chrom", "start", "end", "gene_name", "gene_id_base"]

REQUIRED_ATTRIBUTES = ["gene_id", "gene_type", "gene_name"]


def parse_gtf_attributes(attr):
    """Parse a GTF attribute string into a dict.

    Verbatim from find_variant_region.py: accepts both the GTF `key "value"`
    form and the GFF3 `key=value` form.
    """
    out = {}
    for field in attr.strip().rstrip(";").split(";"):
        field = field.strip()
        if not field:
            continue
        if " " in field:
            k, v = field.split(" ", 1)
            out[k] = v.strip().strip('"')
        elif "=" in field:
            k, v = field.split("=", 1)
            out[k] = v
    return out


def strip_version(gene_ids):
    """Drop the version suffix from Ensembl gene IDs (ENSG000001.14 -> ENSG000001)."""
    return gene_ids.astype("string").str.split(".", n=1, expand=True, regex=False)[0]


def read_gene_rows(gtf_file, ref_chroms, chunksize):
    """Read the GTF, keeping only gene rows on the reference chromosomes.

    The original parsed every attribute string in the file -- all features, so
    exons, transcripts, CDS and UTRs too -- and filtered afterwards. `chrom` and
    `feature` are plain columns, so filtering on them first is equivalent: a row
    survives if and only if it passes the same three tests either way, and the
    attributes of a dropped row are never read. On a full GENCODE annotation
    this skips the attribute parse for the large majority of lines.

    Reading in chunks keeps peak memory flat rather than materializing the whole
    annotation first.
    """
    keep = []
    reader = pd.read_csv(
        gtf_file,
        sep="\t",
        comment="#",
        names=GTF_COLUMNS,
        dtype={
            # NOTE: the original set a dtype for "seqname", which is not one of
            # its column names, so the setting never applied. The column is
            # "chrom".
            "chrom": "string",
            "source": "string",
            "feature": "string",
            "start": "int64",
            "end": "int64",
            "score": "string",
            "strand": "string",
            "frame": "string",
        },
        keep_default_na=False,
        engine="c",
        chunksize=chunksize,
    )

    for chunk in reader:
        chunk = chunk[(chunk["feature"] == "gene") & (chunk["chrom"].isin(ref_chroms))]
        if not chunk.empty:
            keep.append(chunk)

    if not keep:
        return pd.DataFrame(columns=GTF_COLUMNS)
    return pd.concat(keep, ignore_index=True)


def gene_body_table(gtf_file, ref_chroms, gene_type, chunksize=1_000_000):
    """Build the protein-coding gene body table."""
    genes = read_gene_rows(gtf_file, ref_chroms, chunksize)
    if genes.empty:
        sys.exit(
            f"ERROR: no 'gene' rows on the reference chromosomes in {gtf_file}. "
            f"Expected chromosomes like {ref_chroms[0]}; is this a GENCODE GTF?"
        )

    attributes = pd.DataFrame(genes["attribute"].map(parse_gtf_attributes).tolist())

    missing = [c for c in REQUIRED_ATTRIBUTES if c not in attributes.columns]
    if missing:
        sys.exit(
            f"ERROR: gene rows in {gtf_file} are missing required attribute(s): "
            f"{', '.join(missing)}."
        )

    genes = pd.concat(
        [genes.drop(columns="attribute").reset_index(drop=True), attributes], axis=1
    )
    genes["gene_id_base"] = strip_version(genes["gene_id"])
    genes = genes[genes["gene_type"] == gene_type]

    if genes.empty:
        sys.exit(
            f"ERROR: no genes of type {gene_type!r} in {gtf_file}. "
            f"Found: {', '.join(sorted(attributes['gene_type'].unique())[:10])}."
        )

    # Sorted so the output is byte-reproducible. The window step sorts and
    # merges these intervals itself, so order carries no meaning.
    chrom_order = {chrom: i for i, chrom in enumerate(ref_chroms)}
    genes = genes.assign(_chrom_rank=genes["chrom"].map(chrom_order))
    genes = genes.sort_values(["_chrom_rank", "start", "end", "gene_id_base"])

    return genes[OUTPUT_COLUMNS].reset_index(drop=True)


def parse_args():
    parser = argparse.ArgumentParser(
        description="Extract protein-coding gene bodies from a GENCODE GTF."
    )
    parser.add_argument("--gtf_file", required=True,
                        help="GENCODE annotation GTF; .gz is read transparently.")
    parser.add_argument("--output", default="gene_bodies.tsv",
                        help="Output TSV path.")
    parser.add_argument("--gene_type", default="protein_coding",
                        help="GTF gene_type to keep.")
    parser.add_argument("--ref_chroms", default=",".join(DEFAULT_REF_CHROMS),
                        help="Comma-separated chromosomes to keep.")
    parser.add_argument("--chunksize", type=int, default=1_000_000,
                        help="Rows per read chunk.")
    return parser.parse_args()


def main():
    args = parse_args()

    ref_chroms = [c.strip() for c in args.ref_chroms.split(",") if c.strip()]
    if not ref_chroms:
        sys.exit("ERROR: --ref_chroms cannot be empty.")
    if args.chunksize < 1:
        sys.exit(f"ERROR: --chunksize must be positive, got {args.chunksize}.")

    genes = gene_body_table(args.gtf_file, ref_chroms, args.gene_type, args.chunksize)
    genes.to_csv(args.output, sep="\t", index=False)

    print(
        f"{len(genes)} {args.gene_type} gene bodies across "
        f"{genes['chrom'].nunique()} chromosomes -> {args.output}",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()