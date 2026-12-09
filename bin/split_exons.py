#!/usr/bin/env python3
import argparse
import csv
import sys
from collections import defaultdict

def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument('--exon_file', type = str, required = True, help = 'Filtered exon file path.')
    parser.add_argument('--batch_size', type = int, required = True, help = 'Gene batch size per chromosome.')
    parser.add_argument("--gene_col", default="hgnc_symbol", help="Column that identifies a gene")
    parser.add_argument("--chrom_col", default="chromosome_name", help="Column with the chromosome")
    args = parser.parse_args()
    return args

def main():
    args = parse_args()
    if args.batch_size < 1:
        sys.exit("ERROR: --batch_size must be at least 1")

    with open(args.exon_file, newline="") as f:
        lines = f.readlines()
    header_line, data_lines = lines[0], [l for l in lines[1:] if l.strip()]

    header = next(csv.reader([header_line]))
    try:
        gene_i, chrom_i = header.index(args.gene_col), header.index(args.chrom_col)
    except ValueError as e:
        sys.exit(f"ERROR: column not found in header: {e}")

    # gene -> its original lines; gene -> its chromosome
    gene_lines = defaultdict(list)
    gene_chrom = {}
    for line in data_lines:
        row = next(csv.reader([line]))
        gene, chrom = row[gene_i].strip(), row[chrom_i].strip()
        if gene in ("", "NA"):
            sys.exit(f"ERROR: a row has no {args.gene_col}: {line.strip()[:80]}")
        if gene in gene_chrom and gene_chrom[gene] != chrom:
            sys.exit(f"ERROR: gene {gene} appears on chromosomes {gene_chrom[gene]} and {chrom}")
        gene_chrom[gene] = chrom
        gene_lines[gene].append(line)

    # chromosome -> its genes
    chrom_genes = defaultdict(list)
    for gene, chrom in gene_chrom.items():
        chrom_genes[chrom].append(gene)

    n_files = 0
    for chrom, genes in chrom_genes.items():
        genes = sorted(genes)                                   # alphabetical, so batches are reproducible
        for n, start in enumerate(range(0, len(genes), args.batch_size), start=1):
            batch = genes[start:start + args.batch_size]
            out = f"batch_chr{chrom}_{n:03d}.csv"
            with open(out, "w", newline="") as f:
                f.write(header_line)
                for gene in batch:
                    f.writelines(gene_lines[gene])
            n_files += 1
            print(f"{out}\t{len(batch)} genes\t{','.join(batch)}", file=sys.stderr)

    print(f"Wrote {n_files} batch files for {len(gene_chrom)} genes "
          f"on {len(chrom_genes)} chromosomes", file=sys.stderr)


if __name__=="__main__":
    main()