import pytest
import numpy as np
import pandas as pd
import sys
from find_indel_variants import shared_exonic_regions, load_common_variants,  variants_in_regions, main

BIOTYPES = ["protein_coding", "nonsense_mediated_decay", "non_stop_decay", "lncRNA", "miRNA"]


def make_gene(exons):
    """Build exon rows for one gene from (transcript, biotype, start, end) tuples."""
    return pd.DataFrame(exons, columns=["ensembl_transcript_id", "transcript_biotype",
                                        "exon_chrom_start", "exon_chrom_end"])

## -------------- test shared exonic regions
# define test cases
some_overlap_transcripts = [
        ("T1", "protein_coding", 100, 200),
        ("T1", "protein_coding", 300, 400),
        ("T2", "protein_coding", 150, 350),
    ]
single_transcript = [
    ("T1", "protein_coding", 150, 250),
    ("T1", "protein_coding", 300, 500),
    ("T1", "protein_coding", 610, 630)
]
one_base_overlap = [
    ("T1", "protein_coding", 100, 200),
    ("T2", "protein_coding", 200, 300)
]
invalid_biotype_no_other = [
    ("T1", "retained_intron", 100, 200),
    ("T1", "retained_intron", 200, 300)
]
invalid_biotype_other_transcript_available = [
    ("T1", "retained_intron", 100, 120),    # if NOT ignored, nothing would be shared
    ("T2", "protein_coding", 150, 250),
    ("T3", "protein_coding", 240, 300),
]
no_overlap_transcripts = [
    ("T1", "protein_coding", 100,200),
    ("T2", "protein_coding", 400, 500)
]
three_transcripts =[
    ("T1", "protein_coding", 100,600),
    ("T2", "protein_coding", 150, 500),
    ("T2", "protein_coding", 550,600),
    ("T3", "protein_coding", 150, 300),
    ("T3", "protein_coding", 400, 575),
    ("T3", "protein_coding", 650,700)
]

@pytest.mark.parametrize("gene_exons, expected", [
    (some_overlap_transcripts, [(150, 200), (300, 350)]),
    (single_transcript, [(150, 250), (300, 500), (610, 630)]),
    (one_base_overlap, []),
    (invalid_biotype_no_other, []),
    (invalid_biotype_other_transcript_available, [(240, 250)]),
    (no_overlap_transcripts, []),
    (three_transcripts, [(150, 300), (400, 500), (550, 575)])],
    ids=["some_overlap", "single_transcript", "one_base_overlap", "invalid_biotype_only",
    "invalid_biotype_ignored", "no_overlap", "three_transcripts"])
def test_overlap_output(gene_exons, expected):
    gene = make_gene(gene_exons)
    assert shared_exonic_regions(gene, BIOTYPES) == expected



## ----------- test load common variants
def write_af_file(path, rows):
    """Write a minimal allele-frequency file from (pos, af) pairs.

    Matches the real TGP_chr{N}_afs.txt format: 12 space-separated columns,
    no header. Only pos (2nd column) and af (7th column) matter to
    load_common_variants; the other columns are filler.
    """
    lines = [f"8 {pos} A G 1 2 {af} 0 0 0 0 0" for pos, af in rows]
    path.write_text("\n".join(lines) + "\n")
    return path

@pytest.mark.parametrize("rows, expected", [
    # lower cutoff: 0.05 dropped, exactly 0.1 kept
    ([(100, 0.3), (200, 0.05), (300, 0.1)], [100, 300]),
    # upper cutoff: 0.91 dropped, exactly 0.9 kept
    ([(100, 0.3), (200, 0.91), (300, 0.9)], [100, 300]),
    # multiallelic site: one position, alleles 0.3 (pass), 0.02 (fail), 0.15 (pass) -> listed once
    ([(100, 0.3), (100, 0.02), (100, 0.15)], [100]),
], ids=["lower_cutoff_inclusive", "upper_cutoff_inclusive", "multiallelic_deduplicated"])

def test_load_common_variants(tmp_path, rows, expected):
    af_file = write_af_file(tmp_path / "TGP_chr8_afs.txt", rows)
    assert load_common_variants(af_file, 0.1).tolist() == expected


## ------------ test variants_in_regions
@pytest.mark.parametrize("regions, positions, expected", [
    # boundaries are inclusive: 100 and 200 found; 99 and 201 just outside
    ([(100, 200)], [99, 100, 150, 200, 201], [100, 150, 200]),
    # no regions -> nothing found
    ([], [99, 100, 150, 200, 201], []),
    # no common positions on the chromosome -> nothing found
    ([(100, 200)], [], []),
    # positions in two separate regions; the gap between them is skipped
    ([(100, 200), (300, 400)], [150, 250, 350], [150, 350]),
    # overlapping regions: a position in both is still reported once
    ([(100, 200), (150, 250)], [175], [175]),
], ids=["inclusive_boundaries", "no_regions", "no_positions",
        "two_regions", "overlapping_regions_dedup"])
def test_variants_in_regions(regions, positions, expected):
    common_positions = np.array(positions, dtype=int)
    assert variants_in_regions(regions, common_positions).tolist() == expected

## -------------- test proper chromosome passing
def write_exon_file(path, rows):
    """Write a minimal exon CSV from (gene, transcript, chrom, biotype, start, end) tuples."""
    df = pd.DataFrame(rows, columns=["hgnc_symbol", "ensembl_transcript_id", "chromosome_name",
                                     "transcript_biotype", "exon_chrom_start", "exon_chrom_end"])
    df.to_csv(path)          # the index becomes the first, unnamed column
    return path

@pytest.mark.parametrize("chrom", ["3", "chr3", "X"],
                         ids=["wrong_number", "wrong_with_chr_prefix", "wrong_letter"])
def test_main_wrong_chrom_errors(tmp_path, monkeypatch, chrom):
    exon_file = write_exon_file(tmp_path / "batch.csv", [
        ("GENEA", "T1", "8", "protein_coding", 100, 200),
    ])
    af_file = write_af_file(tmp_path / "TGP_chr8_afs.txt", [(150, 0.3)])

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys, "argv", [
        "find_indel_variants.py",
        "--exon_file", str(exon_file), "--af_file", str(af_file),
        "--chrom", str(chrom), "--af_limit", "0.1",
    ])
    with pytest.raises(SystemExit, match="no genes on chromosome"):
        main()



@pytest.mark.parametrize("chrom", ["8", "chr8"], ids=["plain", "chr_prefix"])
def test_main_writes_gene_files_and_summary(tmp_path, monkeypatch, chrom):
    exon_file = write_exon_file(tmp_path / "batch.csv", [
        ("GENEA", "T1", "8", "protein_coding", 100, 200),   # contains position 150
        ("GENEB", "T2", "8", "protein_coding", 500, 600),   # contains no common positions
    ])
    af_file = write_af_file(tmp_path / "TGP_chr8_afs.txt", [(150, 0.3), (900, 0.3)])

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys, "argv", [
        "find_indel_variants.py",
        "--exon_file", str(exon_file), "--af_file", str(af_file),
        "--chrom", chrom, "--af_limit", "0.1",
    ])

    main()      # no pytest.raises: this run should finish normally

    gene_a = pd.read_csv(tmp_path / "GENEA.indels.tsv", sep="\t")
    assert gene_a["pos"].tolist() == [150]
    assert gene_a["chrom"].astype(str).tolist() == ["8"]       # written without "chr"

    gene_b = pd.read_csv(tmp_path / "GENEB.indels.tsv", sep="\t")
    assert len(gene_b) == 0                                     # header only (strategy contract)
    assert list(gene_b.columns) == ["chrom", "pos"]

    summary = pd.read_csv(tmp_path / "indels_summary.tsv", sep="\t")
    assert summary.set_index("gene")["status"].to_dict() == {"GENEA": "ok", "GENEB": "ok"}
    assert summary.set_index("gene")["n_common_vars"].to_dict() == {"GENEA": 1, "GENEB": 0}


# ------- test that invalid --biotypes values stop the run
@pytest.mark.parametrize("biotypes, message", [
    ("protein-coding", "none of the --biotypes"),   # typo: matches nothing in the file
    ("",               "--biotypes is empty"),      # empty value
    ("null",           "--biotypes is empty"),      # what Nextflow passes when the param is null
], ids=["typo", "empty_string", "null_from_nextflow"])
def test_invalid_biotypes_stop_the_run(tmp_path, monkeypatch, biotypes, message):
    exon_file = write_exon_file(tmp_path / "batch.csv", [
        ("GENEA", "T1", "8", "protein_coding", 100, 200),
    ])
    af_file = write_af_file(tmp_path / "TGP_chr8_afs.txt", [(150, 0.3)])

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys, "argv", [
        "find_indel_variants.py",
        "--exon_file", str(exon_file), "--af_file", str(af_file),
        "--chrom", "8", "--af_limit", "0.1", "--biotypes", biotypes,
    ])

    with pytest.raises(SystemExit, match=message):
        main()