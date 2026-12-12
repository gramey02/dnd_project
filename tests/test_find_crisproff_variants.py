import re
import sys

import pandas as pd
import pysam
import pytest

from find_crisproff_variants import (main, overlaps_cpg_island, promoter_gc_percent,
                                     promoter_window, shared_promoter_region,
                                     transcript_table)

BIOTYPES = ["protein_coding", "nonsense_mediated_decay", "non_stop_decay", "lncRNA", "miRNA"]


# --------------------------------------------------------------------------- helpers
def write_exon_file(path, rows):
    """Write a minimal exon CSV from
    (gene, gene_id, transcript, chrom, biotype, strand, tss) tuples."""
    df = pd.DataFrame(rows, columns=["hgnc_symbol", "ensembl_gene_id", "ensembl_transcript_id",
                                     "chromosome_name", "transcript_biotype", "strand",
                                     "transcription_start_site"])
    df.to_csv(path)          # the index becomes the first, unnamed column
    return path


def write_af_file(path, rows):
    """Write a minimal allele-frequency file from (pos, af) pairs."""
    lines = [f"8 {pos} A G 1 2 {af} 0 0 0 0 0" for pos, af in rows]
    path.write_text("\n".join(lines) + "\n")
    return path


def write_cpg_file(path, islands):
    """Write a minimal CpG island file from (chrom, start, end) tuples.

    The real file has a header line (cpgIslandExt.chrom, ...), so this writes
    one too — otherwise the tests exercise a parsing path the pipeline never takes.
    """
    rows = [[c, s, e, f"CpG:{i}", e - s, 10, 10, 10, 70, 0.9]
            for i, (c, s, e) in enumerate(islands)]
    header = ["cpgIslandExt." + c for c in
              ["chrom", "chromStart", "chromEnd", "name", "length",
               "cpgNum", "gcNum", "perCpg", "perGc", "obsExp"]]
    pd.DataFrame(rows, columns=header).to_csv(path, sep="\t", index=False)
    return path


def write_fasta(path, sequence, contig="8"):
    """Write a FASTA and build the .fai index pysam needs alongside it."""
    wrapped = "\n".join(sequence[i:i + 60] for i in range(0, len(sequence), 60))
    path.write_text(f">{contig}\n{wrapped}\n")
    pysam.faidx(str(path))
    return path


# a 3000bp reference: GC-only between 900 and 1600, AT-only elsewhere
REFERENCE = "".join("G" if 900 <= i < 1600 else "A" for i in range(3000))


def run_main(tmp_path, monkeypatch, exon_rows, af_rows=((1000, 0.3),),
             islands=(("chr8", 900, 1600),), overrides=None):
    """Run main() in tmp_path with faked argv; return the summary DataFrame."""
    args = {"--exon_file": str(write_exon_file(tmp_path / "batch.csv", exon_rows)),
            "--af_file": str(write_af_file(tmp_path / "TGP_chr8_afs.txt", af_rows)),
            "--cpg_file": str(write_cpg_file(tmp_path / "cpg.txt", islands)),
            "--ref_genome_fasta": str(write_fasta(tmp_path / "ref.fa", REFERENCE)),
            "--chrom": "chr8", "--af_limit": "0.1", "--promoter_ud": "200",
            "--promoter_dd": "200", "--intersection": "25", "--gc_threshold": "30",
            "--use_islands": "False"}
    args.update(overrides or {})
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys, "argv", ["find_crisproff_variants.py"]
                        + [v for pair in args.items() for v in pair])
    main()
    return pd.read_csv(tmp_path / "crisproff_summary.tsv", sep="\t")


# --------------------------------------------------------------- promoter_window
@pytest.mark.parametrize("tss, strand, promoter_ud, promoter_dd, expected", [
    (1000, 1, 500, 500, (500, 1500)),
    (1200, 1, 200, 100, (1000, 1300)),
    (1200, -1, 200, 100, (1100, 1400)),
    (1000, -1, 0, 10, (990, 1000)),
    (1000, 1, 0, 10, (1000, 1010)),
], ids=["symmetric_distances", "forward_asymmetric", "reverse_asymmetric",
        "reverse_zero_upstream", "forward_zero_upstream"])
def test_promoter_window(tss, strand, promoter_ud, promoter_dd, expected):
    assert promoter_window(tss, strand, promoter_ud, promoter_dd) == expected


# --------------------------------------------------------- shared_promoter_region
@pytest.mark.parametrize("starts, ends, expected", [
    ([1000], [2000], (1000, 2000)),
    ([1000, 1500], [2000, 2500], (1500, 2000)),
    ([1000, 1500, 1200], [2000, 2500, 1800], (1500, 1800)),
    ([1000, 3000], [2000, 4000], None),
    ([1000, 2000], [2000, 3000], None),
    ([1000, 1999], [2000, 3000], (1999, 2000)),
], ids=["single_transcript", "two_overlap", "three_overlap",
        "no_overlap", "overlap_exactly_zero", "overlap_exactly_one"])
def test_shared_promoter_region(starts, ends, expected):
    assert shared_promoter_region(starts, ends) == expected


# ------------------------------------------------------------ overlaps_cpg_island
@pytest.mark.parametrize("region, islands, intersection, expected", [
    ((1000, 2000), [(1500, 1600)], 25, True),
    ((1000, 2000), [(1976, 2500)], 25, False),
    ((1000, 2000), [(1975, 2500)], 25, True),
    ((1000, 2000), [(3000, 4000)], 25, False),
    ((1000, 2000), [(3000, 4000), (1500, 1600)], 25, True),
    ((1000, 2000), [], 25, False),
], ids=["island_inside", "overlap_one_under_limit", "overlap_exactly_at_limit",
        "island_elsewhere", "second_island_matches", "no_islands"])
def test_overlaps_cpg_island(region, islands, intersection, expected):
    cpgs = pd.DataFrame(islands, columns=["chromStart", "chromEnd"])
    assert overlaps_cpg_island(region, cpgs, intersection) is expected


# ------------------------------------------------------------ promoter_gc_percent
@pytest.mark.parametrize("start, end, expected", [
    (900, 1000, 100.0),
    (0, 100, 0.0),
    (850, 950, 50.0),
], ids=["all_gc", "no_gc", "half_gc"])
def test_promoter_gc_percent(tmp_path, start, end, expected):
    fasta = pysam.Fastafile(str(write_fasta(tmp_path / "ref.fa", REFERENCE)))
    assert promoter_gc_percent("8", start, end, fasta) == expected


# --------------------------------------------------------------- transcript_table
def test_transcript_table_collapses_to_one_row_per_transcript(tmp_path):
    path = write_exon_file(tmp_path / "batch.csv", [
        ("GENEA", "ENSG1", "T1", "8", "protein_coding", 1, 1000),
        ("GENEA", "ENSG1", "T1", "8", "protein_coding", 1, 1000),   # second exon, same transcript
        ("GENEA", "ENSG1", "T2", "8", "protein_coding", 1, 1100),
        ("GENEB", "ENSG2", "T3", "8", "lncRNA", -1, 2000),
        ("GENEC", "ENSG3", "T4", "8", "retained_intron", 1, 3000),  # biotype not in the list
    ])
    table = transcript_table(path, "8", BIOTYPES)
    assert sorted(table["ensembl_transcript_id"]) == ["T1", "T2", "T3"]


def test_transcript_table_wrong_chrom_errors(tmp_path):
    path = write_exon_file(tmp_path / "batch.csv", [
        ("GENEA", "ENSG1", "T1", "8", "protein_coding", 1, 1000)])
    with pytest.raises(SystemExit, match="no genes on chromosome"):
        transcript_table(path, "3", BIOTYPES)


# ------------------------------------------------------------- input validation
GENE_ON_ISLAND = [("GENEA", "ENSG1", "T1", "8", "protein_coding", 1, 1200)]


@pytest.mark.parametrize("overrides, message", [
    ({"--promoter_ud": "-1"}, "cannot be negative"),
    ({"--promoter_dd": "-1"}, "cannot be negative"),
    ({"--promoter_ud": "0", "--promoter_dd": "0"}, "cannot both be 0"),
    ({"--intersection": "-1"}, "--intersection"),
    ({"--gc_threshold": "-0.1"}, "--gc_threshold"),
    ({"--gc_threshold": "100.1"}, "--gc_threshold"),
    ({"--af_limit": "-0.1"}, "--af_limit"),
    ({"--af_limit": "0.51"}, "--af_limit"),
    ({"--biotypes": "null"}, "--biotypes is empty"),
], ids=["negative_ud", "negative_dd", "zero_width_promoter", "negative_intersection",
        "gc_below_zero", "gc_above_100", "af_below_zero", "af_above_half", "null_biotypes"])
def test_invalid_inputs_stop_the_run(tmp_path, monkeypatch, overrides, message):
    with pytest.raises(SystemExit, match=re.escape(message)):
        run_main(tmp_path, monkeypatch, GENE_ON_ISLAND, overrides=overrides)


@pytest.mark.parametrize("overrides", [
    {"--gc_threshold": "0"},
    {"--gc_threshold": "100"},
    {"--af_limit": "0"},
    {"--af_limit": "0.5"},
    {"--promoter_ud": "0"},
], ids=["gc_zero", "gc_hundred", "af_zero", "af_half", "zero_upstream_only"])
def test_valid_boundary_inputs_are_accepted(tmp_path, monkeypatch, overrides):
    summary = run_main(tmp_path, monkeypatch, GENE_ON_ISLAND, overrides=overrides)
    assert len(summary) == 1          # it ran; the gate outcome is tested separately


# --------------------------------------------------------------------- main gates
TWO_TRANSCRIPTS_ON_ISLAND = [
    ("GENEA", "ENSG1", "T1", "8", "protein_coding", 1, 1200),
    ("GENEA", "ENSG1", "T2", "8", "protein_coding", 1, 1300),
]


def test_main_gene_in_gc_rich_promoter_passes(tmp_path, monkeypatch):
    summary = run_main(tmp_path, monkeypatch, TWO_TRANSCRIPTS_ON_ISLAND,
                       af_rows=[(1150, 0.3), (2500, 0.3)])
    assert summary["status"].tolist() == ["ok"]
    assert summary["promoter_start"].tolist() == [1100]     # max(1000, 1100)
    assert summary["promoter_end"].tolist() == [1400]       # min(1400, 1500)
    kept = pd.read_csv(tmp_path / "GENEA.crisproff.tsv", sep="\t")
    assert kept["pos"].tolist() == [1150]                   # 2500 is outside the promoter


# promoters at 2300-2700 and 2400-2800, entirely outside the GC-rich block (0% GC)
TWO_TRANSCRIPTS_GC_POOR = [
    ("GENEA", "ENSG1", "T1", "8", "protein_coding", 1, 2500),
    ("GENEA", "ENSG1", "T2", "8", "protein_coding", 1, 2600),
]


def test_main_gene_failing_gc_threshold_is_gated(tmp_path, monkeypatch):
    summary = run_main(tmp_path, monkeypatch, TWO_TRANSCRIPTS_GC_POOR,
                       af_rows=[(2450, 0.3)], overrides={"--gc_threshold": "30"})
    assert summary["status"].tolist() == ["fails_gc_threshold"]
    assert summary["avg_promoter_gc_percent"].tolist() == [0.0]
    assert summary["n_common_vars"].tolist() == [0]
    assert len(pd.read_csv(tmp_path / "GENEA.crisproff.tsv", sep="\t")) == 0


# a single transcript at TSS 900 gives a promoter of 700-1100: 200 of its 400 bases
# fall in the GC-rich block, so its average GC is exactly 50%
GENE_AT_EXACTLY_50_PERCENT_GC = [("GENEA", "ENSG1", "T1", "8", "protein_coding", 1, 900)]


def test_main_gc_exactly_at_threshold_passes(tmp_path, monkeypatch):
    """The gate rejects below the threshold, so equal to it must pass."""
    summary = run_main(tmp_path, monkeypatch, GENE_AT_EXACTLY_50_PERCENT_GC,
                       af_rows=[(1000, 0.3)], overrides={"--gc_threshold": "50"})
    assert summary["avg_promoter_gc_percent"].tolist() == [50.0]
    assert summary["status"].tolist() == ["ok"]


def test_main_gc_just_below_threshold_is_gated(tmp_path, monkeypatch):
    summary = run_main(tmp_path, monkeypatch, GENE_AT_EXACTLY_50_PERCENT_GC,
                       af_rows=[(1000, 0.3)], overrides={"--gc_threshold": "50.1"})
    assert summary["status"].tolist() == ["fails_gc_threshold"]


def test_main_island_gate_overrides_gc(tmp_path, monkeypatch):
    """With --use_islands True the GC threshold is not consulted."""
    summary = run_main(tmp_path, monkeypatch, TWO_TRANSCRIPTS_ON_ISLAND,
                       af_rows=[(1150, 0.3)],
                       overrides={"--gc_threshold": "99", "--use_islands": "True"})
    assert summary["status"].tolist() == ["ok"]
    assert summary["overlaps_cpg_island"].tolist() == [1]


def test_main_island_gate_rejects_gene_off_island(tmp_path, monkeypatch):
    summary = run_main(tmp_path, monkeypatch, TWO_TRANSCRIPTS_ON_ISLAND,
                       af_rows=[(1150, 0.3)], islands=[("chr8", 2500, 2800)],
                       overrides={"--use_islands": "True"})
    assert summary["status"].tolist() == ["no_cpg_island_overlap"]
    assert summary["overlaps_cpg_island"].tolist() == [0]


def test_main_non_overlapping_promoters_give_no_region(tmp_path, monkeypatch):
    summary = run_main(tmp_path, monkeypatch, [
        ("GENEB", "ENSG2", "T1", "8", "protein_coding", 1, 1200),
        ("GENEB", "ENSG2", "T2", "8", "protein_coding", 1, 2800),
    ], af_rows=[(1150, 0.3)])
    assert summary["status"].tolist() == ["no_shared_promoter_region"]
    assert pd.isna(summary["promoter_start"]).all()
    assert len(pd.read_csv(tmp_path / "GENEB.crisproff.tsv", sep="\t")) == 0


def test_main_cpg_islands_on_other_chromosomes_are_ignored(tmp_path, monkeypatch):
    summary = run_main(tmp_path, monkeypatch, TWO_TRANSCRIPTS_ON_ISLAND,
                       af_rows=[(1150, 0.3)],
                       islands=[("chr9", 900, 1600)],
                       overrides={"--use_islands": "True"})
    assert summary["status"].tolist() == ["no_cpg_island_overlap"]