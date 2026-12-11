import sys
import pandas as pd
import pytest

from annotate_nmd import (classify_gene_variants, coding_transcripts,
                          load_gene_variants, main, nmd_escape_reasons)

RULES = dict(penultimate_rule=50, cds_rule=150, exon_length_rule=407)


def make_transcript(exons, strand=1, transcript="T1", gene="GENEA", coding=True):
    """Build exon rows for ONE transcript from (rank, start, end) tuples.

    coding=False makes every coding coordinate NaN, like an lncRNA transcript.
    """
    rows = []
    for rank, start, end in exons:
        rows.append({"ensembl_transcript_id": transcript, "hgnc_symbol": gene,
                     "chromosome_name": "8", "transcript_biotype": "protein_coding",
                     "strand": strand, "rank": rank,
                     "exon_chrom_start": start, "exon_chrom_end": end,
                     "genomic_coding_start": start if coding else None,
                     "genomic_coding_end": end if coding else None})
    return pd.DataFrame(rows)


# rank is transcript order, so on the reverse strand rank 1 has the highest coordinates
FORWARD = [(1, 1000, 1100), (2, 2000, 2100), (3, 3000, 3100)]
REVERSE = [(1, 3000, 3100), (2, 2000, 2100), (3, 1000, 1100)]
LONG_MIDDLE = [(1, 1000, 1100), (2, 2000, 2600), (3, 3000, 3100)]
LONG_LAST = [(1, 1000, 1100), (2, 2000, 2100), (3, 3000, 3600)]
EXON_407 = [(1, 1000, 1100), (2, 2000, 2407), (3, 3000, 3100)]   # middle exon exactly 407bp
EXON_408 = [(1, 1000, 1100), (2, 2000, 2408), (3, 3000, 3100)]   # one base longer
SINGLE_EXON = [(1, 1000, 1100)]
ONE_BIG_EXON = [(1, 1000, 3100)]          # a single exon spanning the others
WIDE_MIDDLE = [(1, 1000, 1100), (2, 2000, 2200), (3, 3000, 3100)]


@pytest.mark.parametrize("exons, strand, pos, expected", [
    (FORWARD, 1, 3050, {1}),
    (FORWARD, 1, 2095, {2}),
    (FORWARD, 1, 1050, {3}),
    (SINGLE_EXON, 1, 1050, {4}),
    (LONG_MIDDLE, 1, 2300, {5}),
    (FORWARD, 1, 2010, set()),
    (REVERSE, -1, 1050, {1}),
    (REVERSE, -1, 2010, {2}),
    (REVERSE, -1, 3050, {3}),
    (REVERSE, -1, 2080, set()),
    (EXON_407, 1, 2100, set()),
    (EXON_408, 1, 2100, {5}),
    (LONG_LAST, 1, 3300, {1, 5}),
], ids=["fwd_last_exon", "fwd_penultimate_tail", "fwd_near_coding_start",
        "single_exon", "long_exon", "fwd_induces_nmd",
        "rev_last_exon", "rev_penultimate_tail", "rev_near_coding_start",
        "rev_induces_nmd", "exon_exactly_at_limit", "exon_one_over_limit",
        "last_exon_and_long"])
def test_escape_rules(exons, strand, pos, expected):
    transcript = make_transcript(exons, strand=strand)
    assert nmd_escape_reasons(transcript, [pos], **RULES)[pos] == expected


def test_position_outside_every_exon_errors():
    transcript = make_transcript(FORWARD)
    with pytest.raises(ValueError, match="outside every exon"):
        nmd_escape_reasons(transcript, [1500], **RULES)


def test_no_positions_returns_empty():
    assert nmd_escape_reasons(make_transcript(FORWARD), [], **RULES) == {}


def test_coding_transcripts_excludes_non_coding():
    gene = pd.concat([make_transcript(FORWARD, transcript="T1", coding=True),
                      make_transcript(FORWARD, transcript="T2", coding=False)])
    assert [t for t, _ in coding_transcripts(gene)] == ["T1"]


@pytest.mark.parametrize("second_exons, expected_call, expected_inducing", [
    (FORWARD, "induces_nmd", 2),
    (ONE_BIG_EXON, "inconsistent", 1),
], ids=["all_transcripts_agree", "transcripts_disagree"])
def test_classify_across_transcripts(second_exons, expected_call, expected_inducing):
    transcripts = [("T1", make_transcript(FORWARD, transcript="T1")),
                   ("T2", make_transcript(second_exons, transcript="T2"))]
    calls = classify_gene_variants(transcripts, [2010], **RULES)
    assert calls["call"].tolist() == [expected_call]
    assert calls["n_inducing"].tolist() == [expected_inducing]
    assert calls["n_transcripts"].tolist() == [2]


def test_classify_with_no_coding_transcripts():
    calls = classify_gene_variants([], [2010], **RULES)
    assert calls["call"].tolist() == ["no_coding_transcripts"]
    assert calls["n_transcripts"].tolist() == [0]


def write_variant_file(path, positions):
    pd.DataFrame({"chrom": "8", "pos": positions}).to_csv(path, sep="\t", index=False)
    return path


def test_load_gene_variants(tmp_path):
    a = write_variant_file(tmp_path / "GENEA.indels.tsv", [200, 100, 100])
    b = write_variant_file(tmp_path / "GENEB.indels.tsv", [])
    assert load_gene_variants([str(a), str(b)]) == {"GENEA": [100, 200], "GENEB": []}


def write_exon_file(path, frames):
    pd.concat(frames, ignore_index=True).to_csv(path)
    return path


def run_main(tmp_path, monkeypatch, exon_frames, variants, extra=()):
    """Run main() in tmp_path with faked argv; return the summary DataFrame."""
    exon_file = write_exon_file(tmp_path / "batch.csv", exon_frames)
    files = [str(write_variant_file(tmp_path / f"{g}.indels.tsv", p)) for g, p in variants.items()]
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys, "argv", [
        "annotate_nmd.py", "--exon_file", str(exon_file), "--chrom", "chr8",
        "--penultimate_rule", "50", "--cds_rule", "150", "--exon_length_rule", "407",
        "--variant_files", *files, *extra])
    main()
    return pd.read_csv(tmp_path / "indels_nmd_summary.tsv", sep="\t")


@pytest.mark.parametrize("extra, expected_kept", [
    ((), [2010]),
    (("--keep_inconsistent",), [2010, 2095]),
], ids=["drop_inconsistent", "keep_inconsistent"])
def test_main_keep_inconsistent(tmp_path, monkeypatch, extra, expected_kept):
    # 2010 induces NMD in both transcripts; 2095 escapes in T1 (rule 2) but
    # induces in T2, whose wider middle exon puts it outside the penultimate tail
    frames = [make_transcript(FORWARD, transcript="T1"),
              make_transcript(WIDE_MIDDLE, transcript="T2")]
    summary = run_main(tmp_path, monkeypatch, frames, {"GENEA": [2010, 2095]}, extra)
    assert summary["call"].tolist() == ["induces_nmd", "inconsistent"]
    kept = pd.read_csv(tmp_path / "GENEA.indels_nmd.tsv", sep="\t")
    assert kept["pos"].tolist() == expected_kept


def test_main_non_coding_gene_passes_everything_through(tmp_path, monkeypatch):
    frames = [make_transcript(FORWARD, transcript="T1", coding=False)]
    summary = run_main(tmp_path, monkeypatch, frames, {"GENEA": [2010, 3050]})
    kept = pd.read_csv(tmp_path / "GENEA.indels_nmd.tsv", sep="\t")
    assert kept["pos"].tolist() == [2010, 3050]
    assert summary["call"].tolist() == ["no_coding_transcripts"] * 2


def test_main_empty_variant_file_gives_header_only(tmp_path, monkeypatch):
    frames = [make_transcript(FORWARD, transcript="T1")]
    summary = run_main(tmp_path, monkeypatch, frames, {"GENEA": []})
    kept = pd.read_csv(tmp_path / "GENEA.indels_nmd.tsv", sep="\t")
    assert len(kept) == 0
    assert list(kept.columns) == ["chrom", "pos"]
    assert len(summary) == 0