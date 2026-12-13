"""Tests for bin/find_base_edit_variants.py."""

import csv
import sys

import numpy as np
import pandas as pd
import pytest

from find_base_edit_variants import (
    acceptor_shared_ranges,
    acceptor_windows,
    compute_distance,
    donor_shared_ranges,
    donor_windows,
    exon_table,
    intersect_region_lists,
    load_common_variants_with_af,
    main,
    parse_snp_region,
    shared_snp_regions,
    snp_in_regions,
    summarize_variants,
    variants_in_window,
)

EXON_COLUMNS = [
    "", "ensembl_gene_id", "ensembl_transcript_id", "hgnc_symbol",
    "chromosome_name", "strand", "transcript_biotype",
    "exon_chrom_start", "exon_chrom_end", "ensembl_exon_id", "rank",
]


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------
def write_exon_file(path, rows):
    """Write an exon CSV in the real file's shape.

    Each row is a dict with keys gene, transcript, strand, start, end, and
    optionally rank, biotype, chrom.
    """
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(EXON_COLUMNS)
        for i, row in enumerate(rows, start=1):
            writer.writerow([
                i,
                f"ENSG_{row['gene']}",
                row["transcript"],
                row["gene"],
                row.get("chrom", "1"),
                row["strand"],
                row.get("biotype", "protein_coding"),
                row["start"],
                row["end"],
                f"EX{i}",
                row.get("rank", 1),
            ])


def write_af_file(path, variants):
    """Write a space-separated AF file. Each variant is (pos, af) or (pos, af, alt)."""
    with open(path, "w") as handle:
        for variant in variants:
            pos, af = variant[0], variant[1]
            alt = variant[2] if len(variant) > 2 else "G"
            handle.write(f"1 {pos} A {alt} 100 1000 {af} 0.2 0.2 0.2 0.2 0.2\n")


def run_main(tmp_path, monkeypatch, exon_rows, af_rows, overrides=None):
    """Run main() against freshly written inputs inside tmp_path.

    `overrides` replaces or, with a value of None, removes a command-line flag.
    Returns (summary_df, variants_df).
    """
    exon_file = tmp_path / "exons.csv"
    af_file = tmp_path / "afs.txt"
    write_exon_file(exon_file, exon_rows)
    write_af_file(af_file, af_rows)

    args = {
        "--exon_file": str(exon_file),
        "--af_file": str(af_file),
        "--chrom": "1",
        "--af_limit": "0.1",
        "--biotypes": "protein_coding",
        "--acceptor_snp_region": "4-21",
        "--donor_snp_region": "3-21",
        "--base_editor": "both",
    }
    args.update(overrides or {})

    argv = ["find_base_edit_variants.py"]
    for flag, value in args.items():
        if value is not None:
            argv += [flag, value]

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys, "argv", argv)
    main()

    return (
        pd.read_table(tmp_path / "base_edits_summary.tsv"),
        pd.read_table(tmp_path / "base_edits_variants.tsv"),
    )


def read_gene_tsv(tmp_path, gene):
    """Read one gene's variant TSV."""
    return pd.read_table(tmp_path / f"{gene}.base_edits.tsv")


def status_for(summary, gene, site_type):
    """Pull one gene's status for one site type out of the summary frame."""
    row = summary[(summary.gene == gene) & (summary.site_type == site_type)]
    assert len(row) == 1, f"expected exactly one {gene}/{site_type} row, got {len(row)}"
    return row.iloc[0]


# Shared geometry for the integration tests. With the default windows
# (acceptor 4-21, donor 3-21) a forward exon at 1000-1100 gives:
#   acceptor  (979, 996) CBE   and  (1004, 1021) ABE   boundary 1000
#   donor     (1080, 1097) ABE and  (1079, 1096) CBE   boundary 1100
FWD_EXON = {"gene": "FWD", "transcript": "T_FWD", "strand": 1,
            "start": 1000, "end": 1100}
# A reverse exon at 2000-2100 gives:
#   acceptor  (2079, 2096) ABE and  (2104, 2121) CBE   boundary 2100
#   donor     (2003, 2020) ABE and  (2004, 2021) CBE   boundary 2000
REV_EXON = {"gene": "REV", "transcript": "T_REV", "strand": -1,
            "start": 2000, "end": 2100}


# ---------------------------------------------------------------------------
# A. editor windows
# ---------------------------------------------------------------------------
def test_acceptor_windows_forward():
    """Forward strand anchors on exon_chrom_start; upstream window is CBE."""
    assert acceptor_windows(1000, 1100, 1, 3, 21) == [
        (979, 997, "CBE", 1000),
        (1003, 1021, "ABE", 1000),
    ]


def test_acceptor_windows_reverse():
    """Reverse strand anchors on exon_chrom_end and swaps the editors."""
    assert acceptor_windows(1000, 1100, -1, 3, 21) == [
        (1079, 1097, "ABE", 1100),
        (1103, 1121, "CBE", 1100),
    ]


def test_donor_windows_forward():
    """Forward donor windows sit below exon_chrom_end, offset by one base."""
    assert donor_windows(1000, 1100, 1, 3, 21) == [
        (1080, 1097, "ABE", 1100),
        (1079, 1096, "CBE", 1100),
    ]


def test_donor_windows_reverse():
    """Reverse donor windows sit above exon_chrom_start, offset by one base."""
    assert donor_windows(1000, 1100, -1, 3, 21) == [
        (1003, 1020, "ABE", 1000),
        (1004, 1021, "CBE", 1000),
    ]


def test_acceptor_windows_use_opposite_sides_of_one_anchor():
    """The two acceptor windows straddle the boundary and share its coordinate.

    This is the structural difference from donor: same width, opposite sides.
    """
    windows = acceptor_windows(1000, 1100, 1, 3, 21)
    boundaries = {boundary for _, _, _, boundary in windows}
    assert boundaries == {1000}
    (lo_start, lo_end, _, _), (hi_start, hi_end, _, _) = windows
    assert lo_end < 1000 < hi_start
    assert (lo_end - lo_start) == (hi_end - hi_start)


def test_donor_windows_use_the_same_side_of_one_anchor():
    """Both donor windows sit on one side of the boundary, offset by a base."""
    for strand, anchor in ((1, 1100), (-1, 1000)):
        windows = donor_windows(1000, 1100, strand, 3, 21)
        assert {boundary for _, _, _, boundary in windows} == {anchor}
        (abe_start, abe_end, abe, _), (cbe_start, cbe_end, cbe, _) = windows
        assert (abe, cbe) == ("ABE", "CBE")
        # one base apart at each end, in the same direction
        assert abs(abe_start - cbe_start) == 1
        assert abs(abe_end - cbe_end) == 1
        assert (abe_start - cbe_start) == (abe_end - cbe_end)


@pytest.mark.parametrize(
    "strand, pos, expected_editor",
    [
        # Forward: ABE spans (1080, 1097), CBE spans (1079, 1096).
        pytest.param(1, 1097, "ABE", id="FORWARD_UPPER_EDGE_IS_ABE_ONLY"),
        pytest.param(1, 1079, "CBE", id="FORWARD_LOWER_EDGE_IS_CBE_ONLY"),
        # Reverse: ABE spans (1003, 1020), CBE spans (1004, 1021).
        pytest.param(-1, 1003, "ABE", id="REVERSE_LOWER_EDGE_IS_ABE_ONLY"),
        pytest.param(-1, 1021, "CBE", id="REVERSE_UPPER_EDGE_IS_CBE_ONLY"),
    ],
)
def test_donor_editor_discriminating_positions(strand, pos, expected_editor):
    """Positions in exactly one donor window pin down the editor labels.

    The ABE and CBE donor windows overlap almost completely, so asserting only
    that a window contains a variant would pass with the labels swapped. These
    four positions each fall in one window and not the other.
    """
    matches = [
        editor for start, end, editor, _ in donor_windows(1000, 1100, strand, 3, 21)
        if start <= pos <= end
    ]
    assert matches == [expected_editor]


@pytest.mark.parametrize(
    "strand, pos, expected_editor",
    [
        pytest.param(1, 985, "CBE", id="FORWARD_UPSTREAM_IS_CBE"),
        pytest.param(1, 1010, "ABE", id="FORWARD_DOWNSTREAM_IS_ABE"),
        pytest.param(-1, 1085, "ABE", id="REVERSE_UPSTREAM_IS_ABE"),
        pytest.param(-1, 1110, "CBE", id="REVERSE_DOWNSTREAM_IS_CBE"),
    ],
)
def test_acceptor_editor_depends_on_side_and_strand(strand, pos, expected_editor):
    """Acceptor editor comes from which side of the boundary a window is on."""
    matches = [
        editor for start, end, editor, _ in acceptor_windows(1000, 1100, strand, 3, 21)
        if start <= pos <= end
    ]
    assert matches == [expected_editor]


def test_donor_windows_collapse_when_width_is_two():
    """With ub == lb + 2 the two donor windows are still distinct."""
    windows = donor_windows(1000, 1100, 1, 3, 5)
    assert windows == [
        (1096, 1097, "ABE", 1100),
        (1095, 1096, "CBE", 1100),
    ]


# ---------------------------------------------------------------------------
# B. shared ranges
# ---------------------------------------------------------------------------
@pytest.mark.parametrize(
    "strand, expected",
    [
        pytest.param(1, [(979, 997), (1003, 1021)], id="FORWARD"),
        pytest.param(-1, [(1079, 1097), (1103, 1121)], id="REVERSE"),
    ],
)
def test_acceptor_shared_ranges(strand, expected):
    """An acceptor exon contributes two ranges to the shared-region search."""
    assert acceptor_shared_ranges(1000, 1100, strand, 3, 21) == expected


@pytest.mark.parametrize(
    "strand, expected",
    [
        pytest.param(1, [(1079, 1097)], id="FORWARD"),
        pytest.param(-1, [(1003, 1021)], id="REVERSE"),
    ],
)
def test_donor_shared_ranges(strand, expected):
    """A donor exon contributes exactly ONE range, spanning the full lb..ub."""
    assert donor_shared_ranges(1000, 1100, strand, 3, 21) == expected


@pytest.mark.parametrize("strand", [1, -1], ids=["FORWARD", "REVERSE"])
def test_acceptor_windows_match_acceptor_shared_ranges(strand):
    """Documented invariant: acceptor windows and shared ranges coincide.

    They are built by separate functions so each stays traceable to its source
    in the original script; this asserts they have not drifted apart.
    """
    window_coords = [(s, e) for s, e, _, _ in acceptor_windows(1000, 1100, strand, 3, 21)]
    assert window_coords == acceptor_shared_ranges(1000, 1100, strand, 3, 21)


@pytest.mark.parametrize("strand", [1, -1], ids=["FORWARD", "REVERSE"])
def test_donor_shared_range_spans_both_donor_windows(strand):
    """The single donor shared range must cover both editor-specific windows."""
    (range_start, range_end), = donor_shared_ranges(1000, 1100, strand, 3, 21)
    for start, end, _, _ in donor_windows(1000, 1100, strand, 3, 21):
        assert range_start <= start and end <= range_end


def test_acceptor_contributes_twice_as_many_ranges_as_donor():
    """Per exon: two acceptor ranges, one donor range."""
    assert len(acceptor_shared_ranges(1000, 1100, 1, 3, 21)) == 2
    assert len(donor_shared_ranges(1000, 1100, 1, 3, 21)) == 1


# ---------------------------------------------------------------------------
# C. pairwise region intersection
# ---------------------------------------------------------------------------
@pytest.mark.parametrize(
    "regions_a, regions_b, expected",
    [
        pytest.param([(0, 10)], [(5, 15)], [(5, 10)], id="OVERLAP_KEPT"),
        pytest.param([(0, 10)], [(9, 20)], [(9, 10)], id="TWO_BASES_SHARED_KEPT"),
        pytest.param([(0, 10)], [(10, 20)], [], id="ONE_BASE_SHARED_DROPPED"),
        pytest.param([(0, 10)], [(11, 20)], [], id="ADJACENT_DROPPED"),
        pytest.param([(0, 10)], [(20, 30)], [], id="DISJOINT_DROPPED"),
        pytest.param([(0, 10)], [(0, 10)], [(0, 10)], id="IDENTICAL_KEPT"),
        pytest.param([(0, 100)], [(20, 30)], [(20, 30)], id="NESTED_KEPT"),
        pytest.param([], [(0, 10)], [], id="EMPTY_A"),
        pytest.param([(0, 10)], [], [], id="EMPTY_B"),
    ],
)
def test_intersect_region_lists(regions_a, regions_b, expected):
    """A single shared base does NOT count as an overlap (end - start > 0)."""
    assert intersect_region_lists(regions_a, regions_b) == expected


def test_intersect_region_lists_is_all_pairs():
    """Every pair is considered, not just positionally matched ones."""
    result = intersect_region_lists([(0, 10), (100, 110)], [(5, 105)])
    assert sorted(result) == [(5, 10), (100, 105)]


# ---------------------------------------------------------------------------
# D. shared regions across transcripts
# ---------------------------------------------------------------------------
def test_shared_snp_regions_no_transcripts():
    assert shared_snp_regions({}) == set()


def test_shared_snp_regions_single_transcript_passes_through():
    """One transcript keeps its own ranges untouched."""
    ranges = [(0, 10), (100, 110)]
    assert shared_snp_regions({"T1": ranges}) == {(0, 10), (100, 110)}


def test_shared_snp_regions_single_transcript_with_no_ranges():
    assert shared_snp_regions({"T1": []}) == set()


def test_shared_snp_regions_identical_transcripts():
    """Identical transcripts intersect to themselves, without duplicating."""
    ranges = [(0, 10), (100, 110)]
    assert shared_snp_regions({"T1": ranges, "T2": list(ranges)}) == {(0, 10), (100, 110)}


def test_shared_snp_regions_narrows_across_transcripts():
    """Offset transcripts narrow the shared region to the common span."""
    assert shared_snp_regions({"T1": [(0, 10)], "T2": [(5, 15)]}) == {(5, 10)}


def test_shared_snp_regions_narrows_progressively():
    """Each additional transcript narrows the result further."""
    transcripts = {"T1": [(0, 20)], "T2": [(5, 20)], "T3": [(10, 20)]}
    assert shared_snp_regions(transcripts) == {(10, 20)}


def test_shared_snp_regions_disjoint_transcripts():
    assert shared_snp_regions({"T1": [(0, 10)], "T2": [(100, 110)]}) == set()


def test_shared_snp_regions_one_empty_transcript_empties_everything():
    """A transcript with no ranges leaves nothing shared."""
    assert shared_snp_regions({"T1": [(0, 10)], "T2": []}) == set()


def test_shared_snp_regions_ignores_transcript_order():
    """Folding order does not change the final set."""
    forward = shared_snp_regions({"T1": [(0, 20)], "T2": [(5, 25)], "T3": [(10, 30)]})
    reverse = shared_snp_regions({"T3": [(10, 30)], "T2": [(5, 25)], "T1": [(0, 20)]})
    assert forward == reverse == {(10, 20)}


# ---------------------------------------------------------------------------
# E. distances
# ---------------------------------------------------------------------------
@pytest.mark.parametrize(
    "pos, boundary, strand, expected",
    [
        pytest.param(105, 100, 1, 5, id="FORWARD_DOWNSTREAM_POSITIVE"),
        pytest.param(95, 100, 1, -5, id="FORWARD_UPSTREAM_NEGATIVE"),
        pytest.param(105, 100, -1, -5, id="REVERSE_HIGHER_COORD_NEGATIVE"),
        pytest.param(95, 100, -1, 5, id="REVERSE_LOWER_COORD_POSITIVE"),
        pytest.param(100, 100, 1, 0, id="FORWARD_ON_BOUNDARY"),
        pytest.param(100, 100, -1, 0, id="REVERSE_ON_BOUNDARY"),
    ],
)
def test_compute_distance(pos, boundary, strand, expected):
    assert compute_distance(pos, boundary, strand) == expected


def test_compute_distance_is_strand_mirrored():
    """The two strands give opposite signs for the same coordinates."""
    for offset in range(1, 30):
        assert compute_distance(100 + offset, 100, 1) == -compute_distance(
            100 + offset, 100, -1
        )


def test_donor_distances_are_negative_on_both_strands():
    """Donor windows sit inside the exon, so distances are negative either way.

    This is the cross-strand consistency the sign flip exists to produce: a
    swapped branch in either the window builder or compute_distance would make
    one strand disagree with the other.
    """
    for strand in (1, -1):
        for start, end, _, boundary in donor_windows(1000, 1100, strand, 3, 21):
            for pos in (start, end):
                assert compute_distance(pos, boundary, strand) < 0


def test_acceptor_distance_sign_marks_exon_versus_intron():
    """Positive means inside the exon, negative means intron, on both strands."""
    # forward: exon runs 1000 -> 1100, so coordinates above the boundary are exonic
    forward = {
        editor: compute_distance(start, boundary, 1)
        for start, _, editor, boundary in acceptor_windows(1000, 1100, 1, 3, 21)
    }
    assert forward["CBE"] < 0 < forward["ABE"]

    # reverse: exon runs 2100 -> 2000, so coordinates below the boundary are exonic
    reverse = {
        editor: compute_distance(end, boundary, -1)
        for _, end, editor, boundary in acceptor_windows(2000, 2100, -1, 3, 21)
    }
    assert reverse["CBE"] < 0 < reverse["ABE"]


# ---------------------------------------------------------------------------
# F. region membership
# ---------------------------------------------------------------------------
@pytest.mark.parametrize(
    "pos, expected",
    [
        pytest.param(10, True, id="LOWER_BOUND_INCLUSIVE"),
        pytest.param(20, True, id="UPPER_BOUND_INCLUSIVE"),
        pytest.param(15, True, id="INSIDE"),
        pytest.param(9, False, id="JUST_BELOW"),
        pytest.param(21, False, id="JUST_ABOVE"),
    ],
)
def test_snp_in_regions_boundaries(pos, expected):
    assert snp_in_regions(pos, [(10, 20)]) is expected


def test_snp_in_regions_checks_every_region():
    assert snp_in_regions(105, [(10, 20), (100, 110)]) is True


def test_snp_in_regions_empty():
    assert snp_in_regions(15, []) is False


# ---------------------------------------------------------------------------
# G. variant loading
# ---------------------------------------------------------------------------
@pytest.mark.parametrize(
    "af, kept",
    [
        pytest.param(0.1, True, id="AT_LOWER_LIMIT_KEPT"),
        pytest.param(0.0999, False, id="BELOW_LOWER_LIMIT_DROPPED"),
        pytest.param(0.5, True, id="MIDPOINT_KEPT"),
        pytest.param(0.9, True, id="AT_UPPER_LIMIT_KEPT"),
        pytest.param(0.9001, False, id="ABOVE_UPPER_LIMIT_DROPPED"),
    ],
)
def test_load_common_variants_af_cutoffs(tmp_path, af, kept):
    """The filter is inclusive at af_limit and at 1 - af_limit."""
    af_file = tmp_path / "afs.txt"
    write_af_file(af_file, [(1000, af)])
    positions, _ = load_common_variants_with_af(af_file, 0.1)
    assert (len(positions) == 1) is kept


def test_load_common_variants_keeps_multiallelic_once(tmp_path):
    """Multiallelic positions are deduplicated, not dropped.

    The original used drop_duplicates(keep=False), which discarded any position
    with two passing alleles. That was unintentional; this keeps it once.
    """
    af_file = tmp_path / "afs.txt"
    write_af_file(af_file, [(1000, 0.25, "G"), (1000, 0.30, "T"), (2000, 0.40)])
    positions, afs = load_common_variants_with_af(af_file, 0.1)
    assert list(positions) == [1000, 2000]
    assert afs[0] == pytest.approx(0.25)


def test_load_common_variants_dedup_runs_after_af_filter(tmp_path):
    """A position with one passing and one failing allele keeps the passing one."""
    af_file = tmp_path / "afs.txt"
    write_af_file(af_file, [(1000, 0.01, "G"), (1000, 0.30, "T")])
    positions, afs = load_common_variants_with_af(af_file, 0.1)
    assert list(positions) == [1000]
    assert afs[0] == pytest.approx(0.30)


def test_load_common_variants_sorts_by_position(tmp_path):
    """Positions come back sorted, which variants_in_window relies on."""
    af_file = tmp_path / "afs.txt"
    write_af_file(af_file, [(3000, 0.2), (1000, 0.3), (2000, 0.4)])
    positions, afs = load_common_variants_with_af(af_file, 0.1)
    assert list(positions) == [1000, 2000, 3000]
    assert [round(a, 2) for a in afs] == [0.3, 0.4, 0.2]


def test_load_common_variants_empty_after_filtering(tmp_path):
    af_file = tmp_path / "afs.txt"
    write_af_file(af_file, [(1000, 0.01), (2000, 0.99)])
    positions, afs = load_common_variants_with_af(af_file, 0.1)
    assert len(positions) == 0
    assert len(afs) == 0


# ---------------------------------------------------------------------------
# H. window slicing
# ---------------------------------------------------------------------------
@pytest.mark.parametrize(
    "start, end, expected",
    [
        pytest.param(10, 30, [10, 20, 30], id="BOTH_BOUNDS_INCLUSIVE"),
        pytest.param(11, 29, [20], id="EXCLUDES_OUTSIDE"),
        pytest.param(20, 20, [20], id="SINGLE_POSITION"),
        pytest.param(21, 29, [], id="EMPTY_GAP"),
        pytest.param(100, 200, [], id="PAST_THE_END"),
        pytest.param(0, 5, [], id="BEFORE_THE_START"),
    ],
)
def test_variants_in_window(start, end, expected):
    positions = np.array([10, 20, 30, 40])
    afs = np.array([0.1, 0.2, 0.3, 0.4])
    got_positions, _ = variants_in_window(positions, afs, start, end)
    assert list(got_positions) == expected


def test_variants_in_window_keeps_afs_aligned():
    positions = np.array([10, 20, 30, 40])
    afs = np.array([0.1, 0.2, 0.3, 0.4])
    got_positions, got_afs = variants_in_window(positions, afs, 20, 30)
    assert list(got_positions) == [20, 30]
    assert [round(a, 1) for a in got_afs] == [0.2, 0.3]


# ---------------------------------------------------------------------------
# I. per-variant metadata
# ---------------------------------------------------------------------------
def test_summarize_variants_single_hit():
    records = summarize_variants([(1000, 0.3, -15, "CBE")], {(990, 1010)})
    assert records == [{
        "pos": 1000,
        "af": 0.3,
        "distance_to_exon_boundary": "-15",
        "avg_dist": -15.0,
        "editor": "CBE",
    }]


def test_summarize_variants_aggregates_distances_across_transcripts():
    """One variant seen from two transcripts carries both distances."""
    hits = [(1000, 0.3, -15, "CBE"), (1000, 0.3, -10, "CBE")]
    record, = summarize_variants(hits, {(990, 1010)})
    assert record["distance_to_exon_boundary"] == "-15;-10"
    assert record["avg_dist"] == pytest.approx(-12.5)
    assert record["editor"] == "CBE"


def test_summarize_variants_collapses_identical_distances():
    """Transcripts sharing a boundary contribute one distance, not two."""
    hits = [(1000, 0.3, -15, "ABE"), (1000, 0.3, -15, "ABE")]
    record, = summarize_variants(hits, {(990, 1010)})
    assert record["distance_to_exon_boundary"] == "-15"
    assert record["avg_dist"] == pytest.approx(-15.0)


def test_summarize_variants_reports_both_editors():
    """A variant in both an ABE and a CBE window is labelled as both."""
    hits = [(1000, 0.3, -5, "ABE"), (1000, 0.3, -5, "CBE")]
    record, = summarize_variants(hits, {(990, 1010)})
    assert record["editor"] == "both ABE and CBE"


def test_summarize_variants_sorts_distances_regardless_of_hit_order():
    forward = summarize_variants(
        [(1000, 0.3, -10, "ABE"), (1000, 0.3, -20, "ABE")], {(990, 1010)}
    )
    reverse = summarize_variants(
        [(1000, 0.3, -20, "ABE"), (1000, 0.3, -10, "ABE")], {(990, 1010)}
    )
    assert forward == reverse
    assert forward[0]["distance_to_exon_boundary"] == "-20;-10"


def test_summarize_variants_drops_hits_outside_shared_regions():
    hits = [(1000, 0.3, -15, "CBE"), (5000, 0.4, -15, "CBE")]
    records = summarize_variants(hits, {(990, 1010)})
    assert [record["pos"] for record in records] == [1000]


def test_summarize_variants_metadata_includes_unshared_windows():
    """Metadata comes from every window, even ones outside the shared regions.

    The shared-region check gates whether a variant is kept, not which windows
    describe it. A second transcript whose exon is not in the shared region
    still contributes its distance. This is the original's behaviour.
    """
    hits = [(1000, 0.3, -15, "CBE"), (1000, 0.3, -40, "ABE")]
    record, = summarize_variants(hits, {(990, 1010)})
    assert record["distance_to_exon_boundary"] == "-40;-15"
    assert record["editor"] == "both ABE and CBE"


def test_summarize_variants_sorted_by_position():
    hits = [(3000, 0.3, -1, "ABE"), (1000, 0.3, -1, "ABE"), (2000, 0.3, -1, "ABE")]
    records = summarize_variants(hits, {(0, 5000)})
    assert [record["pos"] for record in records] == [1000, 2000, 3000]


def test_summarize_variants_empty_hits():
    assert summarize_variants([], {(0, 100)}) == []


def test_summarize_variants_empty_shared_regions():
    assert summarize_variants([(1000, 0.3, -1, "ABE")], set()) == []


# ---------------------------------------------------------------------------
# J1. argument and input validation
# ---------------------------------------------------------------------------
@pytest.mark.parametrize(
    "value, message",
    [
        pytest.param("4_21", "must look like", id="WRONG_SEPARATOR"),
        pytest.param("4", "must look like", id="NO_SEPARATOR"),
        pytest.param("1-2-3", "must look like", id="TOO_MANY_PARTS"),
        pytest.param("-4-21", "must look like", id="NEGATIVE_LOWER_BOUND"),
        pytest.param("a-b", "must be integers", id="NON_NUMERIC"),
        pytest.param("4.5-21", "must be integers", id="FLOAT"),
        pytest.param("21-4", "greater than the lower bound", id="INVERTED"),
        pytest.param("5-5", "greater than the lower bound", id="ZERO_WIDTH"),
    ],
)
def test_parse_snp_region_rejects_bad_values(value, message):
    with pytest.raises(SystemExit, match=message):
        parse_snp_region(value, "--acceptor_snp_region")


@pytest.mark.parametrize(
    "value, expected",
    [
        pytest.param("4-21", (4, 21), id="DEFAULT_ACCEPTOR"),
        pytest.param("3-21", (3, 21), id="DEFAULT_DONOR"),
        pytest.param("0-1", (0, 1), id="ZERO_LOWER_BOUND_ALLOWED"),
    ],
)
def test_parse_snp_region_accepts_good_values(value, expected):
    assert parse_snp_region(value, "--acceptor_snp_region") == expected


def test_exon_table_missing_column_errors(tmp_path):
    """A file without exon_chrom_start cannot be processed."""
    exon_file = tmp_path / "exons.csv"
    with open(exon_file, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["", "hgnc_symbol", "ensembl_transcript_id", "ensembl_exon_id",
                         "chromosome_name", "transcript_biotype", "strand", "rank",
                         "exon_chrom_end"])
        writer.writerow([1, "GENE", "T1", "EX1", "1", "protein_coding", 1, 1, 1100])
    with pytest.raises(SystemExit, match="missing required column"):
        exon_table(exon_file, "1", ["protein_coding"])


def test_exon_table_no_matching_biotypes_errors(tmp_path):
    exon_file = tmp_path / "exons.csv"
    write_exon_file(exon_file, [FWD_EXON])
    with pytest.raises(SystemExit, match="none of the requested biotypes"):
        exon_table(exon_file, "1", ["lncRNA", "miRNA"])


def test_exon_table_notes_biotypes_that_are_absent(tmp_path, capsys):
    """Some biotypes missing is a note, not an error."""
    exon_file = tmp_path / "exons.csv"
    write_exon_file(exon_file, [FWD_EXON])
    exons = exon_table(exon_file, "1", ["protein_coding", "lncRNA"])
    assert len(exons) == 1
    assert "lncRNA" in capsys.readouterr().err


def test_exon_table_no_genes_on_chromosome_errors(tmp_path):
    exon_file = tmp_path / "exons.csv"
    write_exon_file(exon_file, [FWD_EXON])
    with pytest.raises(SystemExit, match="no genes on chromosome 7"):
        exon_table(exon_file, "7", ["protein_coding"])


@pytest.mark.parametrize(
    "overrides, message",
    [
        pytest.param({"--af_limit": "0.6"}, "af_limit", id="AF_LIMIT_TOO_HIGH"),
        pytest.param({"--af_limit": "-0.1"}, "af_limit", id="AF_LIMIT_NEGATIVE"),
        pytest.param({"--base_editor": "ABA"}, "base_editor", id="UNKNOWN_EDITOR"),
        pytest.param({"--base_editor": "abe"}, "base_editor", id="EDITOR_IS_CASE_SENSITIVE"),
        pytest.param({"--biotypes": ""}, "biotypes", id="EMPTY_BIOTYPES"),
        pytest.param({"--acceptor_snp_region": "21-4"}, "acceptor_snp_region",
                     id="INVERTED_ACCEPTOR_REGION"),
        pytest.param({"--donor_snp_region": "bad"}, "donor_snp_region",
                     id="BAD_DONOR_REGION"),
    ],
)
def test_main_rejects_bad_arguments(tmp_path, monkeypatch, overrides, message):
    with pytest.raises(SystemExit, match=message):
        run_main(tmp_path, monkeypatch, [FWD_EXON], [(985, 0.25)], overrides)


@pytest.mark.parametrize(
    "editor", ["ABE", "CBE", "both", "ABE/CBE"],
)
def test_main_accepts_every_valid_base_editor(tmp_path, monkeypatch, editor):
    summary, _ = run_main(
        tmp_path, monkeypatch, [FWD_EXON], [(985, 0.25)], {"--base_editor": editor}
    )
    assert len(summary) == 2


# ---------------------------------------------------------------------------
# J2. end-to-end behaviour
# ---------------------------------------------------------------------------
def test_main_forward_gene_finds_both_site_types(tmp_path, monkeypatch):
    """Acceptor CBE, acceptor ABE and a donor hit on one forward exon."""
    summary, variants = run_main(
        tmp_path, monkeypatch, [FWD_EXON],
        [(985, 0.25), (1010, 0.25), (1085, 0.25)],
    )

    assert status_for(summary, "FWD", "acceptor")["n_common_vars"] == 2
    assert status_for(summary, "FWD", "donor")["n_common_vars"] == 1

    acceptor = variants[variants.site_type == "acceptor"].set_index("snp")
    assert acceptor.loc[985, "editor"] == "CBE"
    assert acceptor.loc[985, "avg_dist"] == -15.0
    assert acceptor.loc[1010, "editor"] == "ABE"
    assert acceptor.loc[1010, "avg_dist"] == 10.0

    donor, = variants[variants.site_type == "donor"].itertuples()
    assert donor.snp == 1085
    assert donor.editor == "both ABE and CBE"
    assert donor.avg_dist == -15.0


def test_main_reverse_gene_mirrors_the_forward_case(tmp_path, monkeypatch):
    """The reverse-strand gene gives opposite editor labels and mirrored signs."""
    summary, variants = run_main(
        tmp_path, monkeypatch, [REV_EXON],
        [(2085, 0.25), (2110, 0.25), (2010, 0.25)],
        {"--chrom": "1"},
    )

    assert status_for(summary, "REV", "acceptor")["n_common_vars"] == 2
    assert status_for(summary, "REV", "donor")["n_common_vars"] == 1

    acceptor = variants[variants.site_type == "acceptor"].set_index("snp")
    # 2085 is below the boundary, which on the reverse strand is inside the exon
    assert acceptor.loc[2085, "editor"] == "ABE"
    assert acceptor.loc[2085, "avg_dist"] == 15.0
    assert acceptor.loc[2110, "editor"] == "CBE"
    assert acceptor.loc[2110, "avg_dist"] == -10.0

    donor, = variants[variants.site_type == "donor"].itertuples()
    assert donor.snp == 2010
    assert donor.editor == "both ABE and CBE"
    assert donor.avg_dist == -10.0


def test_main_variant_in_both_site_types_gets_two_rows(tmp_path, monkeypatch):
    """A variant found as acceptor and donor is reported once per site type.

    The per-gene TSV still lists the position once; it is the union of the two
    site types, deduplicated.
    """
    tiny = {"gene": "TINY", "transcript": "T_TINY", "strand": 1,
            "start": 5000, "end": 5010}
    _, variants = run_main(tmp_path, monkeypatch, [tiny], [(5005, 0.25)])

    assert len(variants) == 2
    assert set(variants.site_type) == {"acceptor", "donor"}
    assert set(variants.snp) == {5005}

    acceptor, = variants[variants.site_type == "acceptor"].itertuples()
    donor, = variants[variants.site_type == "donor"].itertuples()
    assert (acceptor.editor, acceptor.avg_dist) == ("ABE", 5.0)
    assert (donor.editor, donor.avg_dist) == ("both ABE and CBE", -5.0)

    assert list(read_gene_tsv(tmp_path, "TINY")["pos"]) == [5005]


def test_main_multi_transcript_distances_and_narrowing(tmp_path, monkeypatch):
    """Two transcripts narrow the shared regions and both contribute distances."""
    rows = [
        {"gene": "MULTI", "transcript": "T_M1", "strand": 1, "start": 10000, "end": 10100},
        {"gene": "MULTI", "transcript": "T_M2", "strand": 1, "start": 10005, "end": 10100},
    ]
    # 9990 sits in both transcripts' upstream acceptor windows and in the
    # narrowed shared region; 10000 sits in only T_M2's window and falls outside
    # the shared region, so it must be dropped.
    summary, variants = run_main(
        tmp_path, monkeypatch, rows, [(9990, 0.25), (10000, 0.25), (10085, 0.25)]
    )

    acceptor = status_for(summary, "MULTI", "acceptor")
    assert acceptor["n_transcripts"] == 2
    assert acceptor["n_shared_regions"] == 2
    assert acceptor["n_common_vars"] == 1

    record, = variants[variants.site_type == "acceptor"].itertuples()
    assert record.snp == 9990
    assert record.distance_to_exon_boundary == "-15;-10"
    assert record.avg_dist == pytest.approx(-12.5)

    # both transcripts end at 10100, so the donor hit has a single distance
    donor, = variants[variants.site_type == "donor"].itertuples()
    assert donor.snp == 10085
    assert donor.distance_to_exon_boundary == "-15"
    assert donor.editor == "both ABE and CBE"


def test_main_shared_region_counts_follow_the_two_to_one_rule(tmp_path, monkeypatch):
    """For a single-transcript gene: 2 acceptor ranges per exon, 1 donor range."""
    rows = [
        {"gene": "FWD", "transcript": "T_FWD", "strand": 1,
         "start": 1000 + 1000 * i, "end": 1100 + 1000 * i, "rank": i + 1}
        for i in range(5)
    ]
    summary, _ = run_main(tmp_path, monkeypatch, rows, [])
    assert status_for(summary, "FWD", "acceptor")["n_shared_regions"] == 10
    assert status_for(summary, "FWD", "donor")["n_shared_regions"] == 5


@pytest.mark.parametrize(
    "editor, expected_positions",
    [
        pytest.param("both", [985, 1010], id="BOTH_KEEPS_EVERYTHING"),
        pytest.param("ABE/CBE", [985, 1010], id="ABE_SLASH_CBE_KEEPS_EVERYTHING"),
        pytest.param("ABE", [1010], id="ABE_DROPS_THE_CBE_WINDOW"),
        pytest.param("CBE", [985], id="CBE_DROPS_THE_ABE_WINDOW"),
    ],
)
def test_main_base_editor_filter(tmp_path, monkeypatch, editor, expected_positions):
    """Restricting the editor removes that editor's windows from the search."""
    _, variants = run_main(
        tmp_path, monkeypatch, [FWD_EXON], [(985, 0.25), (1010, 0.25)],
        {"--base_editor": editor},
    )
    acceptor = variants[variants.site_type == "acceptor"]
    assert sorted(acceptor.snp) == expected_positions


@pytest.mark.parametrize(
    "site_type, expected_status",
    [
        pytest.param("acceptor", "no_shared_regions", id="HITS_BUT_NO_SHARED_REGIONS"),
        pytest.param("donor", "no_variants_in_windows", id="NO_HITS_CHECKED_FIRST"),
    ],
)
def test_main_disjoint_transcripts_status(tmp_path, monkeypatch, site_type,
                                          expected_status):
    """With no shared regions the status depends on whether any window had a hit.

    main() checks `not hits` before `not shared_regions`, so a site type with
    neither reports no_variants_in_windows.
    """
    rows = [
        {"gene": "DISJOINT", "transcript": "T_D1", "strand": 1,
         "start": 30000, "end": 30100},
        {"gene": "DISJOINT", "transcript": "T_D2", "strand": 1,
         "start": 40000, "end": 40100},
    ]
    summary, _ = run_main(tmp_path, monkeypatch, rows, [(29990, 0.25)])
    assert status_for(summary, "DISJOINT", site_type)["status"] == expected_status
    assert status_for(summary, "DISJOINT", site_type)["n_shared_regions"] == 0


def test_main_hits_outside_shared_regions_status(tmp_path, monkeypatch):
    """Shared regions exist, a window had a hit, but not inside the shared span."""
    rows = [
        {"gene": "MULTI", "transcript": "T_M1", "strand": 1, "start": 10000, "end": 10100},
        {"gene": "MULTI", "transcript": "T_M2", "strand": 1, "start": 10005, "end": 10100},
    ]
    summary, variants = run_main(tmp_path, monkeypatch, rows, [(10000, 0.25)])
    acceptor = status_for(summary, "MULTI", "acceptor")
    assert acceptor["status"] == "no_variants_in_shared_regions"
    assert acceptor["n_shared_regions"] == 2
    assert acceptor["n_common_vars"] == 0
    assert len(variants) == 0


def test_main_gene_with_no_variants_writes_header_only_tsv(tmp_path, monkeypatch):
    summary, variants = run_main(tmp_path, monkeypatch, [FWD_EXON], [(50000, 0.25)])
    gene_tsv = read_gene_tsv(tmp_path, "FWD")
    assert list(gene_tsv.columns) == ["chrom", "pos"]
    assert len(gene_tsv) == 0
    assert len(variants) == 0
    assert set(summary.status) == {"no_variants_in_windows"}


def test_main_writes_one_tsv_per_gene(tmp_path, monkeypatch):
    rows = [FWD_EXON, dict(REV_EXON, chrom="1")]
    run_main(tmp_path, monkeypatch, rows, [(985, 0.25), (2085, 0.25)])
    assert list(read_gene_tsv(tmp_path, "FWD")["pos"]) == [985]
    assert list(read_gene_tsv(tmp_path, "REV")["pos"]) == [2085]


def test_main_gene_tsv_is_sorted_and_deduplicated(tmp_path, monkeypatch):
    """The per-gene file is a sorted union across site types, without repeats."""
    tiny = {"gene": "TINY", "transcript": "T_TINY", "strand": 1,
            "start": 5000, "end": 5010}
    run_main(tmp_path, monkeypatch, [tiny], [(5005, 0.25), (4995, 0.25)])
    positions = list(read_gene_tsv(tmp_path, "TINY")["pos"])
    assert positions == sorted(set(positions))


def test_main_summary_has_two_rows_per_gene(tmp_path, monkeypatch):
    rows = [FWD_EXON, dict(REV_EXON, chrom="1")]
    summary, _ = run_main(tmp_path, monkeypatch, rows, [])
    assert len(summary) == 4
    assert sorted(summary.gene) == ["FWD", "FWD", "REV", "REV"]
    for gene in ("FWD", "REV"):
        assert set(summary[summary.gene == gene].site_type) == {"acceptor", "donor"}


def test_main_summary_column_order(tmp_path, monkeypatch):
    summary, variants = run_main(tmp_path, monkeypatch, [FWD_EXON], [(985, 0.25)])
    assert list(summary.columns) == [
        "gene", "chrom", "site_type", "n_transcripts", "n_shared_regions",
        "n_common_vars", "status",
    ]
    assert list(variants.columns) == [
        "gene", "chrom", "site_type", "snp", "af",
        "distance_to_exon_boundary", "avg_dist", "editor",
    ]


def test_main_strips_chr_prefix(tmp_path, monkeypatch):
    """--chrom chr1 and --chrom 1 behave identically."""
    summary, _ = run_main(
        tmp_path, monkeypatch, [FWD_EXON], [(985, 0.25)], {"--chrom": "chr1"}
    )
    assert set(summary.chrom) == {1}
    assert status_for(summary, "FWD", "acceptor")["n_common_vars"] == 1


def test_main_applies_af_limit(tmp_path, monkeypatch):
    """A variant inside a window but below the AF cutoff is not reported."""
    summary, _ = run_main(
        tmp_path, monkeypatch, [FWD_EXON], [(985, 0.25), (990, 0.01)]
    )
    assert status_for(summary, "FWD", "acceptor")["n_common_vars"] == 1


def test_main_filters_to_the_requested_chromosome(tmp_path, monkeypatch):
    """Genes on other chromosomes are excluded before any window is built."""
    rows = [FWD_EXON, dict(REV_EXON, chrom="2")]
    summary, _ = run_main(tmp_path, monkeypatch, rows, [(985, 0.25), (2085, 0.25)])
    assert set(summary.gene) == {"FWD"}


def test_main_respects_custom_window_sizes(tmp_path, monkeypatch):
    """Narrowing the acceptor window excludes a variant the default would find."""
    summary, _ = run_main(
        tmp_path, monkeypatch, [FWD_EXON], [(985, 0.25)],
        {"--acceptor_snp_region": "4-10"},
    )
    # the default 4-21 window reaches 979; 4-10 only reaches 990
    assert status_for(summary, "FWD", "acceptor")["n_common_vars"] == 0


def test_main_handles_a_gene_with_no_common_variants_at_all(tmp_path, monkeypatch):
    """An empty AF file is not an error."""
    summary, variants = run_main(tmp_path, monkeypatch, [FWD_EXON], [])
    assert len(summary) == 2
    assert len(variants) == 0
    assert len(read_gene_tsv(tmp_path, "FWD")) == 0