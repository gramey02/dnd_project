import pytest
import pandas as pd
from find_indel_variants import shared_exonic_regions, load_common_variants,  variants_in_regions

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
def test_load_common_vars():
    assert