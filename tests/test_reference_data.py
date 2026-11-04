"""Checks the reference tables against the genomic sequence, since every frame call depends on them."""
import pytest

from interpreter import views

from .oracle import CODING_LENGTH, EXON_SIZES, PROTEIN_LENGTH, exon_end, exon_start, residues_before_stop

GRCH38_TO_GRCH37_OFFSET = 18117
NG_TO_GRCH38_CONSTANT = 33344609


@pytest.fixture(scope="module")
def data():
    return views.load_reference_data()


@pytest.fixture(scope="module")
def cds(data):
    return data["reference_cdna"][244:244 + CODING_LENGTH]


@pytest.fixture(scope="module")
def exon_locations(data, cds):
    """Returns (start, end) of each exon in NG_012232.1, found by searching for its sequence."""
    locations = {}
    search_from = 0
    for exon in range(1, 80):
        sequence = cds[exon_start(exon) - 1:exon_end(exon)]
        start = data["genomic_dna"].find(sequence, search_from)
        assert start >= 0, "exon %d is not in NG_012232.1" % exon
        locations[exon] = (start, start + len(sequence))
        search_from = start + len(sequence)
    return locations


def test_exon_sizes_add_up_to_the_coding_sequence():
    assert sum(EXON_SIZES.values()) == CODING_LENGTH


def test_coding_sequence_starts_with_atg_and_ends_with_a_stop(cds):
    assert cds[:3] == "ATG"
    assert cds[-3:] in ("TAA", "TAG", "TGA")


def test_coding_sequence_encodes_full_length_dystrophin(cds):
    assert residues_before_stop(cds) == PROTEIN_LENGTH


def test_app_exon_table_matches_the_independent_exon_sizes(data):
    for exon, start, end in data["exon_positions"][:78]:
        assert (start, end) == (exon_start(exon), exon_end(exon)), exon


def test_exon_table_has_no_gaps_or_overlaps(data):
    rows = data["exon_positions"]
    for previous, current in zip(rows, rows[1:]):
        assert current[1] == previous[2] + 1


def test_introns_have_canonical_splice_sites(data, exon_locations):
    ng = data["genomic_dna"]
    exceptions = {}
    for exon in range(1, 79):
        donor = ng[exon_locations[exon][1]:exon_locations[exon][1] + 2]
        acceptor = ng[exon_locations[exon + 1][0] - 2:exon_locations[exon + 1][0]]
        if (donor, acceptor) != ("GT", "AG"):
            exceptions[exon] = (donor, acceptor)
    # Intron 30 has a GC donor in the reference sequence.
    assert exceptions == {30: ("GC", "AG")}


@pytest.mark.parametrize("exon", range(2, 79))
def test_ng_table_matches_the_sequence(data, exon_locations, exon):
    row = data["genomic_positions1"][exon]
    assert (row[1], row[2]) == exon_locations[exon]


@pytest.mark.parametrize("exon", range(2, 79))
def test_grch38_table_matches_the_sequence(data, exon_locations, exon):
    row = data["genomic_positions2"][exon]
    assert row[1] == NG_TO_GRCH38_CONSTANT - exon_locations[exon][0]
    assert row[2] == NG_TO_GRCH38_CONSTANT - exon_locations[exon][1]


@pytest.mark.parametrize("exon", range(0, 80))
def test_grch37_table_is_a_fixed_offset_from_grch38(data, exon):
    grch38 = data["genomic_positions2"][exon]
    grch37 = data["genomic_positions3"][exon]
    assert grch37[1] - grch38[1] == GRCH38_TO_GRCH37_OFFSET
    assert grch37[2] - grch38[2] == GRCH38_TO_GRCH37_OFFSET


def test_first_coding_base_maps_to_the_start_codon(data):
    row = data["genomic_positions1"][1]
    assert data["genomic_dna"][row[1]:row[1] + 3] == "ATG"
