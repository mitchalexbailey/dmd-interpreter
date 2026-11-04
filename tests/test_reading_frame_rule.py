"""
Checks every possible whole-exon deletion and duplication against the independent oracle.

These tests stop a new crash or wrong frame call hiding in a combination nobody has
typed in yet, which is how the crashes reported by users went unnoticed.
"""
import re

import pytest

from interpreter import views

from .conftest import interpret_ok, is_frameshift, listed_skips
from .oracle import (
    CODING_LENGTH,
    exon_end,
    exon_start,
    frame_restoring_skips_for_deletion,
    frame_restoring_skips_for_duplication,
    is_in_frame,
    residues_before_stop,
    span_size,
    translate,
)

KINDS = ("Deletion", "Duplication")
SKIP_LABEL = re.compile(r"<b>Exons? (\d+)(?: and (\d+))?</b>")


def exon_ranges():
    return [(first, last) for first in range(1, 80) for last in range(first, 80)]


def internal_ranges():
    """Returns ranges that leave the first and last exons in place."""
    return [(first, last) for first, last in exon_ranges() if first > 1 and last < 79]


def describe(kind, first, last):
    if first == last:
        return "%s of exon %d" % (kind, first)
    return "%s of exons %d-%d" % (kind, first, last)


@pytest.fixture(scope="module")
def all_results():
    """Interprets every exon range once, for all the checks below. Takes a few minutes."""
    results = {}
    for kind in KINDS:
        for first, last in exon_ranges():
            payload = views.interpret_variant(describe(kind, first, last))
            assert payload["status"] == "ok", (kind, first, last, payload)
            results[kind, first, last] = payload["result"]
    return results


def assert_no_failures(failures):
    assert failures == [], "%d failures, first: %s" % (len(failures), failures[:5])


@pytest.mark.slow
class TestEveryExonRange:
    def test_every_range_is_interpreted(self, all_results):
        assert len(all_results) == 2 * len(exon_ranges())

    @pytest.mark.parametrize("kind", KINDS)
    def test_length_matches_the_exon_sizes(self, all_results, kind):
        assert_no_failures([
            (first, last)
            for first, last in internal_ranges()
            if all_results[kind, first, last]["length_mutation"] != span_size(first, last)
        ])

    @pytest.mark.parametrize("kind", KINDS)
    def test_frame_call_matches_the_reading_frame_rule(self, all_results, kind):
        assert_no_failures([
            (first, last)
            for first, last in internal_ranges()
            if is_frameshift(all_results[kind, first, last]) == is_in_frame(first, last)
        ])

    @pytest.mark.parametrize("kind,suffix", [("Deletion", "del"), ("Duplication", "dup")])
    def test_hgvs_names_the_exon_boundaries(self, all_results, kind, suffix):
        assert_no_failures([
            (first, last)
            for first, last in internal_ranges()
            if all_results[kind, first, last]["hgvs"] != "c.%d_%d%s" % (exon_start(first), exon_end(last), suffix)
        ])

    def test_no_hgvs_uses_the_nonexistent_position_zero(self, all_results):
        assert_no_failures([key for key, result in all_results.items() if "c.0" in result["hgvs"]])

    def test_deletion_skips_are_exactly_those_that_restore_the_frame(self, all_results):
        failures = []
        for first, last in internal_ranges():
            if not is_in_frame(first, last):
                listed = listed_skips(all_results["Deletion", first, last])
                expected = frame_restoring_skips_for_deletion(first, last)
                if listed != expected:
                    failures.append((first, last, listed, expected))
        assert_no_failures(failures)

    def test_duplication_skips_are_exactly_those_that_restore_the_frame(self, all_results):
        failures = []
        for first, last in internal_ranges():
            if not is_in_frame(first, last):
                listed = listed_skips(all_results["Duplication", first, last])
                expected = frame_restoring_skips_for_duplication(first, last)
                if first == last:
                    # A single duplicated exon can also be skipped itself.
                    expected = expected | {(first,)}
                if listed != expected:
                    failures.append((first, last, listed, expected))
        assert_no_failures(failures)

    def test_first_and_last_exons_are_never_offered_as_skips(self, all_results):
        assert_no_failures([
            key
            for key, result in all_results.items()
            if any(exon in (1, 79) for skip in listed_skips(result) for exon in skip)
            and not (key[0] == "Duplication" and key[1] == key[2])
        ])

    def test_in_frame_variants_are_not_offered_skips(self, all_results):
        assert_no_failures([
            (kind, first, last)
            for kind in KINDS
            for first, last in internal_ranges()
            if is_in_frame(first, last) and listed_skips(all_results[kind, first, last])
        ])

    def test_therapy_summary_agrees_with_the_skips_listed(self, all_results):
        failures = []
        for key, result in all_results.items():
            nonsense = "Nonsense" in result["consequence"] and "Eligible" in result["readthrough_elig"]
            viable = [item for item in result["posskip"] if "<b>Exon" in item and "STOP CODON" not in item]
            if ("Possibly" in result["therapy"]) != (bool(viable) or nonsense):
                failures.append(key)
        assert_no_failures(failures)

    def test_deletion_skip_outcomes_match_an_independent_translation(self, all_results):
        cds = views.load_reference_data()["reference_cdna"][244:244 + CODING_LENGTH]
        reference = translate(cds)
        failures = []
        for first, last in internal_ranges():
            if is_in_frame(first, last):
                continue
            for item in all_results["Deletion", first, last]["posskip"]:
                match = SKIP_LABEL.search(item)
                if not match:
                    continue
                skip = [int(group) for group in match.groups() if group]
                start, end = exon_start(min(first, *skip)), exon_end(max(last, *skip))
                joined = cds[:start - 1] + cds[end:]
                protein = translate(joined)
                premature = residues_before_stop(joined) < len(joined) // 3 - 1
                if premature != ("STOP CODON CREATED" in item):
                    failures.append((first, last, skip, "stop"))
                removed = (end - start + 1) // 3
                # Removing whole residues leaves the two ends of the reference joined together.
                whole_residues = any(
                    protein == reference[:cut] + reference[cut + removed:]
                    for cut in ((start - 1) // 3, (start - 1) // 3 + 1)
                )
                if whole_residues != ("No amino acid change predicted" in item):
                    failures.append((first, last, skip, "junction"))
        assert_no_failures(failures)

    def test_duplication_skip_stop_codons_match_an_independent_translation(self, all_results):
        cds = views.load_reference_data()["reference_cdna"][244:244 + CODING_LENGTH]
        failures = []
        for first, last in internal_ranges():
            if is_in_frame(first, last):
                continue
            for item in all_results["Duplication", first, last]["posskip"]:
                match = SKIP_LABEL.search(item)
                if not match or "<br>" not in item:
                    continue
                skip = {int(group) for group in match.groups() if group}
                copy_of_exons = list(range(1, last + 1)) + list(range(first, 80))
                transcript = "".join(
                    cds[exon_start(exon) - 1:exon_end(exon)] for exon in copy_of_exons if exon not in skip
                )
                premature = residues_before_stop(transcript) < len(transcript) // 3 - 1
                if premature != ("STOP CODON CREATED" in item):
                    failures.append((first, last, sorted(skip)))
        assert_no_failures(failures)

    @pytest.mark.parametrize("first,last", [(1, 1), (1, 2), (1, 44), (1, 78)])
    def test_deleting_the_start_codon_makes_no_frame_call(self, all_results, first, last):
        result = all_results["Deletion", first, last]
        assert "Start codon lost" in result["consequence"]
        assert "Not currently" in result["therapy"]
        assert "first exon" in result["posskip"][0]

    @pytest.mark.parametrize("first,last", [(79, 79), (78, 79), (45, 79), (2, 79)])
    def test_deleting_the_stop_codon_makes_no_frame_call(self, all_results, first, last):
        result = all_results["Deletion", first, last]
        assert "Stop codon lost" in result["consequence"]
        assert "Not currently" in result["therapy"]
        assert "last exon" in result["posskip"][0]


class TestPublishedExonSkippingAmenability:
    """
    Deletions commonly listed as amenable to the exon each approved therapy skips.
    Exon sizes alone decide these, so any mismatch is a bug in the frame logic.
    """

    @pytest.mark.parametrize(
        "exon,deletions",
        [
            (45, [(12, 44), (18, 44), (44, 44), (46, 46), (46, 47), (46, 48), (46, 49), (46, 51), (46, 53), (46, 55)]),
            (51, [(45, 50), (47, 50), (48, 50), (49, 50), (50, 50), (52, 52), (52, 63)]),
            (53, [(42, 52), (45, 52), (47, 52), (48, 52), (49, 52), (50, 52), (52, 52)]),
        ],
    )
    def test_deletion_is_rescued_by_skipping_the_adjacent_exon(self, exon, deletions):
        for first, last in deletions:
            result = interpret_ok(describe("Deletion", first, last))
            assert is_frameshift(result), (first, last)
            assert (exon,) in listed_skips(result), (first, last)

    def test_exon_45_deletion_can_be_rescued_from_either_side(self):
        assert {(44,), (46,)} <= listed_skips(interpret_ok("Deletion of exon 45"))

    def test_exons_45_to_55_deletion_is_in_frame(self):
        assert not is_frameshift(interpret_ok("Deletion of exons 45-55"))

    def test_exon_79_is_not_offered_beside_a_deletion_of_exons_77_to_78(self):
        assert all(79 not in skip for skip in listed_skips(interpret_ok("Deletion of exons 77-78")))


class TestKnownDefects:
    """
    Confirmed defects outside the reported feedback, recorded so they are not forgotten.
    strict=True makes each one fail the suite once it is fixed, so the marker gets removed.
    """

    @pytest.mark.xfail(strict=True, reason="aa_longform labels in-frame deletions one residue low")
    def test_in_frame_deletion_protein_numbering(self):
        # c.94_186 removes exactly codons 32-62.
        message = interpret_ok("Deletion of exon 3")["consequence_message"]
        assert re.search(r"[A-Z][a-z]{2}32_[A-Z][a-z]{2}62del", message)

    @pytest.mark.xfail(strict=True, reason="sc35 scores 7 of the 8 positions in its matrix")
    def test_sc35_uses_all_eight_matrix_positions(self):
        assert views.sc35("AAAAAAAA")[1] != views.sc35("AAAAAAAG")[1]

    @pytest.mark.xfail(strict=True, reason="genomic point mutations are not complemented to the coding strand")
    def test_genomic_point_mutation_matches_its_coding_equivalent(self):
        assert interpret_ok("chrX:g.32849814T>C")["hgvs"] == "c.100A>G"
