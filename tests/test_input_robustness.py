"""Inputs a person might type must produce a result or a question, never an unhandled error."""
import random

import pytest

from interpreter import views

from .oracle import exon_end, exon_start


def assert_handled(variant):
    assert views.interpret_variant(variant)["status"] in ("ok", "triage", "error"), variant


AWKWARD_INPUTS = [
    "", "   ", "deletion", "dup", "exon", "45", "45-50", "c.", "g.", "del45", "dup 2", "c.100", "c.100del",
    "c.100dup", "c.100_101insA", "c.100_101ins", "c.100_102delinsTT", "c.100A>", ">", "c.>A", "c.100A>G",
    "deletion of exons 45-50", "DELETION OF EXONS 45-50", "Deletion of exons 50-45", "Deletion of exons 45–50",
    "Deletion of exons 45 to 50", "Deletion of exons 0-3", "Deletion of exons 80-81", "Deletion of exon 0",
    "Duplication of exon 80", "Deletion of exons 45, 47", "(Nucleotide) del 45", "c.99999del", "g.123del", "chrX",
    "chrX:", "chrX:1-2", "chrX:33000000", "NC_000023.11:g.", "NM_004006.2:c.100A>G", "NM_004006.3:c.100A>G",
    "NM_004006.2", "p.Arg100*", "éè", "%s", "{{7*7}}", "<script>alert(1)</script>",
    "c.100A>G'; DROP TABLE x;--", "c.11055dup", "c.183delA", "dup ex 54", "c.70T>C", "c.187-?_960+?del", "c.10453_10454delinsTA",
]


@pytest.mark.parametrize("variant", AWKWARD_INPUTS)
def test_awkward_input_is_handled(variant):
    assert_handled(variant)


@pytest.mark.parametrize("variant", ["a" * 5000, "1" * 5000])
def test_oversized_input_is_refused(variant):
    assert views.interpret_variant(variant)["status"] == "error"


@pytest.mark.parametrize("variant", ["c.-100del", "c.-20A>G", "c.*5G>A", "c.*100del", "NM_004006.2:c.*5G>A"])
def test_untranslated_positions_are_not_read_as_coding_positions(variant):
    assert views.interpret_variant(variant)["triage"]["title"] == "Position outside the coding sequence"


def test_every_exon_boundary_is_handled():
    for exon in range(2, 79):
        assert_handled("c.%d_%ddel" % (exon_start(exon), exon_end(exon)))
        assert_handled("c.%d_%ddup" % (exon_start(exon), exon_end(exon) - 1))
        assert_handled("c.%d+50_%d-50del" % (exon_end(exon - 1), exon_start(exon + 1)))


@pytest.mark.slow
def test_generated_variants_are_handled():
    """Seeded, so a failure names an input that can be replayed."""
    rng = random.Random(20261104)
    for _ in range(600):
        first = rng.randint(1, 11055)
        last = min(first + rng.choice([0, 1, 2, 3, 10, 40, 500, 3000]), 11055)
        offset = rng.choice(["", "+1", "+2", "+5", "-1", "-2", "+200", "-200"])
        kind = rng.choice(["del", "dup", "delinsA", "delinsTTT", "insG", "A>G", "C>T", "G>A"])
        if ">" in kind:
            assert_handled("c.%d%s%s" % (first, offset, kind))
        else:
            assert_handled("c.%d%s_%d%s" % (first, offset, last, kind))


@pytest.mark.slow
@pytest.mark.parametrize("exon", [1, 2, 8, 30, 44, 50, 51, 62, 70, 78])
def test_splice_site_changes_are_handled(exon):
    end, next_start = exon_end(exon), exon_end(exon) + 1
    for variant in ("c.%d+1G>A" % end, "c.%d+2T>G" % end, "c.%d+5G>A" % end, "c.%d-1G>A" % next_start, "c.%d-2A>G" % next_start):
        assert_handled(variant)


class TestSpliceScoringInDeployment:
    def test_does_not_depend_on_the_working_directory(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        assert len(views.maxent(["CAGGTAAGT"], "Donor")) == 1

    def test_works_when_path_holds_only_the_virtualenv(self, tmp_path, monkeypatch):
        """deploy.sh gives the service a PATH without /usr/bin."""
        monkeypatch.setenv("PATH", str(tmp_path))
        assert len(views.maxent(["CAGGTAAGT"], "Donor")) == 1

    def test_uses_no_file_shared_between_workers(self, monkeypatch):
        def fail_on_shared_file(path, *args, **kwargs):
            raise AssertionError("maxent opened %s" % path)

        monkeypatch.setattr("builtins.open", fail_on_shared_file)
        assert len(views.maxent(["CAGGTAAGT"], "Donor")) == 1
