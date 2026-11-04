"""
One test group per problem reported to dove.dmd.interpreter@gmail.com, named by the date of
the email. Every input below comes from a real report, so a failure here means a problem
users already hit has come back.
"""
import pytest

from interpreter import views

from .conftest import interpret_ok, is_frameshift, listed_skips, real_myvariant_search
from .oracle import exon_end, exon_start, span_size

# Variants reported as "Server Error (500)": (input, nucleotides affected).
REPORTED_500S = [
    # 2026-11-04, "DOVE Tool - Server Error (500) When Submitting DMD Variants"
    ("Deletion of exons 8-9", span_size(8, 9)),
    ("Deletion of exons 12-18", span_size(12, 18)),
    ("Deletion of exons 12-51", span_size(12, 51)),
    ("Deletion of exon 12", span_size(12, 12)),
    ("Deletion of exon 44", span_size(44, 44)),
    ("Deletion of exon 18", span_size(18, 18)),
    ("Deletion of exon 51", span_size(51, 51)),
    # 2024-11-15, "Error when searching for CNV variant"
    ("Duplication of exons 51-60", span_size(51, 60)),
    # 2026-04-18, "Issue with exon 18-38 deletion input and frame determination in DOVE"
    ("Deletion of exons 18-38", span_size(18, 38)),
]
ALL_REPORTED_INPUTS = [case[0] for case in REPORTED_500S] + ["c.7309+2T>G"]


@pytest.mark.parametrize("variant,length", REPORTED_500S)
def test_reported_variant_is_interpreted_correctly(variant, length):
    result = interpret_ok(variant)
    assert result["length_mutation"] == length
    # Every reported range happens to be out of frame.
    assert length % 3 != 0
    assert is_frameshift(result)


@pytest.mark.parametrize("variant", ALL_REPORTED_INPUTS)
def test_reported_variant_works_through_the_api(client, variant):
    """The home page sends every variant through this endpoint."""
    response = client.post("/api/interpret", json={"mutation": variant})
    assert response.status_code == 200
    assert response.get_json()["status"] == "ok"


@pytest.mark.parametrize("variant", ALL_REPORTED_INPUTS)
def test_reported_variant_works_through_the_results_page(client, variant):
    response = client.post("/results", data={"mutation": variant})
    assert response.status_code == 200
    assert b"could not interpret" not in response.data


class TestSpliceSiteVariantFrom20261104:
    """c.7309+2T>G crashed whenever a splice score fell, which is what a splice variant does."""

    def test_is_reported_as_intronic_with_a_splice_alteration(self):
        result = interpret_ok("c.7309+2T>G")
        assert result["mutype"] == "Intronic"
        assert "Splice site alteration predicted" in result["splice_message"]

    def test_shows_the_donor_score_falling(self):
        rows = interpret_ok("c.7309+2T>G")["splice_result"]
        assert any("Donor" in row and "-" in row.split("<td>")[-1] for row in rows)

    def test_percent_change_has_a_single_sign(self):
        assert not any("--" in row for row in interpret_ok("c.7309+2T>G")["splice_result"])

    @pytest.mark.parametrize("variant", ["c.7310-2A>G", "c.7310-1G>A", "c.7309+1G>A", "c.7309G>A"])
    def test_neighbouring_splice_variants_are_also_interpreted(self, variant):
        interpret_ok(variant)


class TestExon18To38From20260418:
    """Exon 18 is 124 nt, so only the range starting at 18 is out of frame."""

    def test_neighbouring_ranges_are_in_frame(self):
        assert not is_frameshift(interpret_ok("Deletion of exons 17-38"))
        assert not is_frameshift(interpret_ok("Deletion of exons 19-38"))

    def test_deletion_and_duplication_of_the_same_range_both_work(self):
        assert is_frameshift(interpret_ok("Deletion of exons 18-38"))
        assert is_frameshift(interpret_ok("Duplication of exons 18-38"))


class TestFrameAssumptionsFrom20260418:
    """The reporter asked what exon-based input assumes, and whether breakpoints in exons matter."""

    def test_exon_based_result_states_its_assumption(self):
        notes = " ".join(interpret_ok("Deletion of exons 18-38")["frame_notes"])
        assert "whole of each listed exon" in notes
        assert "c. coordinates" in notes

    def test_nucleotide_input_does_not_carry_the_exon_assumption(self):
        assert interpret_ok("c.6439_6614del")["frame_notes"] == []

    def test_breakpoint_inside_an_exon_changes_the_frame_call(self):
        assert not is_frameshift(interpret_ok("Deletion of exons 17-38"))
        one_base_shorter = "c.%d_%ddel" % (exon_start(17), exon_end(38) - 1)
        assert is_frameshift(interpret_ok(one_base_shorter))


class TestGenomicIntervalFrom20251024:
    """A duplication given as chrX:32,603,868-33,141,513 because its breakpoints are intronic."""

    REPORTED = "chrX:32,603,868-33,141,513"

    def test_type_is_asked_for_when_missing(self):
        payload = views.interpret_variant(self.REPORTED)
        assert payload["status"] == "triage"
        values = [option["value"] for option in payload["triage"]["options"]]
        assert "Duplication chrX:32603868-33141513 (GRCh38)" in values
        assert "Duplication chrX:32603868-33141513 (GRCh37)" in values

    def test_every_offered_option_can_be_interpreted(self):
        for option in views.interpret_variant(self.REPORTED)["triage"]["options"]:
            interpret_ok(option["value"])

    def test_duplication_on_grch38_affects_exons_2_to_12(self):
        result = interpret_ok("Duplication " + self.REPORTED + " (GRCh38)")
        assert result["exons"] == [2, 12]
        assert result["length_mutation"] == span_size(2, 12)

    def test_duplication_on_grch37_affects_exons_2_to_13(self):
        result = interpret_ok("Duplication " + self.REPORTED + " (GRCh37)")
        assert result["exons"] == [2, 13]
        assert result["length_mutation"] == span_size(2, 13)

    def test_assumed_assembly_is_stated_with_what_the_other_would_give(self):
        notes = " ".join(interpret_ok("Duplication " + self.REPORTED)["frame_notes"])
        assert "GRCh38 (hg38) was assumed" in notes
        assert "GRCh37/hg19: 2-13" in notes

    @pytest.mark.parametrize(
        "variant",
        [
            "chrX:32603868-33141513dup",
            "NC_000023.11:g.32603868_33141513dup",
            "g.32603868_33141513dup",
            "Duplication X:32,603,868-33,141,513",
        ],
    )
    def test_equivalent_notations_agree(self, variant):
        assert interpret_ok(variant)["exons"] == [2, 12]

    def test_refseq_chromosome_version_selects_the_assembly(self):
        assert interpret_ok("NC_000023.10:g.32603868_33141513dup")["exons"] == [2, 13]

    def test_genomic_coordinates_are_kept_on_the_stated_assembly(self):
        result = interpret_ok("Duplication chrX:32603868-33141513 (GRCh38)")
        assert result["ghgvs"] == "ChrX:32603868_33141513dup"
        assert result["ghgvs19"] == "ChrX:32621985_33159630dup"

    def test_interval_inside_one_intron_says_so(self):
        payload = views.interpret_variant("chrX:33000000-33010000del")
        assert payload["triage"]["title"] == "Variant is intronic"

    def test_interval_outside_the_gene_is_rejected(self):
        payload = views.interpret_variant("chrX:1000000-2000000dup")
        assert payload["triage"]["title"] == "Genomic coordinates out of range"


class TestIntronicBreakpoints:
    """
    Follows from the two emails above. Breakpoints in introns used to be counted as the
    nearest exon base, which added a false base and reversed the frame call.
    """

    @pytest.mark.parametrize(
        "variant",
        ["c.93+100_186+100del", "c.93+100_187-100del", "c.94-100_186+100del", "c.94-100_187-100del"],
    )
    def test_exon_3_deletion_is_in_frame_however_its_breakpoints_are_written(self, variant):
        result = interpret_ok(variant)
        assert result["exons"] == [3]
        assert result["length_mutation"] == 93
        assert not is_frameshift(result)

    def test_duplication_with_intronic_breakpoints(self):
        result = interpret_ok("c.93+5_187-5dup")
        assert result["exons"] == [3]
        assert result["length_mutation"] == 93

    def test_multi_exon_deletion_offers_the_same_skips_as_exon_input(self):
        intronic = interpret_ok("c.%d+500_%d-500del" % (exon_end(44), exon_start(51)))
        assert intronic["exons"] == [45, 50]
        assert listed_skips(intronic) == listed_skips(interpret_ok("Deletion of exons 45-50"))

    def test_unknown_breakpoints_in_the_flanking_introns_are_understood(self):
        result = interpret_ok("c.187-?_960+?del")
        assert result["hgvs"] == "c.187-?_960+?del"
        assert result["exons"] == [4, 9]
        assert result["length_mutation"] == span_size(4, 9)
        assert not is_frameshift(result)

    def test_user_notation_is_kept_in_the_result(self):
        assert interpret_ok("c.93+100_187-100del")["hgvs"] == "c.93+100_187-100del"

    def test_breakpoint_inside_an_exon_warns_that_splicing_is_unpredictable(self):
        assert "RNA analysis" in " ".join(interpret_ok("c.93+100_200del")["frame_notes"])

    def test_offset_not_anchored_on_an_exon_boundary_is_questioned(self):
        assert views.interpret_variant("c.100+5_200del")["triage"]["title"] == "Check intronic position"

    def test_uncertain_range_from_test_cases_file_still_works(self):
        result = interpret_ok("NM_004006.2:c.(7098+382_7099-106)_(7200+142_7201-72)del")
        assert result["length_mutation"] == 102
        assert result["exons"] == [49]


class TestServiceReliabilityFrom20251217And20260802:
    """Reports that the site mostly returns errors: nothing optional may take a page down."""

    @pytest.fixture
    def myvariant_down(self, monkeypatch):
        import myvariant

        class Unreachable:
            def query(self, *args, **kwargs):
                raise ConnectionError("myvariant.info is down")

        monkeypatch.setattr(myvariant, "MyVariantInfo", Unreachable)
        monkeypatch.setattr(views, "myVariantSearch", real_myvariant_search)

    def test_outage_returns_no_hits_instead_of_raising(self, myvariant_down):
        assert views.myVariantSearch("c.6439_6614del") is None

    def test_outage_is_explained_to_the_user(self):
        message = views.ClinVar(None, "c.100A>G")
        assert "unavailable" in message
        assert "ncbi.nlm.nih.gov/clinvar" in message

    def test_api_survives_an_outage(self, client, myvariant_down):
        response = client.post("/api/interpret", json={"mutation": "Deletion of exon 45"})
        assert response.status_code == 200
        assert "unavailable" in response.get_json()["result"]["cv"]

    def test_clinvar_entry_without_rcv_records_is_handled(self):
        assert "not found" in views.ClinVar([{"clinvar": {"variant_id": 1}}], "c.100A>G")

    def test_splice_scoring_failure_does_not_stop_the_interpretation(self, monkeypatch):
        monkeypatch.setattr(views, "maxent", lambda sequence, side: [])
        interpret_ok("c.7309+2T>G")

    @pytest.fixture
    def interpreter_failure(self, monkeypatch):
        def fail(_variant):
            raise RuntimeError("unexpected")

        monkeypatch.setattr(views, "interpret_variant", fail)

    def test_unexpected_failure_in_the_api_is_json_the_home_page_can_show(self, client, interpreter_failure):
        response = client.post("/api/interpret", json={"mutation": "c.1A>G"})
        assert response.status_code == 500
        body = response.get_json()
        assert body["status"] == "error"
        assert body["message"]

    def test_unexpected_failure_on_the_results_page_is_helpful(self, client, interpreter_failure):
        response = client.post("/results", data={"mutation": "c.1A>G"})
        assert response.status_code == 500
        assert b"could not interpret" in response.data
        assert b"c.1A&gt;G" in response.data
        assert b"mailto:dove.dmd.interpreter@gmail.com" in response.data
