"""
Checks that results reach the page. The home page draws them with static/app.js from the
/api/interpret response, so a field the API returns is invisible until app.js renders it.
That is how the In Silico and Therapies tabs were lost, and what these tests guard against.
"""
import os
import re

import pytest

from interpreter import views

from .conftest import interpret_ok

STATIC = os.path.join(os.path.dirname(views.__file__), "static")

# Every API field a results tab depends on.
TAB_FIELDS = {
    "insilico-tab": [
        "large_deletion", "nsfp_score", "rescueese", "esefinder", "ess_message", "splice_result", "splice_message2",
    ],
    "therapies-tab": ["posskip", "readthrough_elig"],
    "overview-tab": [
        "hgvs", "ghgvs", "ghgvs19", "mutype", "exons", "domains", "length_mutation", "consequence",
        "consequence_message", "frame_notes", "therapy", "splice_message", "motif_message", "insilico_message", "cv",
    ],
    "myvariant-tab": ["mv_results"],
}
PREDICTION_TOOLS = ["sift", "polyphen", "lrt", "mutationtaster", "mutationassessor", "fathmm", "provean", "metasvm"]


@pytest.fixture(scope="module")
def app_js():
    with open(os.path.join(STATIC, "app.js")) as script:
        return script.read()


@pytest.fixture
def home_page(client):
    return client.get("/").get_data(as_text=True)


@pytest.fixture
def legacy_results(client):
    return client.post("/results", data={"mutation": "Deletion of exon 45"}).get_data(as_text=True)


class TestHomePageTabs:
    @pytest.mark.parametrize(
        "pane,label",
        [
            ("overview-tab", "Overview"),
            ("insilico-tab", "<i>In Silico</i> Predictions"),
            ("therapies-tab", "Therapies"),
            ("myvariant-tab", "MyVariant.info"),
        ],
    )
    def test_tab_opens_a_pane(self, home_page, pane, label):
        assert '<a data-toggle="tab" href="#%s">%s</a>' % (pane, label) in home_page
        assert 'id="%s"' % pane in home_page

    def test_references_are_not_a_tab(self, home_page, legacy_results):
        for page in (home_page, legacy_results):
            assert not re.search(r'data-toggle=["\']tab["\'] href=["\']#[^"\']*["\']>\s*(?:<p>)?References', page)
            assert "litsearch" not in page


def test_every_example_input_on_the_home_page_works(client, home_page):
    examples = re.findall(r"getElementById\('mutation-input'\)\.value='([^']+)'", home_page)
    assert len(examples) == 6
    for example in examples:
        response = client.post("/api/interpret", json={"mutation": example})
        assert response.status_code == 200, example
        assert response.get_json()["status"] == "ok", example


class TestRenderingIsWiredUp:
    @pytest.mark.parametrize("field", [field for fields in TAB_FIELDS.values() for field in fields])
    def test_app_js_reads_every_field_a_tab_needs(self, app_js, field):
        assert "data.%s" % field in app_js, field

    @pytest.mark.parametrize("tool", PREDICTION_TOOLS)
    def test_each_prediction_tool_has_a_cell_and_is_rendered(self, app_js, home_page, tool):
        assert "'%s'" % tool in app_js
        assert 'id="res-%s"' % tool in home_page

    def test_every_element_app_js_writes_to_exists(self, app_js, home_page):
        written = re.findall(r"getElementById\('(res-[a-z0-9-]+)'\)", app_js)
        assert written
        for element in written:
            assert 'id="%s"' % element in home_page, element

    def test_every_result_element_is_written_by_app_js(self, app_js, home_page):
        for element in re.findall(r'id="(res-[a-z0-9-]+)"', home_page):
            if element.removeprefix("res-") in PREDICTION_TOOLS:
                continue
            assert "'%s'" % element in app_js, element

    @pytest.mark.parametrize("variant", ["Deletion of exon 45", "c.100A>G", "c.583C>T", "c.7309+2T>G"])
    def test_api_supplies_every_field_app_js_reads(self, client, app_js, variant):
        result = client.post("/api/interpret", json={"mutation": variant}).get_json()["result"]
        for field in set(re.findall(r"\bdata\.([a-z_0-9]+)", app_js)) - {"title", "body", "input", "options", "status", "message", "result", "triage"}:
            assert field in result, field

    def test_user_text_is_not_inserted_as_markup(self, app_js):
        assert "${data.hgvs}" not in app_js.replace("`${data.transcript}:${data.hgvs}`", "")
        assert "onclick=" not in app_js


class TestInSilicoValues:
    def test_missense_has_functional_predictions(self):
        result = interpret_ok("c.100A>G")
        assert "Damaging/Tolerated" in result["sift"]

    @pytest.mark.parametrize("variant", ["c.7309+2T>G", "c.7310-2A>G", "c.31+1G>A", "c.31+2000G>A"])
    def test_intronic_variant_has_motif_results(self, variant):
        result = interpret_ok(variant)
        for field in ("rescueese", "esefinder", "ess_message"):
            assert result[field], (variant, field)
        assert result["splice_result"] or result["splice_message2"]

    def test_splice_variant_has_a_donor_row(self):
        assert any("Donor" in row for row in interpret_ok("c.7309+2T>G")["splice_result"])

    def test_motif_summary_reaches_the_overview_for_intronic_variants(self, monkeypatch):
        monkeypatch.setattr(views, "ese_find", lambda *args: (True, False, False, [], []))
        assert "splice regulatory" in interpret_ok("c.7309+2T>G")["motif_message"]

    def test_large_deletion_is_flagged_so_the_tab_can_explain(self):
        assert interpret_ok("Deletion of exon 45")["large_deletion"] is True

    def test_esefinder_changes_are_listed(self):
        _, esefinder, _ = views._motif_results(False, True, False, [["SC35", "+1.2", "<c>+50%</c>"]])
        assert "SC35" in esefinder and "+50%" in esefinder


class TestTherapiesValues:
    def test_out_of_frame_deletion_lists_skips(self):
        skips = " ".join(interpret_ok("Deletion of exon 45")["posskip"])
        assert "Exon 44" in skips and "Exon 46" in skips

    def test_nonsense_variant_has_a_readthrough_result(self):
        assert "Eligible" in interpret_ok("c.583C>T")["readthrough_elig"]

    def test_intronic_variant_explains_skipping_rather_than_showing_a_blank_row(self):
        assert "requires RNA analysis" in " ".join(interpret_ok("c.7309+2T>G")["posskip"])

    def test_intronic_variant_location_is_reported(self):
        assert interpret_ok("c.7309+2T>G")["domains"] == "Intron only"


class TestDomainsValue:
    def test_lists_domains_across_the_whole_deletion_with_a_break_between_them(self):
        domains = interpret_ok("Deletion of exons 6-21")["domains"]
        assert "Calponin Homology 2" in domains
        assert "Repeat 5" in domains
        assert ")Central" not in domains


class TestReferencesFooter:
    PUBLICATION = "DMD Open-access Variant Explorer (DOVE)"

    def test_home_page_has_the_references_in_its_footer(self, home_page):
        footer = home_page[home_page.index('id="footer"'):]
        for text in (self.PUBLICATION, "Exon Skipping Therapy", "Read-through Therapy", "Splice Sites", "Data & Sequences"):
            assert text in footer, text

    def test_footer_follows_the_results_container(self, home_page):
        assert home_page.index('id="results-container"') < home_page.index('id="footer"')

    def test_legacy_results_page_has_the_references_once(self, legacy_results):
        assert legacy_results.count(self.PUBLICATION) == 1

    def test_legacy_footer_is_outside_the_tab_panes(self, legacy_results):
        assert legacy_results.index("id = 'myvar'") < legacy_results.index('id="footer"')
        assert legacy_results[legacy_results.index('id="footer"'):].count("tab-pane") == 0

    def test_transcript_link_works_without_a_result(self, home_page, legacy_results):
        for page in (home_page, legacy_results):
            assert 'nuccore/NM_004006.2"' in page

    def test_contact_links_are_kept(self, home_page):
        assert "View the code and contribute at GitHub" in home_page
        assert "mailto:dove.dmd.interpreter@gmail.com" in home_page
