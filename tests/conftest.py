import os
import re
import sys

import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from app import app as flask_app  # noqa: E402
from interpreter import views  # noqa: E402

real_myvariant_search = views.myVariantSearch


@pytest.fixture(autouse=True)
def no_network(monkeypatch):
    """Keeps the suite offline and repeatable. Tests of the lookup itself replace this."""
    monkeypatch.setattr(views, "myVariantSearch", lambda hgvs: [])


@pytest.fixture
def client():
    """A client that behaves like production: an unhandled error becomes an HTTP 500."""
    flask_app.config.update(TESTING=False, PROPAGATE_EXCEPTIONS=False)
    return flask_app.test_client()


def listed_skips(result):
    """Returns the exon skips offered in a result, as a set of sorted exon tuples."""
    skips = set()
    for item in result["posskip"]:
        match = re.search(r"<b>Exons? (\d+)(?: and (\d+))?</b>", item)
        if match:
            skips.add(tuple(sorted(int(group) for group in match.groups() if group)))
    return skips


def interpret_ok(variant):
    """Interprets a variant and returns its result, failing if it was not interpreted."""
    payload = views.interpret_variant(variant)
    assert payload["status"] == "ok", payload
    return payload["result"]


def is_frameshift(result):
    return not any("no frameshift predicted" in item for item in result["posskip"])
