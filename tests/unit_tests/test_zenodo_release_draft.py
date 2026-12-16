# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""The Zenodo release script resumes an unpublished draft of its series.

A failed upload leaves a draft behind, and Zenodo then refuses a second
`newversion` for the series. These tests run the draft lookup against a
replaced `api` function, so nothing talks to Zenodo.
"""

import importlib.util
import pathlib

import pytest

SCRIPT_PATH = (
    pathlib.Path(__file__).resolve().parents[2]
    / ".github"
    / "scripts"
    / "zenodo_release.py"
)


def load_release_script():
    """Import the release script from its file, it is not a package module."""
    specification = importlib.util.spec_from_file_location(
        "zenodo_release_under_test", SCRIPT_PATH
    )
    module = importlib.util.module_from_spec(specification)
    specification.loader.exec_module(module)
    return module


def make_draft(identifier, version, concept="20357011", submitted=False):
    """Return a deposition dictionary shaped like the Zenodo API answer."""
    return {
        "id": identifier,
        "conceptrecid": concept,
        "submitted": submitted,
        "metadata": {"version": version},
    }


def find_with_depositions(monkeypatch, depositions):
    """Run the lookup while the API answers with the given depositions."""
    script = load_release_script()

    def fake_api(method, url, **keyword_arguments):
        assert method == "GET"
        assert "status=draft" in url
        return depositions

    monkeypatch.setattr(script, "api", fake_api)
    return script.find_unpublished_draft("v0.11.0", "v0.10.3")


def test_no_draft_means_a_new_version_is_created(monkeypatch):
    assert find_with_depositions(monkeypatch, []) is None


def test_a_draft_of_another_series_is_ignored(monkeypatch):
    other_series = make_draft(1, "v0.11.0", concept="999")
    assert find_with_depositions(monkeypatch, [other_series]) is None


def test_a_published_deposition_is_not_a_draft(monkeypatch):
    published = make_draft(2, "v0.11.0", submitted=True)
    assert find_with_depositions(monkeypatch, [published]) is None


def test_the_draft_of_the_same_version_is_resumed(monkeypatch):
    draft = make_draft(25276872, "v0.11.0")
    found = find_with_depositions(monkeypatch, [draft])
    assert found["id"] == 25276872


def test_a_draft_without_a_version_is_resumed(monkeypatch):
    """The failed upload of 0.11.0 left a draft whose version was unset."""
    draft = make_draft(25276872, None)
    found = find_with_depositions(monkeypatch, [draft])
    assert found["id"] == 25276872


def test_a_draft_still_carrying_the_previous_version_is_resumed(monkeypatch):
    draft = make_draft(6, "v0.10.3")
    found = find_with_depositions(monkeypatch, [draft])
    assert found["id"] == 6


def test_a_draft_of_another_version_is_never_touched(monkeypatch):
    draft = make_draft(3, "v0.12.0")
    with pytest.raises(SystemExit, match="carries version"):
        find_with_depositions(monkeypatch, [draft])


def test_several_drafts_are_refused(monkeypatch):
    drafts = [make_draft(4, "v0.11.0"), make_draft(5, "v0.11.0")]
    with pytest.raises(SystemExit, match="several unpublished drafts"):
        find_with_depositions(monkeypatch, drafts)
