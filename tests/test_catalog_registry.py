"""The catalog registry: consistency, and a new catalog propagating to every derived table."""
from __future__ import annotations

import dataclasses

import pytest

from gwtc_analysis import catalog_registry as reg


def test_registry_is_consistent():
    """Every run, catalog and release refers to known entries, and the runs are ordered without overlap."""
    runs = list(reg.OBSERVING_RUNS.values())
    for a, b in zip(runs, runs[1:]):
        assert a.start_gps < a.end_gps <= b.start_gps
    for c in reg.CATALOGS.values():
        assert c.runs and all(r in reg.OBSERVING_RUNS for r in c.runs)
        assert c.zenodo or c.products_from in reg.CATALOGS, c.key       # PE files and skymaps come from somewhere
    for s in reg.SENSITIVITY_RELEASES.values():
        assert all(r in reg.OBSERVING_RUNS for r in s.runs)
    assert reg.DEFAULT_RATES_RELEASE in reg.SENSITIVITY_RELEASES and reg.DEFAULT_H0_RELEASE in reg.SENSITIVITY_RELEASES
    # the historical tables are reproduced
    assert reg.allowed_catalogs() == ("GWTC-1", "GWTC-2.1", "GWTC-3", "GWTC-4", "GWTC-4.1", "GWTC-5", "GWTC-6",
                                      "ALL")
    assert list(reg.zenodo_releases()) == ["GWTC-6", "GWTC-5", "GWTC-4.1", "GWTC-4", "GWTC-3",
                                           "GWTC-2.1"]                      # newest first
    # the update GWTC-4.1 (a re-analysis of O4a) is used only when named: ALL and the defaults are unchanged
    assert reg.default_catalog_keys() == ("GWTC-1", "GWTC-2.1", "GWTC-3", "GWTC-4", "GWTC-5", "GWTC-6")
    assert tuple(reg.expand_all(["ALL"])) == reg.default_catalog_keys()
    assert reg.update_catalogs(["GWTC-4.1", "GWTC-5"]) == ("GWTC-4.1",) and reg.is_update("GWTC-4.1")
    assert "GWTC-4.1" not in reg.skymap_catalogs() and "GWTC-4.1" not in reg.gwosc_lists()
    assert reg.products_catalog("GWTC-1") == "GWTC-2.1" and reg.products_catalog("GWTC-4") == "GWTC-4"
    assert reg.release_catalogs("gwtc4") == ("GWTC-1", "GWTC-2.1", "GWTC-3", "GWTC-4")


def test_a_new_catalog_is_one_registry_entry(monkeypatch):
    """Adding a catalog (here a mock GWTC-7 for an O5 run) updates every derived view."""
    runs = dict(reg.OBSERVING_RUNS, O5=reg.ObservingRun("O5", 1530000000, 1560000000))
    cats = dict(reg.CATALOGS, **{"GWTC-7": reg.Catalog("GWTC-7", "GWTC-7.0", ("O5",),
                                                       zenodo=(reg.ZenodoRelease("99999999", "GWTC7_Skymaps.tar.gz"),),
                                                       s3_prefix="GWTC-7/")})
    rel = dict(reg.SENSITIVITY_RELEASES, gwtc7=dataclasses.replace(
        reg.SENSITIVITY_RELEASES["gwtc6"], key="gwtc7", record="88888888", runs=tuple(runs)))
    monkeypatch.setattr(reg, "OBSERVING_RUNS", runs)
    monkeypatch.setattr(reg, "CATALOGS", cats)
    monkeypatch.setattr(reg, "SENSITIVITY_RELEASES", rel)
    assert reg.allowed_catalogs()[-2:] == ("GWTC-7", "ALL")
    assert reg.gwosc_aliases()["GWTC-7"] == "GWTC-7.0" and reg.gwosc_lists()[-1] == "GWTC-7.0"
    assert list(reg.zenodo_releases())[0] == "GWTC-7"
    assert reg.skymap_catalogs()[-1] == "GWTC-7" and reg.s3_prefix("GWTC-7") == "GWTC-7/"
    assert reg.catalog_runs_map()["GWTC-7"] == ("O5",) and "O5" in reg.observing_runs()
    assert "GWTC-7" in reg.release_catalogs("gwtc7") and "GWTC-7" not in reg.release_catalogs("gwtc6")
    assert "GWTC-7: O5" in reg.catalog_runs_help()
    with pytest.raises(KeyError):
        reg.release_catalogs("gwtc8")


def test_readme_and_docs_name_the_catalogs_of_this_version():
    """The coverage blocks of the README and the docs home page match the registry and the package version
    (regenerate them with `python gwtc_analysis/gen_readme_cli_tables.py`)."""
    from pathlib import Path
    from gwtc_analysis import __version__
    root = Path(__file__).resolve().parents[1]
    expected = reg.coverage_text(__version__, markdown=True)
    for f in ("README.md", "docs/index.md"):
        assert expected in (root / f).read_text(encoding="utf-8"), f
    assert reg.catalog_name("GWTC-4") == "GWTC-4.0" and reg.latest_catalog().key == "GWTC-6"


def test_events_without_a_release_skymap():
    assert not reg.has_release_skymap("GW170817-v3") and not reg.has_release_skymap("GW170817")
    assert reg.has_release_skymap("GW170814-v3") and reg.has_release_skymap("GW190425_081805-v3")
