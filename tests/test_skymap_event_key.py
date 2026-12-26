"""Offline tests for matching catalog event ids to skymap event names."""
from __future__ import annotations

import pytest

from gwtc_analysis.gw_stat import skymap_event_key

KNOWN = {"GW150914_095045", "GW170817_124104", "GW190412_053044", "GW190521_030229", "GW190521_074359"}


@pytest.mark.parametrize("ev_id, key", [
    ("GW190412_053044-v3", "GW190412_053044"),   # full name: unchanged behaviour
    ("GW150914-v4", "GW150914_095045"),          # GWTC-1 short name in GWOSC
    ("GW150914", "GW150914_095045"),
    ("GW190521-v3", None),                       # ambiguous short name: two events that day
    ("GW151226-v3", None),                       # no skymap for it
    ("", None),
    (None, None),
])
def test_skymap_event_key(ev_id, key):
    """Full names pass through; a short name maps to its unique full-name skymap."""
    assert skymap_event_key(ev_id, KNOWN) == key


def test_short_name_skymap_kept_as_is():
    """A skymap indexed under a short name is matched directly."""
    assert skymap_event_key("GW170817-v3", {"GW170817"}) == "GW170817"


def test_gwtc6_skymap_names():
    """GWTC-6.0 names carry the calibration version and the sampler (C00_<waveform>_<sampler>[_multiband])."""
    from gwtc_analysis.gw_stat import choose_skymap, skymap_waveform

    def maps(event, *tags):
        names = [f"IGWN-GWTC6p0-31a88669f_20-{event}-C00_{t}_Skymap_PEDataRelease.fits.gz" for t in tags]
        return {skymap_waveform(n): t for n, t in zip(names, tags)}

    m = maps("GW250207_115645", "IMRPhenomXAS_Bilby", "IMRPhenomXPHM_SpinTaylor_Bilby", "Mixed_Bilby",
             "SEOBNRv5PHM_Bilby", "SEOBNRv5PHM_RIFT", "SEOBNRv5PHM_DINGO")
    assert len(m) == 6                                               # the samplers of one waveform stay apart
    assert choose_skymap(m, "Mixed") == ("Mixed", "Mixed_Bilby")     # not the first by name (IMRPhenomXAS)
    assert choose_skymap(m, "C00:IMRPhenomXPHM-SpinTaylor:Bilby")[1] == "IMRPhenomXPHM_SpinTaylor_Bilby"
    assert choose_skymap(m, "C00:SEOBNRv5PHM:RIFT")[1] == "SEOBNRv5PHM_RIFT"
    assert choose_skymap(m, "SEOBNRv5PHM")[1] == "SEOBNRv5PHM_Bilby"
    m = maps("GW250206_212530", "IMRPhenomNSBH_Bilby_multiband", "IMRPhenomXPHM_SpinTaylor_Bilby_multiband",
             "IMRPhenomXP_NRTidalv3_Bilby_multiband", "IMRPhenomXP_NRTidalv3_Bilby_multiband_lowspin")
    assert len(m) == 4 and choose_skymap(m)[0] == "IMRPhenomXPHM_SpinTaylor"
    assert choose_skymap(m, "C00:IMRPhenomXP_NRTidalv3:Bilby:multiband:lowspin")[1].endswith("lowspin")
