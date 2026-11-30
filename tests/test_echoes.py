"""echoes: the delay of Abedi, Dykaar & Afshordi, their template, the comb search and the combination."""
from __future__ import annotations

import numpy as np
import pytest

from gwtc_analysis import echoes as ec
from gwtc_analysis import echoes_mode as em


def test_barrier_radius():
    """Without spin the barrier of the (2, 2) mode peaks at the light ring, 3 M; a spin brings it closer."""
    assert ec.barrier_radius(0.0) == pytest.approx(3.0, abs=1e-6)
    assert 1 + np.sqrt(1 - 0.68 ** 2) < ec.barrier_radius(0.68) < ec.barrier_radius(0.3) < 3.0


@pytest.mark.parametrize("mass, spin, published", [(67.8, 0.68, 0.2925), (22.6, 0.74, 0.1013), (42.0, 0.66, 0.1778)])
def test_delay_against_the_paper(mass, spin, published):
    """Eq. (6) of the paper for GW150914, GW151226 and LVT151012, from the masses and spins of its Eq. (D7)."""
    assert ec.echo_delay(mass, spin) == pytest.approx(published, rel=5e-3)


def test_delay_scalings():
    """8 M ln(M / l_p) to leading order without spin; grows with the mass and the spin; arrays as scalars."""
    m_s = 60 * ec.G_SI * ec.MSUN_SI / ec.C_SI ** 3
    leading = 8 * m_s * np.log(60 * ec.G_SI * ec.MSUN_SI / ec.C_SI ** 2 / ec.PLANCK_LENGTH)
    assert ec.echo_delay(60.0, 0.0) == pytest.approx(leading, rel=0.02)
    d = ec.echo_delay([60.0, 70.0, 70.0], [0.5, 0.5, 0.8])
    assert d[0] < d[1] < d[2]
    assert d[1] == pytest.approx(ec.echo_delay(70.0, 0.5))


def test_truncation():
    """Half at the cut, 0 long before and 1 after; sharper for a higher frequency."""
    tau = np.linspace(-0.2, 0.1, 601)
    th = ec.truncation(tau, np.full_like(tau, 2 * np.pi * 100), -0.02)
    assert th[np.argmin(np.abs(tau + 0.02))] == pytest.approx(0.5, abs=1e-6)
    assert th[0] < 1e-12 and th[-1] > 1 - 1e-12 and (np.diff(th) >= 0).all()
    assert ec.truncation(np.array([-0.025]), np.array([2 * np.pi * 250]), -0.02)[0] < th[np.argmin(np.abs(tau + 0.025))]


def test_frequency_of_time():
    """A chirp that ends in a damped tone at 250 Hz, with a 20 Hz ripple left once it has faded: the peak is found,
    the frequency follows the chirp before it and stays at the tone after it."""
    fs, n = 4096.0, 4096 * 4
    t = (np.arange(n) - n // 2) / fs
    f_t = np.where(t < 0, 250 - 150 * np.minimum(-t / 0.2, 1.0), 250.0)
    phase = 2 * np.pi * np.cumsum(f_t) / fs
    amp = np.where(t < 0, 1 / (1 + (-t / 0.05)), np.exp(-t / 0.004))
    h = amp * np.exp(-1j * phase) + 0.002 * np.exp(-2j * np.pi * 20 * t)
    shift = 37                                                     # the peak 37 samples after the first one
    h = np.roll(h, shift - n // 2)
    tau, omega, tau_peak = ec.frequency_of_time(h.real, -h.imag, fs, 20.0)
    assert tau_peak == pytest.approx(shift / fs, abs=1.5 / fs)
    f = omega / (2 * np.pi)
    assert f[np.argmin(np.abs(tau + 0.1))] == pytest.approx(175, rel=0.05)
    assert f[np.argmin(np.abs(tau - 0.003))] == pytest.approx(250, rel=0.05)
    assert f[np.argmin(np.abs(tau - 0.2))] == pytest.approx(250, rel=0.05)     # not the 20 Hz of the ripple


def _comb_problem(amplitude=0.4, delay=0.29347, x=1.004, gamma=0.7, n_echo=8, noise=0.0, seed=1):
    """A wavelet h_T and a residual made of its echoes (white noise of unit spectrum): (z, c, step)."""
    fs, n = 8192.0, 8192 * 4
    t = np.arange(n) / fs
    h_t = np.exp(-0.5 * ((t - 0.05) / 0.006) ** 2) * np.cos(2 * np.pi * 240 * (t - 0.05))
    f = np.fft.rfftfreq(n, 1 / fs)
    ht_f = np.fft.rfft(h_t)
    res_f = ec.echo_spectrum(ht_f, f, amplitude, delay, x * delay, gamma, n_echo)
    if noise:
        res_f = res_f + np.fft.rfft(np.random.default_rng(seed).normal(0, noise, n))
    z = np.fft.irfft(res_f * np.conj(ht_f), n=n)                   # <r, h_T delayed by k samples>
    c = np.fft.irfft(np.abs(ht_f) ** 2, n=n)
    return z, c, 1 / fs


def test_comb_search_recovers_the_echoes():
    """Echoes of known interval, first echo, damping and amplitude: all recovered, with rho^2 = A^2 <e, e>."""
    z, c, step = _comb_problem()
    delays = np.arange(0.288, 0.299, ec.DELAY_STEP)
    r = ec.comb_search(z, c, step, delays, 8)
    assert r["delay"] == pytest.approx(0.29347, abs=1.5 * ec.DELAY_STEP)
    assert r["x"] == pytest.approx(1.004, abs=5e-4)
    assert r["gamma"] == pytest.approx(0.7)
    assert r["amplitude"] == pytest.approx(0.4, rel=0.01)
    w = ec.echo_weights([0.7], 8)[0]
    norm = sum(w[i] * w[j] * np.interp(abs(i - j) * 0.29347 / step, np.arange(len(c)), c)
               for i in range(8) for j in range(8))
    assert r["rho"] == pytest.approx(0.4 * np.sqrt(norm), rel=0.01)
    assert len(r["profile"]) == len(delays) and r["profile"].max() == pytest.approx(r["rho"])


def test_comb_search_sign_and_noise():
    """Echoes of the opposite sign give a negative rho at their parameters (the search keeps A >= 0); in noise the
    echoes of SNR 10 are found at their interval."""
    z, c, step = _comb_problem(amplitude=-0.4)
    r = ec.comb_search(z, c, step, np.array([0.29347]), 8, x_grid=np.array([1.004]), gammas=np.array([0.7]))
    assert r["rho"] < 0 and r["amplitude"] == pytest.approx(-0.4, rel=0.01)
    z0, c0, _ = _comb_problem(amplitude=1.0, noise=0.0)
    unit = ec.comb_search(z0, c0, step, np.array([0.29347]), 8, x_grid=np.array([1.004]), gammas=np.array([0.7]))
    sigma = unit["rho"] / 10                      # noise for which these echoes have an SNR of 10
    z, c, step = _comb_problem(amplitude=1.0, noise=sigma)
    r = ec.comb_search(z / sigma ** 2, c / sigma ** 2, step, np.arange(0.288, 0.299, ec.DELAY_STEP), 8)
    assert r["delay"] == pytest.approx(0.29347, abs=3 * ec.DELAY_STEP)
    assert 7 < r["rho"] < 13.5


def test_echo_weights():
    w = ec.echo_weights([0.5], 4)[0]
    assert w.tolist() == [-1.0, 0.5, -0.25, 0.125]


def _pe_file(path, labels, with_final_mass=True):
    import h5py

    names = ["final_spin", "final_mass_source", "redshift"] + (["final_mass"] if with_final_mass else [])
    ps = np.zeros(5, dtype=[(n, float) for n in names])
    ps["final_spin"], ps["final_mass_source"], ps["redshift"] = 0.68, 60.0, 0.1
    if with_final_mass:
        ps["final_mass"] = 66.0
    with h5py.File(path, "w") as h:
        for lab in labels:
            h.create_group(lab).create_dataset("posterior_samples", data=ps)
        h.create_group("history")
    return str(path)


def test_pe_label_and_remnant(tmp_path):
    """The IMRPhenomXPHM analysis is read by default; the detector-frame mass is the file's, or the source-frame one
    redshifted."""
    f = _pe_file(tmp_path / "a.h5", ["C01:SEOBNRv4PHM", "C01:IMRPhenomXPHM", "C01:Mixed"])
    assert ec.pe_label(f) == "C01:IMRPhenomXPHM"
    assert ec.pe_label(f, "C01:Mixed") == "C01:Mixed"
    with pytest.raises(ValueError, match="not in"):
        ec.pe_label(f, "C01:Other")
    g = _pe_file(tmp_path / "b.h5", ["bilby-IMRPhenomXPHM-SpinTaylor_prod-reweighted"], with_final_mass=False)
    assert ec.pe_label(g) == "bilby-IMRPhenomXPHM-SpinTaylor_prod-reweighted"
    mass, spin = ec.remnant_samples(g, ec.pe_label(g))
    assert mass == pytest.approx(66.0) and spin == pytest.approx(0.68)
    assert ec.remnant_samples(f, "C01:Mixed")[0] == pytest.approx(66.0)
    with pytest.raises(ValueError, match="no IMRPhenomXPHM"):
        ec.pe_label(_pe_file(tmp_path / "c.h5", ["C01:SEOBNRv4PHM"]))


def test_combine():
    """One event: its own p-value. Several: the sum against sums of the backgrounds, never below what they resolve;
    Fisher's combination alongside."""
    rng = np.random.default_rng(3)
    b1, b2 = rng.chisquare(4, 99), rng.chisquare(4, 199)
    one = em.combine([np.percentile(b1, 90)], [b1])
    assert one["p_value"] == one["p_values"][0] == pytest.approx(0.11, abs=0.011)
    assert one["fisher_p_value"] == pytest.approx(one["p_values"][0])
    quiet = em.combine([np.median(b1), np.median(b2)], [b1, b2])
    assert 0.3 < quiet["p_value"] < 0.7 and quiet["Lambda"] == pytest.approx(np.median(b1) + np.median(b2))
    loud = em.combine([b1.max() + 50, b2.max() + 50], [b1, b2])
    assert loud["p_value"] == pytest.approx(1 / (100 * 200)) == loud["p_value_floor"]
    assert loud["fisher_p_value"] < 1e-3


def test_run_combine_and_report(tmp_path):
    """Two events with results in their work directories: combined.json, the table and the report."""
    from gwtc_analysis import scalar_cloud as sc

    rng = np.random.default_rng(5)
    for e, lam in (("GWA", 9.0), ("GWB", 3.0)):
        wd = tmp_path / e
        (wd / "background").mkdir(parents=True)
        sc._dump(wd / "event.json", dict(event=e))
        sc._dump(wd / "echoes.json", dict(Lambda=lam))
        for k, v in enumerate(rng.chisquare(4, 60)):
            sc._dump(wd / "background" / f"inj_{k:03d}.json", dict(Lambda=float(v)))
    res = em.run_combine(tmp_path, ["GWA", "GWB", "GWC"])              # GWC: not run, left out
    assert res["events"] == ["GWA", "GWB"] and res["Lambda"] == pytest.approx(12.0)
    saved = sc.read_json(tmp_path / "combined.json")
    assert saved["p_value"] == pytest.approx(res["p_value"]) and "background_sums" not in saved
    assert em.event_result(tmp_path / "GWC") is None
    assert em.run_combine(tmp_path, ["GWC"]) is None


def test_cli_options():
    from gwtc_analysis.cli import build_parser

    a = build_parser().parse_args(["echoes"])
    assert a.event == ["GW250114"] and a.stages == ["prepare", "fit", "background", "combine", "report"]
    a = build_parser().parse_args(["echoes", "--event", "GW150914_095045", "GW250114", "--stages", "combine", "report"])
    assert a.event == ["GW150914_095045", "GW250114"]
    with pytest.raises(ValueError, match="single --event"):
        em.run_echoes(events=["A", "B"], pe_file="x.h5", stages=[])


def _workdir(tmp_path, duration=8.0, fs=2048.0):
    """A work directory without noise: flat noise spectra, empty strain, samples around a 36 + 31 Msun binary."""
    from gwtc_analysis import scalar_cloud as sc

    t0 = 1126259456.0
    truth = dict(chirp_mass=29.0, mass_ratio=0.86, a_1=0.3, a_2=0.2, tilt_1=0.4, tilt_2=0.6, phi_12=1.0, phi_jl=0.5,
                 theta_jn=2.6, luminosity_distance=450.0, phase=1.3, psi=0.8, geocent_time=t0 + 5.0, ra=1.9, dec=-1.2)
    rng = np.random.default_rng(0)
    np.savez(tmp_path / "catalog_samples.npz",
             **{k: v * (1 + 1e-3 * np.r_[0.0, rng.normal(size=59)]) for k, v in truth.items()})
    f = np.arange(0, fs / 2 + 1e-9, 1 / duration)
    for det in ("H1", "L1"):
        np.savetxt(tmp_path / f"psd_{det}.txt", np.column_stack([f, np.full_like(f, 1e-46)]))
        np.save(tmp_path / f"strain_{det}.npy", np.column_stack([t0 + np.arange(int(duration * fs)) / fs,
                                                                np.zeros(int(duration * fs))]))
    delay = float(ec.echo_delay(63.0, 0.68))
    sc._dump(tmp_path / "event.json", dict(
        event="TEST", label="C01:IMRPhenomXPHM", duration=duration, pe_duration=duration, segment_start=t0, f_low=20.0,
        f_ref=20.0, f_high=896.0, detectors=["H1", "L1"], sampling_frequency=fs,
        delay=dict(median=delay, low=delay - 0.004, high=delay + 0.004, credible=0.9)))
    return dict(truth, rhobar_phi=0.0, alpha_phi=0.1), delay


def test_analysis_recovers_injected_echoes(tmp_path):
    """A signal and its echoes in data without noise: no echoes, no deviance; with echoes, their parameters and
    their optimal SNR; the first echo comes a delay after the merger of each detector."""
    pytest.importorskip("bilby")
    pytest.importorskip("lalsimulation")
    p, delay = _workdir(tmp_path)
    an = ec.Analysis(tmp_path)
    assert an.ifos[0].maximum_frequency == 896.0
    an.inject(p, 0.0)
    tm = an.merger_times(p)
    assert all(abs(t - p["geocent_time"]) < 0.03 for t in tm.values()) and tm["H1"] != tm["L1"]
    assert an.echo_search(p)["Lambda"] < 1e-6
    n = an.n_echoes(an._signal(p), delay + 0.004)
    assert n == int((8.0 - 0.5 - (max(tm.values()) - an.start_time)) / (delay + 0.004) - 1.01) + 1
    e = dict(amplitude=0.2, delay=delay + 0.001, t_echo=1.005 * (delay + 0.001), t0=-0.05 * delay, gamma=0.6,
             n_echoes=n)
    h = an.echoes(p, e)
    snr2 = sum(4 / 8.0 * np.sum(np.abs(h[i.name][an._mask(i)]) ** 2) / 1e-46 for i in an.ifos)
    an.inject_echoes(p, e)
    r = an.echo_search(p, keep_profile=True)
    assert r["Lambda"] == pytest.approx(snr2, rel=0.01) and r["snr"] == pytest.approx(np.sqrt(snr2), rel=0.01)
    assert r["delay"] == pytest.approx(e["delay"], abs=1.5 * ec.DELAY_STEP)
    assert r["t_echo_ratio"] == pytest.approx(1.005, abs=5e-4)
    assert r["gamma"] == pytest.approx(0.6) and r["t0_ratio"] == pytest.approx(-0.05)
    assert r["amplitude"] == pytest.approx(0.2, rel=0.02) and r["n_echoes"] == n
    assert np.max(r["profile"]["deviance"]) == pytest.approx(r["Lambda"])
    # the first echo in the time domain: the largest sample of the echo train, a delay after the merger
    fs = an.s["sampling_frequency"]
    x = np.fft.irfft(h["H1"], n=len(an.ifos[0].time_array)) * fs
    t_peak = an.ifos[0].time_array[np.argmax(np.abs(x))]
    assert t_peak - tm["H1"] == pytest.approx(e["t_echo"], abs=0.01)


def test_lvk_residual_table(tmp_path):
    """The residual-test tables are read in the archive; an event is found by its name or as the only one of its
    day."""
    import io
    import tarfile

    files = {"RES/gwtc1_residuals.txt": "Event p-value SNR90 FF90 SNR_GR N\nGW150914 0.47 6.13 0.97 24.00 193\n",
             "RES/gwtc5_residuals.txt": "# Event p-value SNR90 FF90 SNR_GR N\nGW250114_082203 0.22 7.40 0.99551 "
                                        "77.85 199\nGW240615_113620 0.5 6.0 0.9 12.0 200\n"
                                        "GW240615_160735 0.6 6.1 0.9 13.0 200\n",
             "RES/README.md": "Event p-value SNR90 FF90 SNR_GR N\n"}
    tgz = tmp_path / "RES.tar.gz"
    with tarfile.open(tgz, "w:gz") as tar:
        for name, text in files.items():
            info = tarfile.TarInfo(name)
            info.size = len(text.encode())
            tar.addfile(info, io.BytesIO(text.encode()))
    table = em.read_residuals(tgz)
    assert len(table) == 4 and table["GW150914"] == dict(p_value=0.47, snr90=6.13, ff90=0.97, snr_gr=24.0, n=193)
    assert em.residual_entry(table, "GW150914_095045")["p_value"] == 0.47
    assert em.residual_entry(table, "GW250114")["n"] == 199
    assert em.residual_entry(table, "GW240615_160735")["snr_gr"] == 13.0
    assert em.residual_entry(table, "GW240615") is None                 # two events that day: no guess
    assert em.residual_entry(table, "GW190521_030229") is None
