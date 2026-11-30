"""Gravitational-wave echoes after the ringdown (``echoes`` mode): the template of Abedi, Dykaar & Afshordi
(arXiv:1612.00266, "ADA" below) added to the best fit of a binary black hole.

If the horizon is replaced by a partly reflecting structure about a Planck length outside it, the waves that fall
towards it after the merger come back out, attenuated copies of the end of the signal at regular intervals. The
interval is twice the light travel time (in the tortoise coordinate) between that structure and the angular-momentum
barrier (ADA Eq. 2):

    Delta t_echo = 2 int_{r+ + Delta r}^{r_max} (r^2 + a^2 M^2) / (r^2 - 2 M r + a^2 M^2) dr,

with r+- = M (1 +- sqrt(1 - a^2)), r_max the peak of the barrier of the (l, m) = (2, 2) mode (the root below 3 M of
ADA Eq. 3) and Delta r = sqrt(1 - a^2) l_p^2 / [4 M (1 + sqrt(1 - a^2))] the coordinate distance of a structure one
Planck length l_p from the horizon on the polar axis (ADA Eq. 5). To leading order Delta t_echo = 8 M ln(M / l_p):
0.29 s for a remnant of 68 solar masses (detector frame) and spin 0.68. M is the detector-frame (redshifted) mass.

The template (ADA Eqs. 7-9) repeats the end of the fitted waveform h(t), cut smoothly before the merger,

    h_T(t) = Theta(t) h(t),   Theta(t) = 1/2 {1 + tanh[omega(t) (t - t_merger - t_0) / 2]},
    h_E(t) = A sum_{n >= 0} (-1)^(n+1) gamma^n h_T(t - t_echo - n Delta t_echo),

omega(t) the angular frequency of the waveform and t_merger the time of its peak. Five parameters: the interval
Delta t_echo, the time t_echo of the first echo after the merger, the cut t_0, the damping gamma per echo and the
amplitude A; the sign changes at each reflection.

The statistic is the deviance D = 2 (ln L_echoes - ln L_no echoes), the binary kept at its best fit without echoes.
The template is linear in A, so that the best A is analytic: with r = d - h the residual of the fit and e the
template for A = 1, D = max(<r, e>, 0)^2 / <e, e>, maximised over the other four parameters (A >= 0: the sign of
the echoes is the model's). <r, e> is a comb of samples of the matched filter of h_T on the residual, and <e, e> a
sum of samples of the autocorrelation of h_T: the search over the grid of parameters takes seconds.
"""
from __future__ import annotations

import numpy as np

from . import scalar_cloud as sc

G_SI, C_SI, MSUN_SI = sc.G_SI, sc.C_SI, sc.MSUN_SI
PLANCK_LENGTH = 1.616255e-35       # m
MU_22 = 0.8                        # m / (l + 1/2) of the (2, 2) mode (ADA Eq. 3)

# the search (ADA Sec. III): t_echo / Delta t_echo, t_0 / (median predicted Delta t_echo), gamma
X_GRID = np.linspace(0.99, 1.01, 61)
T0_GRID = np.linspace(-0.1, 0.0, 11)
GAMMA_GRID = np.linspace(0.1, 0.9, 17)
DELAY_STEP = 2e-5                  # s: step of the grid of Delta t_echo
UPSAMPLE = 16                      # the matched filter is sampled UPSAMPLE times finer than the strain
N_ECHO_MAX = 40
END_MARGIN = 0.5                   # s: the echoes stop this long before the end of the segment
NO_ECHO_MAXFEV = 2500


def _log(msg: str) -> None:
    print(f"[echoes] {msg}", flush=True)


# ---------------------------------------------------------------------------
# the delay between echoes
# ---------------------------------------------------------------------------
def barrier_radius(a: float, mu: float = MU_22) -> float:
    """r_max / M: the peak of the angular-momentum barrier, the real root of ADA Eq. (3) between the horizon and
    3 M (3 M without spin)."""
    m = 1 - mu ** 2
    p = np.array([2.0, -12.0, 18.0 + 4 * m * a ** 2, -8 * a ** 2, -12 * m * a ** 2 + m * (2 - mu ** 2) * a ** 4,
                  2 * m * (2 + mu ** 2) * a ** 4, m * (2 - mu ** 2) * a ** 4])
    r = np.roots(p)
    r = r[np.abs(r.imag) < 1e-7].real
    r = r[(r > 1 + np.sqrt(1 - a ** 2)) & (r <= 3 + 1e-7)]
    if not len(r):
        raise ValueError(f"no barrier radius for a spin of {a}")
    return float(r.max())


_BARRIER = None


def echo_delay(final_mass, final_spin):
    """Delta t_echo (s) of ADA Eq. (2) for a remnant of detector-frame mass `final_mass` (solar masses) and
    dimensionless spin `final_spin` (scalars or arrays)."""
    global _BARRIER
    if _BARRIER is None:
        grid = np.linspace(0.0, 0.998, 500)
        _BARRIER = (grid, np.array([barrier_radius(x) for x in grid]))
    m = np.asarray(final_mass, float) * G_SI * MSUN_SI / C_SI ** 2          # metres
    a = np.clip(np.abs(np.asarray(final_spin, float)), 0.0, 0.998)
    s = np.sqrt(1 - a ** 2)
    rp, rm = 1 + s, 1 - s
    dr = s * (PLANCK_LENGTH / m) ** 2 / (4 * (1 + s))
    rx = np.interp(a, *_BARRIER)
    t = (2 * rx - 2 * rp - 2 * dr + 2 * (rp ** 2 + a ** 2) / (rp - rm) * np.log((rx - rp) / dr)
         - 2 * (rm ** 2 + a ** 2) / (rp - rm) * np.log((rx - rm) / (rp - rm + dr)))
    return t * m / C_SI


# ---------------------------------------------------------------------------
# the template and the statistic (plain arrays)
# ---------------------------------------------------------------------------
def truncation(tau: np.ndarray, omega: np.ndarray, t0: float) -> np.ndarray:
    """Theta of ADA Eq. (7): tau the time from the merger, omega the angular frequency of the waveform."""
    return 0.5 * (1 + np.tanh(0.5 * omega * (tau - t0)))


def frequency_of_time(plus: np.ndarray, cross: np.ndarray, fs: float, f_low: float) -> tuple:
    """(tau, omega, tau_peak) of the time-domain polarizations (cyclic, the merger near the first sample): tau the
    time from the peak of |h+ - i hx| over one period centred on it, omega(tau) the angular frequency (the phase
    derivative, smoothed over 3 ms; after the peak it never decreases, so that it stays at the ringdown frequency
    once the signal has faded into the ripple left by the low-frequency cut of the waveform; never below that of
    f_low), tau_peak the time of the peak from the first sample."""
    from scipy.ndimage import median_filter

    h = np.asarray(plus) - 1j * np.asarray(cross)
    n = len(h)
    k0 = int(np.argmax(np.abs(h)))
    h = np.roll(h, n // 2 - k0)                       # the peak at the centre
    tau = (np.arange(n) - n // 2) / fs
    omega = np.abs(np.gradient(np.unwrap(np.angle(h)))) * fs
    omega = median_filter(omega, size=max(3, int(0.003 * fs) | 1), mode="nearest")
    omega[n // 2:] = np.maximum.accumulate(omega[n // 2:])
    omega = np.maximum(omega, 2 * np.pi * f_low)
    return tau, omega, (k0 if k0 < n // 2 else k0 - n) / fs


def echo_weights(gammas: np.ndarray, n_echo: int) -> np.ndarray:
    """(-1)^(n+1) gamma^n for each gamma (rows) and echo n < n_echo (columns)."""
    n = np.arange(n_echo)
    return (-1.0) ** (n + 1) * np.asarray(gammas, float)[:, None] ** n


def comb_search(z: np.ndarray, c: np.ndarray, step: float, delays: np.ndarray, n_echo: int,
                x_grid: np.ndarray = X_GRID, gammas: np.ndarray = GAMMA_GRID) -> dict:
    """The best echo comb for one truncated template: `z` its matched filter on the residual, z[k] = <r, h_T
    delayed by k step>, and `c` its autocorrelation, c[k] = <h_T, h_T delayed by k step> (k >= 0).

    For each interval of `delays`, first echo at x times the interval and damping gamma, the template of unit
    amplitude e has <r, e> = sum_n w_n z(t_echo + n Delta t) and <e, e> = sum_{n, m} w_n w_m c(|n - m| Delta t),
    w_n = (-1)^(n+1) gamma^n. Returns the maximum of rho = <r, e> / sqrt(<e, e>) (dict: rho, amplitude, delay, x,
    gamma) and its profile over the delays ("profile": the maximum of rho at each delay)."""
    delays = np.asarray(delays, float)
    w = echo_weights(gammas, n_echo)                                   # (gamma, n)
    n = np.arange(n_echo)
    grid = np.arange(len(z))

    def at(series, t):                                                 # linear interpolation at the times t
        return np.interp(np.asarray(t) / step, grid[:len(series)], series)

    # <e, e>: (gamma, delay)
    ck = at(c, n[:, None] * delays[None, :])                           # (k, delay)
    wk = np.array([[np.sum(g[:n_echo - k] * g[k:]) * (1 if k == 0 else 2) for k in n] for g in w])
    den = wk @ ck
    best = dict(rho=-np.inf)
    profile = np.full(len(delays), -np.inf)
    for x in x_grid:                                                   # <r, e>: (gamma, delay) at this x
        num = w @ at(z, (x + n[:, None]) * delays[None, :])
        rho = num / np.sqrt(den)
        profile = np.maximum(profile, rho.max(axis=0))
        g, d = np.unravel_index(int(np.argmax(rho)), rho.shape)
        if rho[g, d] > best["rho"]:
            best = dict(rho=float(rho[g, d]), amplitude=float(num[g, d] / den[g, d]), delay=float(delays[d]),
                        x=float(x), gamma=float(gammas[g]))
    best["profile"] = profile
    return best


def echo_spectrum(h_t: np.ndarray, f: np.ndarray, amplitude: float, delay: float, t_echo: float, gamma: float,
                  n_echo: int) -> np.ndarray:
    """The echoes h_E(f) of ADA Eq. (9) from the frequency-domain truncated template h_T(f)."""
    n = np.arange(n_echo)
    w = echo_weights([gamma], n_echo)[0]
    return amplitude * h_t * (w[:, None] * np.exp(-2j * np.pi * f[None, :] * (t_echo + n[:, None] * delay))).sum(0)


# ---------------------------------------------------------------------------
# data
# ---------------------------------------------------------------------------
GW250114_RECORD = "16877102"
GW250114_FILE = "posterior_samples_PhenomXPHM.h5"


def event_pe_file(event: str) -> str:
    """The PE file of the event: its GWTC release on Zenodo, or the IMRPhenomXPHM samples of the GW250114 release
    (Zenodo 16877102, not in a GWTC catalog yet)."""
    from pathlib import Path

    if event.upper().startswith("GW250114"):
        from . import mirror
        from .data_repo import zenodo_cache_dir
        from .parameters_estimation import _download_http_with_progress

        url = f"https://zenodo.org/records/{GW250114_RECORD}/files/{GW250114_FILE}"
        out = zenodo_cache_dir() / f"zenodo_{GW250114_RECORD}_area_law" / "data" / GW250114_FILE
        if out.exists():
            mirror.cached(url)
        else:
            out.parent.mkdir(parents=True, exist_ok=True)
            _log(f"downloading {GW250114_FILE} (27 MB) from Zenodo {GW250114_RECORD}")
            mirror.fetch_to(url + "?download=1", out,
                            lambda u, p: _download_http_with_progress(u, p, desc=GW250114_FILE), log=_log)
        return str(out)
    from . import hubble_constant as hc
    from .counterpart import _event_pe_file

    return str(_event_pe_file(event, hc.default_pe_cache()))


def pe_label(pe_file: str, label: str | None = None) -> str:
    """The analysis of the PE file to read: `label`, or its IMRPhenomXPHM one (the waveform of the fits)."""
    import h5py

    with h5py.File(pe_file, "r") as h:
        labels = [k for k in h if isinstance(h[k], h5py.Group) and "posterior_samples" in h[k]]
    if label is not None:
        if label not in labels:
            raise ValueError(f"{label} not in {pe_file}: {labels}")
        return label
    xphm = [k for k in labels if "IMRPhenomXPHM" in k]
    if not xphm:
        raise ValueError(f"no IMRPhenomXPHM analysis in {pe_file} ({labels}): give one with --pe-label")
    return sorted(xphm, key=lambda k: (k != "C01:IMRPhenomXPHM", "SpinTaylor" not in k, k))[0]


def remnant_samples(pe_file: str, label: str) -> tuple[np.ndarray, np.ndarray]:
    """(detector-frame final mass in solar masses, final spin) of the posterior samples of `label`."""
    import h5py

    with h5py.File(pe_file, "r") as h:
        ps = h[label]["posterior_samples"][()]
    names = ps.dtype.names
    if "final_spin" not in names:
        raise ValueError(f"{label} of {pe_file} has no final_spin samples")
    if "final_mass" in names:
        mass = np.asarray(ps["final_mass"], float)
    elif "final_mass_source" in names and "redshift" in names:
        mass = np.asarray(ps["final_mass_source"], float) * (1 + np.asarray(ps["redshift"], float))
    else:
        raise ValueError(f"{label} of {pe_file} has no final_mass samples")
    return mass, np.asarray(ps["final_spin"], float)


def prepare(event: str, workdir, pe_file: str | None = None, label: str | None = None, duration: float = 16.0,
            sampling_frequency: float = 2048.0, n_background: int = 100, delay_credible: float = 0.9) -> dict:
    """The work directory of one event: settings, noise spectra and top samples of the PE file (as scalar_cloud),
    the delay between echoes predicted by its remnant samples (median and the central `delay_credible` interval:
    the range searched), and the GWOSC strain of the event and of the off-source segments. The segments start with
    the PE one and last `duration` s, for the echoes to fit after the merger."""
    import json
    from pathlib import Path

    import h5py

    wd = Path(workdir)
    pe_file = pe_file or event_pe_file(event)
    label = pe_label(pe_file, label)
    s = sc.extract_pe(pe_file, label, wd)
    if duration < s["duration"]:
        raise ValueError(f"--duration {duration:g} s is shorter than the PE segment ({s['duration']:g} s)")
    mass, spin = remnant_samples(pe_file, label)
    delays = echo_delay(mass, spin)
    q = 50 * (1 - delay_credible)
    lo, mid, hi = np.percentile(delays, [q, 50, 100 - q])
    with h5py.File(pe_file, "r") as h:
        md = h[label]["meta_data/meta_data"]
        f_high = float(sc._read_scalar(md["f_final"])) if "f_final" in md else None
    s.update(event=event, pe_duration=s["duration"], duration=float(duration), f_high=f_high,
             final_mass=float(np.median(mass)), final_spin=float(np.median(spin)),
             final_mass_90=[float(v) for v in np.percentile(mass, [5, 95])],
             final_spin_90=[float(v) for v in np.percentile(spin, [5, 95])],
             delay=dict(median=float(mid), low=float(lo), high=float(hi), credible=float(delay_credible)))
    (wd / "event.json").write_text(json.dumps(s, indent=1))
    _log(f"{event}: remnant {s['final_mass']:.1f} Msun (detector frame), spin {s['final_spin']:.2f}; "
         f"echoes every {mid:.4f} s ({100 * delay_credible:.0f}%: {lo:.4f}-{hi:.4f})")
    sc.fetch_strain(wd, n_offsource=n_background, sampling_frequency=sampling_frequency)
    return sc.read_json(wd / "event.json")


# ---------------------------------------------------------------------------
# the analysis of one segment
# ---------------------------------------------------------------------------
class Analysis(sc.Analysis):
    """The likelihood of one segment (scalar_cloud's, without a cloud: IMRPhenomXPHM), the fit without echoes and
    the echo search on its residual."""

    def __init__(self, workdir, segment: str | None = None):
        super().__init__(workdir, segment)
        if self.s.get("f_high"):
            for ifo in self.ifos:
                ifo.maximum_frequency = min(ifo.maximum_frequency, self.s["f_high"])

    def fit_no_echo(self, starts: list[dict]) -> dict:
        """The best fit of the binary alone, from each of `starts` (Nelder-Mead, then once more from its end)."""
        best = None
        for st in starts:
            p, l = self.fit(dict(st, rhobar_phi=0.0, alpha_phi=0.1), maxfev=NO_ECHO_MAXFEV)
            p, l = self.fit(p, maxfev=NO_ECHO_MAXFEV, step=0.1)
            _log(f"fit without echoes from q = {st['mass_ratio']:.2f}: ln L = {l:.2f}")
            if best is None or l > best[1]:
                best = (p, l)
        return dict(params=best[0], log_likelihood_ratio=best[1])

    # -- the echo template of a fit -------------------------------------------------------------------------------
    def _mask(self, ifo) -> np.ndarray:
        psd = ifo.power_spectral_density_array
        return ifo.frequency_mask & np.isfinite(psd) & (psd > 0)

    def merger_times(self, p: dict) -> dict:
        """{detector: time of the waveform's peak at the detector}."""
        return {k: v["t_merger"] for k, v in self._signal(p).items()}

    def _signal(self, p: dict) -> dict:
        """Per detector: the response h(f), its time series, the time from the merger and omega of each sample."""
        fs = self.s["sampling_frequency"]
        pol = self.waveform_generator.frequency_domain_strain(dict(p))
        n = len(self.ifos[0].time_array)
        tau, omega, tau_peak = frequency_of_time(np.fft.irfft(pol["plus"], n=n), np.fft.irfft(pol["cross"], n=n), fs,
                                                 self.s["f_low"])
        out = {}
        for ifo in self.ifos:
            h = ifo.get_detector_response(pol, p)
            t_merger = p["geocent_time"] + tau_peak + ifo.time_delay_from_geocenter(p["ra"], p["dec"],
                                                                                    p["geocent_time"])
            t = ifo.time_array - t_merger
            out[ifo.name] = dict(h=h, h_t=np.fft.irfft(h, n=n) * fs, tau=t, t_merger=float(t_merger),
                                 omega=np.interp(t, tau, omega, left=omega[0], right=omega[-1]))
        return out

    def truncated(self, signal: dict, t0: float) -> dict:
        """{detector: h_T(f)} for the cut t0 (s from the merger)."""
        fs = self.s["sampling_frequency"]
        return {k: np.fft.rfft(truncation(v["tau"], v["omega"], t0) * v["h_t"]) / fs for k, v in signal.items()}

    def n_echoes(self, signal: dict, delay_high: float) -> int:
        """The echoes that end before the last END_MARGIN s of the segment, for the longest interval searched."""
        t_end = self.start_time + self.s["duration"] - END_MARGIN
        room = t_end - max(v["t_merger"] for v in signal.values())
        return int(np.clip(np.floor(room / delay_high - X_GRID[-1]) + 1, 1, N_ECHO_MAX))

    def matched_filter(self, signal: dict, t0: float, need: int) -> tuple[np.ndarray, np.ndarray]:
        """(z, c) of the template cut at t0, summed over the detectors: z[k] = <residual, h_T delayed by k steps>
        and c[k] = <h_T, h_T delayed by k steps>, a step being 1 / (UPSAMPLE x sampling frequency), k < need."""
        dur = self.s["duration"]
        nu = len(self.ifos[0].time_array) * UPSAMPLE
        z, c = np.zeros(need), np.zeros(need)
        for ifo, h_t in zip(self.ifos, self.truncated(signal, t0).values()):
            k = self._mask(ifo)
            psd = ifo.power_spectral_density_array
            res = ifo.frequency_domain_strain - signal[ifo.name]["h"]
            x = np.zeros(len(h_t), complex)
            x[k] = res[k] * np.conj(h_t[k]) / psd[k]
            z += (2.0 * nu / dur) * np.fft.irfft(x, n=nu)[:need]
            x[k] = np.abs(h_t[k]) ** 2 / psd[k]
            c += (2.0 * nu / dur) * np.fft.irfft(x, n=nu)[:need]
        return z, c

    def echo_search(self, p: dict, delay_range: tuple[float, float] | None = None, keep_profile: bool = False) -> dict:
        """The deviance of the echo template added to the fit `p`, maximised over the interval (in `delay_range`,
        default the range of the event), the first echo, the cut and the damping; the best parameters."""
        d = self.s["delay"]
        lo, hi = delay_range or (d["low"], d["high"])
        delays = np.arange(lo, hi + 0.5 * DELAY_STEP, DELAY_STEP)
        step = 1.0 / (self.s["sampling_frequency"] * UPSAMPLE)
        signal = self._signal(p)
        n_echo = self.n_echoes(signal, hi)
        need = int((X_GRID[-1] + n_echo) * hi / step) + 2            # samples of the matched filter that are read
        best, profile = None, None
        for t0r in T0_GRID:
            z, c = self.matched_filter(signal, t0r * d["median"], need)
            r = comb_search(z, c, step, delays, n_echo)
            profile = r["profile"] if profile is None else np.maximum(profile, r["profile"])
            if best is None or r["rho"] > best["rho"]:
                best = dict(r, t0_ratio=float(t0r), t0=float(t0r * d["median"]))
        best.pop("profile")
        rho = max(best["rho"], 0.0)
        out = dict(Lambda=rho ** 2, snr=rho, amplitude=max(best["amplitude"], 0.0), delay=best["delay"],
                   t_echo_ratio=best["x"], t_echo=best["x"] * best["delay"], t0_ratio=best["t0_ratio"],
                   t0=best["t0"], gamma=best["gamma"], n_echoes=n_echo, delay_range=[float(lo), float(hi)],
                   signed_snr=best["rho"])
        if keep_profile:
            out["profile"] = dict(delay=delays.tolist(), deviance=(np.maximum(profile, 0) ** 2).tolist())
        return out

    def echoes(self, p: dict, e: dict) -> dict:
        """{detector: h_E(f)} of the echo parameters `e` (amplitude, delay, t_echo, t0, gamma, n_echoes) on the
        fit `p`."""
        f = self.ifos[0].frequency_array
        h_t = self.truncated(self._signal(p), e["t0"])
        return {k: echo_spectrum(v, f, e["amplitude"], e["delay"], e["t_echo"], e["gamma"], e["n_echoes"])
                for k, v in h_t.items()}

    def inject_echoes(self, p: dict, e: dict) -> None:
        """Add the echoes `e` of the signal `p` to the strain."""
        for ifo, h in zip(self.ifos, self.echoes(p, e).values()):
            ifo.strain_data.frequency_domain_strain = ifo.frequency_domain_strain + np.where(self._mask(ifo), h, 0)

    def statistic(self, starts: list[dict], keep_profile: bool = False) -> dict:
        """The whole procedure on the segment: the fit without echoes, then the echo search on its residual."""
        fit = self.fit_no_echo(starts)
        res = self.echo_search(fit["params"], keep_profile=keep_profile)
        res.update(no_echo=fit, log_likelihood_ratio=fit["log_likelihood_ratio"] + 0.5 * res["Lambda"])
        return res


def run_fit(workdir) -> dict:
    """The event: <workdir>/no_echo.json and echoes.json."""
    from pathlib import Path

    wd = Path(workdir)
    an = Analysis(wd)
    res = an.statistic(an.catalog_starts(), keep_profile=True)
    res["merger_times"] = an.merger_times(res["no_echo"]["params"])
    sc._dump(wd / "no_echo.json", res["no_echo"])
    sc._dump(wd / "echoes.json", res)
    _log(f"{an.s.get('event', '')}: deviance D = {res['Lambda']:.2f} (echoes every {res['delay']:.4f} s, "
         f"gamma {res['gamma']:.2f}, A {res['amplitude']:.3f}, {res['n_echoes']} echoes)")
    return res


def run_background(workdir, k: int) -> dict:
    """Off-source segment k: the fit without echoes of the event injected at the same place in the segment, and the
    same procedure on it. <workdir>/background/inj_<k>.json."""
    from pathlib import Path

    wd = Path(workdir)
    name = f"{k:03d}"
    starts = sc.read_json(wd / "offsource" / "starts.json")
    an = Analysis(wd, segment=name)
    inj = dict(sc.read_json(wd / "no_echo.json")["params"], rhobar_phi=0.0)
    shift = starts[k] - an.s["segment_start"]
    an.inject(inj, shift)
    res = an.statistic([dict(inj, geocent_time=inj["geocent_time"] + shift)])
    res.update(segment=name, segment_start=starts[k])
    sc._dump(wd / "background" / f"inj_{name}.json", res)
    _log(f"background {name}: deviance D = {res['Lambda']:.2f}")
    return res
