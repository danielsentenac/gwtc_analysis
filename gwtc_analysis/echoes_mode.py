"""``echoes`` mode: are there echoes after the ringdown of a binary black hole?

The template, the delay between echoes and the search are in ``echoes.py`` (Abedi, Dykaar & Afshordi,
arXiv:1612.00266). This module runs the stages, one work directory per event under the work directory of the
mode, and writes the report:

- **prepare**: the settings, noise spectra and best samples of the PE file, the delay predicted by its remnant
  mass and spin, the GWOSC strain of the event and of off-source segments around it;
- **fit**: the best fit of the binary without echoes, then the echo template added to it: the deviance
  D = 2 (ln L_echoes - ln L_no echoes);
- **background**: the fit without echoes injected into the off-source segments and the same procedure on each: the
  distribution of D without echoes, hence the p-value of the event's D;
- **combine**: the events together: the sum of their D against the sums of their backgrounds, and Fisher's
  combination of their p-values;
- **report**.

The deviance is stored under the key "Lambda" in the result files, as in scalar_cloud.
"""
from __future__ import annotations

from pathlib import Path
from typing import Optional

import numpy as np

from . import echoes as ec
from . import scalar_cloud as sc
from .scalar_cloud_mode import INK, INK2, _pool_map, _style, background_p_value

STAGES = ("prepare", "fit", "background", "combine", "report")
COLORS = dict(event="#d1495b", background="#2a78d6", filter="#57606a", predicted="#7a5195")
N_COMBINE_DRAWS = 400_000


def _log(msg: str) -> None:
    print(f"[echoes] {msg}", flush=True)


def _fit_worker(wd):
    ec.run_fit(wd)
    return wd


def _background_worker(args):
    wd, k = args
    ec.run_background(wd, k)
    return k


# ---------------------------------------------------------------------------
# the LVK residual test, for comparison
# ---------------------------------------------------------------------------
RESIDUALS_URL = "https://dcc.ligo.org/public/0208/P2600410/001/RES.tar.gz"
RESIDUALS_REF = "LVK, GWTC-5.0: Tests of General Relativity (LIGO-P2500781), data release LIGO-P2600410"


def read_residuals(tgz) -> dict:
    """{event: dict(p_value, snr90, ff90, snr_gr, n)} from the residual-test tables of the LVK release (one text
    file per catalog, columns Event p-value SNR90 FF90 SNR_GR N), read in the archive without extracting it."""
    import tarfile

    out = {}
    with tarfile.open(tgz) as tar:
        for m in tar.getmembers():
            if not (m.isfile() and m.name.endswith("_residuals.txt")):
                continue
            for line in tar.extractfile(m).read().decode().splitlines():
                p = line.split()
                if len(p) != 6 or p[0] in ("#", "Event"):
                    continue
                try:
                    out[p[0]] = dict(p_value=float(p[1]), snr90=float(p[2]), ff90=float(p[3]), snr_gr=float(p[4]),
                                     n=int(p[5]))
                except ValueError:
                    continue
    return out


def residual_entry(table: dict, event: str) -> Optional[dict]:
    """The line of `event` in the residual table: its name, or the only event of the table on the same day (the
    tables name GW150914 or GW190412A what the PE releases name GW150914_095045 or GW190412_053044)."""
    if event in table:
        return table[event]
    same_day = [k for k in table if k[:8] == event[:8]]
    return table[same_day[0]] if len(same_day) == 1 else None


def lvk_residuals() -> dict:
    """The residual-test table of the GWTC-5.0 tests of general relativity (89 kB, downloaded once into the
    Zenodo cache); empty when it cannot be downloaded: the report then leaves the comparison out."""
    from . import mirror
    from .data_repo import zenodo_cache_dir
    from .parameters_estimation import _download_http_with_progress

    p = zenodo_cache_dir() / "dcc_P2600410_RES.tar.gz"
    try:
        if p.exists():
            mirror.cached(RESIDUALS_URL)
        else:
            p.parent.mkdir(parents=True, exist_ok=True)
            mirror.fetch_to(RESIDUALS_URL, p, lambda u, d: _download_http_with_progress(u, d, desc=p.name), log=_log)
        return read_residuals(p)
    except Exception as e:                         # no network, a changed release: the report does without
        _log(f"LVK residual-test table not read ({type(e).__name__}: {e}): comparison left out")
        return {}


# ---------------------------------------------------------------------------
# combination of the events
# ---------------------------------------------------------------------------
def event_result(wd: Path) -> Optional[dict]:
    """The deviance of an event, its background and p-value, from its work directory (None before the fit)."""
    wd = Path(wd)
    if not (wd / "echoes.json").exists():
        return None
    res = sc.read_json(wd / "echoes.json")
    out = dict(event=sc.read_json(wd / "event.json").get("event", wd.name), Lambda=float(res["Lambda"]))
    bkg = sorted((wd / "background").glob("inj_*.json")) if (wd / "background").is_dir() else []
    if bkg:
        lams = np.array([sc.read_json(f)["Lambda"] for f in bkg])
        pv, k = background_p_value(lams, out["Lambda"])
        out.update(background=lams, p_value=pv, background_above=k)
    return out


def combine(deviances: list[float], backgrounds: list[np.ndarray], n_draws: int = N_COMBINE_DRAWS,
            seed: int = 0) -> dict:
    """The events together, each with its own echo parameters (the sum of the squared SNRs of Abedi et al., their
    Eq. 10): the total deviance against sums of one background value drawn for each event, and Fisher's
    combination of the single-event p-values. The p-value of the sum is not given below what the backgrounds can
    resolve, the product of 1 / (n + 1) over the events; for a single event it is the event's own."""
    from scipy.stats import chi2

    total = float(np.sum(deviances))
    singles = [background_p_value(np.asarray(b, float), d)[0] for d, b in zip(deviances, backgrounds)]
    rng = np.random.default_rng(seed)
    sums = np.zeros(n_draws)
    for b in backgrounds:
        sums += rng.choice(np.asarray(b, float), n_draws)
    k = int(np.sum(sums >= total))
    floor = float(np.prod([1.0 / (len(b) + 1) for b in backgrounds]))
    fisher = float(-2 * np.sum(np.log(singles)))
    p = max((k + 1) / (n_draws + 1), floor) if len(deviances) > 1 else singles[0]
    return dict(n_events=len(deviances), Lambda=total, p_value=p,
                p_value_floor=floor, p_values=singles, fisher_statistic=fisher,
                fisher_p_value=float(chi2.sf(fisher, 2 * len(singles))), background_sums=sums)


def run_combine(wd: Path, events: list[str]) -> Optional[dict]:
    """Combine the events that have a deviance and a background; <workdir>/combined.json."""
    ready = [r for r in (event_result(wd / e) for e in events) if r and "background" in r]
    if not ready:
        _log("combine: no event has both a fit and a background yet")
        return None
    res = combine([r["Lambda"] for r in ready], [r["background"] for r in ready])
    res["events"] = [r["event"] for r in ready]
    sc._dump(wd / "combined.json", {k: v for k, v in res.items() if k != "background_sums"})
    _log(f"combined ({len(ready)} event(s)): total deviance {res['Lambda']:.2f}, p = {res['p_value']:.3g} "
         f"(Fisher: {res['fisher_p_value']:.3g})")
    return res


# ---------------------------------------------------------------------------
# figures
# ---------------------------------------------------------------------------
def plot_search(an, fit: dict, res: dict, out_png: Path) -> Path:
    """Top: the matched filter of the truncated template on the residual of the fit, against the time after the
    merger, with the times of the best echoes (the comb adds the filter at these times with alternating signs and
    weights gamma^n). Bottom: the deviance maximised over the other parameters against the delay between echoes,
    over the range searched."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    signal = an._signal(fit["params"])
    step = 1.0 / (an.s["sampling_frequency"] * ec.UPSAMPLE)
    span = (res["n_echoes"] + 1.5) * res["delay"]
    z, c = an.matched_filter(signal, res["t0"], int(span / step) + 2)
    t = np.arange(len(z)) * step
    fig, axes = plt.subplots(2, 1, figsize=(10, 6.2), gridspec_kw=dict(height_ratios=[1.25, 1.0]))
    ax = axes[0]
    ax.plot(t, z / np.sqrt(c[0]), color=COLORS["filter"], lw=0.5)
    n = np.arange(res["n_echoes"])
    te = res["t_echo"] + n * res["delay"]
    zn = np.interp(te, t, z) / np.sqrt(c[0])
    for sign, marker, label in ((-1, "v", "even echoes (n = 0, 2, …): expected negative"),
                                (1, "^", "odd echoes: expected positive")):
        k = (-1.0) ** (n + 1) == sign
        ax.plot(te[k], zn[k], marker, color=COLORS["event"], ms=5, ls="none", label=label)
    ax.axhline(0, color=INK2, lw=0.6)
    ax.set_xlim(0, span)
    _style(ax)
    ax.set_xlabel("time after the merger (s)", color=INK2, fontsize=9)
    ax.set_ylabel("matched filter of the\ntruncated template (SNR)", color=INK2, fontsize=9)
    ax.set_title(f"Residual of the fit without echoes, filtered with the end of the fitted signal; markers: the best "
                 f"comb (Δt = {res['delay']:.4f} s, γ = {res['gamma']:.2f})", color=INK, fontsize=9, loc="left")
    ax.legend(frameon=False, fontsize=8, labelcolor=INK2, loc="upper right", ncol=2)
    ax = axes[1]
    d = an.s["delay"]
    if "profile" in res:
        ax.plot(res["profile"]["delay"], res["profile"]["deviance"], color=COLORS["background"], lw=1.0)
    ax.axvline(d["median"], color=COLORS["predicted"], lw=1.2, ls="--",
               label=f"predicted from the remnant: {d['median']:.4f} s")
    ax.plot([res["delay"]], [res["Lambda"]], "o", color=COLORS["event"], ms=6,
            label=f"best: Δt = {res['delay']:.4f} s, $\\mathcal{{D}}$ = {res['Lambda']:.2f}")
    ax.set_xlim(d["low"], d["high"])
    ax.set_ylim(bottom=0)
    _style(ax)
    ax.set_xlabel(f"delay between echoes Δt (s): the central {100 * d['credible']:.0f}% of the prediction",
                  color=INK2, fontsize=9)
    ax.set_ylabel("deviance $\\mathcal{D}$, maximised over\nthe other parameters", color=INK2, fontsize=9)
    ax.legend(frameon=False, fontsize=8, labelcolor=INK2)
    fig.tight_layout()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=140)
    plt.close(fig)
    return out_png


def plot_background(lams: np.ndarray, lam_event: float, out_png: Path, label: str, event_label: str,
                    xlabel: str = r"deviance $\mathcal{D}$ = 2 (ln L with echoes − ln L without)") -> Path:
    """A background distribution against the value of the event(s); the x axis stops at 1.15 times the 98th
    percentile (or the event): the values beyond are counted in the legend."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    top = max(float(np.percentile(lams, 98)), lam_event) * 1.15 + 1e-9
    off = int((lams > top).sum())                    # a noise transient in a segment: counted, not drawn
    fig, ax = plt.subplots(figsize=(7.5, 3.4))
    ax.hist(np.minimum(lams, top), bins=np.linspace(0, top, 40), color=COLORS["background"], alpha=0.75,
            label=label + (f" ({off} off scale)" if off else ""))
    ax.axvline(lam_event, color=COLORS["event"], lw=2, label=event_label)
    _style(ax)
    ax.set_xlabel(xlabel, color=INK2, fontsize=9)
    ax.set_ylabel("number", color=INK2, fontsize=9)
    ax.legend(frameon=False, fontsize=8, labelcolor=INK2)
    fig.tight_layout()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=140)
    plt.close(fig)
    return out_png


# ---------------------------------------------------------------------------
# the mode
# ---------------------------------------------------------------------------
def run_echoes(events=("GW250114",), workdir: str | Path = "echoes",
               stages=("prepare", "fit", "background", "combine", "report"), pe_file: Optional[str] = None,
               pe_label: Optional[str] = None, duration: float = 16.0, sampling_frequency: float = 2048.0,
               n_background: int = 100, delay_credible: float = 0.9, jobs: int = 1,
               out_report_html: Optional[str] = "echoes.html", out_summary_tsv: Optional[str] = "echoes.tsv") -> dict:
    """Run the stages of the echoes mode for `events`, each in <workdir>/<event> (see the module docstring)."""
    wd = Path(workdir).expanduser()
    events = [events] if isinstance(events, str) else list(events)
    stages = [s for s in STAGES if s in stages]
    if pe_file and len(events) > 1:
        raise ValueError("--pe-file is the file of one event: give a single --event with it")
    if not 0 < delay_credible < 1:
        raise ValueError("--delay-credible is a probability between 0 and 1")
    if "prepare" in stages:
        for e in events:
            ec.prepare(e, wd / e, pe_file=pe_file, label=pe_label, duration=duration,
                       sampling_frequency=sampling_frequency, n_background=n_background,
                       delay_credible=delay_credible)
    missing = [e for e in events if not (wd / e / "event.json").exists()]
    if missing and len(stages) > ("prepare" in stages):
        raise ValueError(f"no work directory for {', '.join(missing)} in {wd}: run the prepare stage first")
    if "fit" in stages:
        _pool_map(_fit_worker, [str(wd / e) for e in events], min(jobs, len(events)))
    if "background" in stages:
        tasks = []
        for e in events:
            if not (wd / e / "no_echo.json").exists():
                raise ValueError(f"{e}: the background needs the fit stage first")
            n = min(n_background, len(sc.read_json(wd / e / "offsource" / "starts.json")))
            if n < n_background:
                _log(f"{e}: {n} off-source segments in the work directory, fewer than --n-background "
                     f"{n_background}")
            tasks += [(str(wd / e), k) for k in range(n)]
        _pool_map(_background_worker, tasks, jobs)
    result = {}
    if "combine" in stages:
        result["combined"] = run_combine(wd, events)
    if "report" in stages:
        result.update(write_report(wd, events, out_report_html, out_summary_tsv))
    return result


# ---------------------------------------------------------------------------
# report
# ---------------------------------------------------------------------------
def write_report(wd: Path, events: list[str], out_report_html: Optional[str], out_summary_tsv: Optional[str]) -> dict:
    import pandas as pd

    from .report import record_pe_file, write_simple_html_report

    plots = wd / "plots"
    rows, paras, images, result = [], [], [], {}
    residuals = lvk_residuals()
    paras.append(
        "<b>Echoes after the ringdown</b>, with the template of Abedi, Dykaar and Afshordi (arXiv:1612.00266): "
        "copies of the end of the signal, of alternating sign and damped by γ at each one, every Δt after the "
        "merger. Δt is the delay of a reflecting structure one Planck length outside the horizon, computed from the "
        "remnant mass (detector frame) and spin of the PE samples (their Eq. 2). Each event is first fitted without "
        "echoes (IMRPhenomXPHM, 13 binary parameters); the echo template is then added to that fit, its amplitude "
        "A ≥ 0 free, and maximised over Δt (within the range predicted by the PE samples), the time of the first "
        "echo (0.99–1.01 Δt), the cut of the template (0–0.1 Δt before the merger) and γ (0.1–0.9). The deviance "
        "𝒟 = 2 (ln L<sub>echoes</sub> − ln L<sub>no echoes</sub>) is the square of the matched-filter SNR of the "
        "best echo template on the residual of the fit. The maximisation always finds 𝒟 > 0 in noise: 𝒟 is read "
        "against the background.")
    for e in events:
        ewd = wd / e
        s = sc.read_json(ewd / "event.json")
        if s.get("pe_file"):
            record_pe_file(e, s["pe_file"], "samples extracted from it at the prepare stage")
        d = s["delay"]
        row = dict(event=e, final_mass_detector_frame=s["final_mass"], final_spin=s["final_spin"],
                   delay_predicted_s=d["median"], delay_low_s=d["low"], delay_high_s=d["high"])
        head = (f"<b>{e}.</b> Remnant of {s['final_mass']:.1f} M☉ (detector frame) and spin "
                f"{s['final_spin']:.2f}: echoes predicted every {d['median']:.4f} s "
                f"({100 * d['credible']:.0f}%: {d['low']:.4f}–{d['high']:.4f} s, the range searched). Data: GWOSC "
                f"strain of {', '.join(s['detectors'])}, {s['duration']:g} s at {s['sampling_frequency']:g} Hz from "
                f"the start of the PE segment ({s['pe_duration']:g} s), {s['f_low']:g}–"
                f"{s.get('f_high') or s['sampling_frequency'] / 2:g} Hz, noise spectra and starting point of "
                f"{s['label']}.")
        r = event_result(ewd)
        if r is None:
            paras.append(head + " Not fitted yet.")
            rows.append(row)
            continue
        res = sc.read_json(ewd / "echoes.json")
        row.update(log_likelihood_ratio_no_echo=res["no_echo"]["log_likelihood_ratio"], deviance=res["Lambda"],
                   snr=res["snr"], delay_best_s=res["delay"], first_echo_over_delay=res["t_echo_ratio"],
                   cut_over_delay=res["t0_ratio"], gamma=res["gamma"], amplitude=res["amplitude"],
                   n_echoes=res["n_echoes"])
        head += (f" Fit without echoes: ln L = {res['no_echo']['log_likelihood_ratio']:.1f}. With echoes: "
                 f"<b>𝒟 = {res['Lambda']:.2f}</b> (SNR {res['snr']:.2f}) for Δt = {res['delay']:.4f} s, first echo "
                 f"at {res['t_echo_ratio']:.3f} Δt, γ = {res['gamma']:.2f}, A = {res['amplitude']:.3f} "
                 f"({res['n_echoes']} echoes before the end of the segment).")
        an = ec.Analysis(ewd)
        images.append(plot_search(an, res["no_echo"], res, plots / f"{e}_search.png"))
        if "background" in r:
            lams = r["background"]
            row.update(background_n=len(lams), background_median=float(np.median(lams)), p_value=r["p_value"])
            head += (f" <b>Background</b>: the fit without echoes injected into {len(lams)} off-source segments "
                     f"within an hour of the event, same procedure: 𝒟 ≥ {res['Lambda']:.2f} in "
                     f"{r['background_above']} of them, <b>p = {r['p_value']:.3f}</b> (median background 𝒟 = "
                     f"{np.median(lams):.2f}, 90th percentile {np.percentile(lams, 90):.2f}).")
            images.append(plot_background(lams, res["Lambda"], plots / f"{e}_background.png",
                                          f"{e}: {len(lams)} off-source injections without echoes",
                                          f"{e}: $\\mathcal{{D}}$ = {res['Lambda']:.2f}"))
        lvk = residual_entry(residuals, e)
        if lvk:
            row.update(lvk_residual_p_value=lvk["p_value"], lvk_residual_snr90=lvk["snr90"],
                       lvk_fitting_factor90=lvk["ff90"], lvk_snr=lvk["snr_gr"])
            head += (f" <b>LVK residual test</b> of the same event (what is left after the best fit, whatever its "
                     f"shape): p = {lvk['p_value']:.2f} over {lvk['n']} off-source runs, residual SNR below "
                     f"{lvk['snr90']:.2f} at 90%, fitting factor at least {lvk['ff90']:.4f}, SNR of the fit "
                     f"{lvk['snr_gr']:.1f}.")
        result[e] = {k: v for k, v in row.items() if k != "event"}
        paras.append(head)
        rows.append(row)
    comb_f = wd / "combined.json"
    comb = sc.read_json(comb_f) if comb_f.exists() else None
    if comb and len(comb["events"]) > 1 and set(comb["events"]) <= set(events):
        ready = [event_result(wd / e) for e in comb["events"]]
        full = combine([r["Lambda"] for r in ready], [r["background"] for r in ready])
        result["combined"] = {k: v for k, v in full.items() if k != "background_sums"}
        paras.append(f"<b>Combination</b> of {', '.join(comb['events'])}, each with its own echo parameters: total "
                     f"𝒟 = {full['Lambda']:.2f}, against sums of one background value per event: <b>p = "
                     f"{full['p_value']:.3g}</b> (not resolved below {full['p_value_floor']:.1g}). Fisher's "
                     f"combination of the single-event p-values: p = {full['fisher_p_value']:.3g}.")
        images.append(plot_background(full["background_sums"], full["Lambda"], plots / "combined.png",
                                      f"sums of one background $\\mathcal{{D}}$ per event ({len(ready)} events)",
                                      f"the events: total $\\mathcal{{D}}$ = {full['Lambda']:.2f}",
                                      xlabel="sum of the deviances"))
        rows.append(dict(event="combined", deviance=full["Lambda"], p_value=full["p_value"]))
    table = pd.DataFrame(rows)
    if out_summary_tsv:
        table.to_csv(out_summary_tsv, sep="\t", index=False, float_format="%.6g")
    if out_report_html:
        paras.append("<b>Limits.</b> One model of echoes: a Planck-length structure fixes Δt, and the echoes are "
                     "copies of the fitted merger and ringdown, not the response of a physical reflector (which "
                     "filters the frequencies). The binary is not refitted with the echoes, which start a delay "
                     "after the merger. The echoes that would fall after the end of the segment are left out. The "
                     "noise spectra are those of the PE segment, also on the off-source segments. A p-value cannot "
                     "be smaller than 1 / (background size + 1).")
        if any("lvk_residual_p_value" in r for r in rows):
            paras.append(f"The residual test is that of {RESIDUALS_REF}: the best-fit waveform is subtracted and the "
                         "coherent power left in the detectors is compared with off-source noise. It looks for any "
                         "leftover signal, the echo search for one shape: the two p-values need not agree, but a "
                         "poor fit of the event would show in both.")
        write_simple_html_report(out_report_html, title="Echoes: " + ", ".join(events), paragraphs=paras,
                                 images=[str(i) for i in images],
                                 tables=[("Events", table.to_html(index=False, float_format=lambda x: f"{x:.4g}",
                                                                 na_rep=""))])
        _log(f"report written to {out_report_html}")
    return result
