"""The echo template of the science page of the docs: docs/img/science/echoes_template.png.

From a work directory of the echoes mode after its fit stage (default echoes/GW250114): the fitted signal in the
first detector and the echoes of Abedi, Dykaar & Afshordi built on it, with an amplitude and a damping chosen to be
seen (A = 0.3, gamma = 0.7; not a measurement), at the delay predicted by the remnant. Top: the first second and a
half after the merger. Bottom: the end of the signal and the first two echoes moved back by their delays, to show the
smooth cut of the template and the change of sign at each echo.
Run: python docs/scripts/echoes_template.py [workdir of the event]
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from gwtc_analysis import echoes as ec
from gwtc_analysis import scalar_cloud as sc

INK, INK2, GRID = "#1f2328", "#57606a", "#d0d7de"
SIGNAL, ECHO = "#2a78d6", "#d1495b"

wd = Path(sys.argv[1] if len(sys.argv) > 1 else "echoes/GW250114")
an = ec.Analysis(wd)
p = sc.read_json(wd / "no_echo.json")["params"]
delay = an.s["delay"]["median"]
signal = an._signal(p)
e = dict(amplitude=0.3, gamma=0.7, delay=delay, t_echo=delay, t0=-0.05 * delay,
         n_echoes=an.n_echoes(signal, delay))
ifo = an.ifos[-1]
fs = an.s["sampling_frequency"]
n = len(ifo.time_array)
tau = signal[ifo.name]["tau"]
h = signal[ifo.name]["h_t"]
h_e = np.fft.irfft(an.echoes(p, e)[ifo.name], n=n) * fs
h_t = np.fft.irfft(an.truncated(signal, e["t0"])[ifo.name], n=n) * fs
unit = np.abs(h).max()

fig, axes = plt.subplots(2, 1, figsize=(10, 6.0), gridspec_kw=dict(height_ratios=[1.0, 1.0]))
ax = axes[0]
k = (tau > -0.12) & (tau < 5.4 * delay)
ax.plot(tau[k], h[k] / unit, color=SIGNAL, lw=0.9, label="fitted signal (inspiral, merger, ringdown)")
ax.plot(tau[k], h_e[k] / unit, color=ECHO, lw=0.9, label="echoes, A = 0.3 and γ = 0.7 (for illustration)")
for i in range(5):
    t = e["t_echo"] + i * delay
    ax.annotate(f"n = {i}", (t, 0.3 * 0.7 ** i + 0.06), ha="center", fontsize=8, color=ECHO)
ax.annotate("", (delay, -0.62), (0, -0.62), arrowprops=dict(arrowstyle="<->", color=INK2, lw=0.9))
ax.text(0.5 * delay, -0.8, f"t_echo ≈ Δt = {delay:.3f} s", ha="center", fontsize=8.5, color=INK2)
ax.annotate("", (2 * delay, -0.62), (delay, -0.62), arrowprops=dict(arrowstyle="<->", color=INK2, lw=0.9))
ax.text(1.5 * delay, -0.8, "Δt", ha="center", fontsize=8.5, color=INK2)
ax.set_xlim(-0.12, 5.4 * delay)
ax.set_ylim(-1.1, 1.1)
ax.set_ylabel(f"strain in {ifo.name}\n(peak of the signal = 1)", color=INK2, fontsize=9)
ax.set_xlabel("time after the merger (s)", color=INK2, fontsize=9)
ax.set_title(f"{an.s.get('event', '')}: the fit without echoes and the echo template built on it", color=INK,
             fontsize=9.5, loc="left")
ax.legend(frameon=False, fontsize=8, labelcolor=INK2, loc="upper right")

ax = axes[1]
k = (tau > -0.045) & (tau < 0.03)
ax.plot(tau[k] * 1e3, h[k] / unit, color=SIGNAL, lw=0.9, alpha=0.45, label="fitted signal h(t)")
ax.plot(tau[k] * 1e3, h_t[k] / unit, color=SIGNAL, lw=1.4, label="truncated template h_T = Θ h (cut t₀ = −0.05 Δt)")
for i, ls in ((0, "-"), (1, "--")):
    shift = int(round((e["t_echo"] + i * delay) * fs))
    ax.plot(tau[k] * 1e3, np.roll(h_e, -shift)[k] / unit, color=ECHO, lw=1.2, ls=ls,
            label=f"echo n = {i}, moved back by t_echo" + (" + Δt" if i else "")
                  + f": {'−' if i % 2 == 0 else '+'}A γ{'⁰¹'[i]} h_T")
ax.axvline(e["t0"] * 1e3, color=INK2, lw=0.7, ls=":")
ax.set_xlim(-45, 30)
ax.set_ylabel("strain (peak = 1)", color=INK2, fontsize=9)
ax.set_xlabel("time from the merger (ms)", color=INK2, fontsize=9)
ax.legend(frameon=False, fontsize=8, labelcolor=INK2, loc="upper left")
for ax in axes:
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(GRID)
    ax.tick_params(colors=INK2, labelsize=9)
    ax.grid(True, color=GRID, lw=0.5, alpha=0.6)
fig.tight_layout()
out = Path(__file__).resolve().parent.parent / "img" / "science" / "echoes_template.png"
fig.savefig(out, dpi=140)
print(out)
