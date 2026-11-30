# Echoes and the horizon of black holes

Does a black hole have a horizon? Every binary black hole of the catalogs ends with a ringdown that fades in a few
milliseconds, as general relativity predicts for a remnant with a horizon. If something else sits where the horizon
should be, the ringdown is followed by **echoes**: late, faint repetitions of the end of the signal. This page
explains why a horizon is silent, what could replace it, where the echoes come from, why their delay is predictable
from the mass and spin of the remnant, and what the searches have found. The [echoes](../modes/echoes.md) mode
searches for them in the public strain; the ringdown itself is in
[What a GW signal measures](gw-signals.md#spins-small-going-in-fast-coming-out) and the template in
[Waveform models](waveforms.md).

## Why a horizon is silent

After the merger the remnant is a distorted black hole that settles into a Kerr black hole by emitting
gravitational waves: the **ringdown**, a sum of damped tones (quasinormal modes) whose frequencies and damping times
depend only on the mass and spin of the remnant. For GW250114 (68 M☉ in the detector frame, spin 0.68) the
dominant tone is at about 250 Hz and decays in about 4 ms.

These tones are not vibrations of a surface. Gravitational waves near a black hole see a **potential barrier**
close to the light ring, the orbit on which light circles the black hole (\(r = 3\,GM/c^2\) without spin). The
ringdown is made of waves that linger at the top of that barrier and leak away on both sides: outwards, to the
detectors, and inwards, to the horizon.

The horizon lets everything in and nothing out. In the language of waves it is a perfect absorber: the half of the
ringdown that goes inwards is lost. That is why the signal of a black hole simply stops.

## What could replace the horizon

General relativity describes the horizon as an ordinary place for a falling observer, with nothing there. Quantum
mechanics makes that picture uncomfortable: a black hole evaporates (Hawking radiation), and keeping the
information of what fell in seems to require new physics *at the horizon*, not only at the central singularity.
Several proposals put a structure there, about a Planck length \(l_p = \sqrt{\hbar G/c^3} \approx 1.6 \times
10^{-35}\) m outside the would-be horizon: firewalls, fuzzballs of string theory, gravastars and other "exotic
compact objects". Their details differ; for gravitational waves they share one property: the surface **reflects**
part of the waves instead of absorbing them all.

From far away such an object is almost indistinguishable from a black hole: the inspiral, the merger and the first
milliseconds of the ringdown are produced outside the light ring and are the same. The difference comes later.

## A cavity around the remnant

With a reflecting surface, the region between it and the potential barrier is a **cavity** with two walls:

- the inner wall is the surface, which sends back the waves that general relativity would lose in the horizon;
- the outer wall is the barrier, which reflects most of what comes from inside and lets a fraction through.

The inward half of the merger and ringdown waves travels to the surface, comes back, and hits the barrier from
inside: a fraction leaks out towards the detectors, the **first echo**, and the rest goes back in for another
round trip. Each round trip gives one more echo, weaker than the one before.

![The fitted signal of GW250114 and the echo template built on it](../img/science/echoes_template.png)

*The fit of GW250114 without echoes (blue) and the echo template built on it (red), with an amplitude and a damping
chosen to be visible (A = 0.3, γ = 0.7: an illustration, not a measurement), at the delay predicted by the remnant.
Bottom: the template is the end of the fitted signal, cut smoothly before the merger; each echo is a copy of it,
the sign changing from one echo to the next. The slow ripple after the merger is the low-frequency cut of the
waveform model at 20 Hz. Made by
[`docs/scripts/echoes_template.py`](https://github.com/danielsentenac/gwtc_analysis/tree/main/docs/scripts) from the
work directory of the mode.*

## Why the delay is long, and predictable

One would expect the round trip to take a few light-crossing times of the black hole, \(GM/c^3 \approx 0.34\) ms
for 68 M☉. It takes about a thousand times longer, because of the gravitational time dilation near the horizon:
seen from far away, a wave approaching the horizon slows down without limit. The travel time is measured by the
**tortoise coordinate** \(r_*\), in which waves move at the speed of light; without spin,

\[
r_* = r + \frac{2GM}{c^2} \ln\left(\frac{r c^2}{2GM} - 1\right),
\]

which goes to \(-\infty\) at the horizon, logarithmically. A surface at a proper distance \(l_p\) from the horizon
sits at a coordinate distance \(\Delta r \sim l_p^2 c^2/(8GM)\), so that the round trip between the barrier and the
surface takes

\[
\Delta t_{\rm echo} \simeq \frac{8GM}{c^3} \ln\left(\frac{GM}{c^2\, l_p}\right)
\]

to leading order (Abedi, Dykaar and Afshordi [\[141\]](../references.md#ref-141); their Eq. 2 gives the exact
integral for a spinning remnant, used by the mode). Three consequences:

- **The Planck length enters only through a logarithm.** For a stellar-mass black hole
  \(\ln(GM/c^2 l_p) \approx 92\): the delay is about 740 \(GM/c^3\) without spin, and a surface a thousand times
  farther out would change it by 7% only. The prediction is robust against the details of the surface.
- **The delay scales with the mass**, slightly faster than linearly, and **grows with the spin** (a spinning black
  hole has its horizon deeper, and the wave has more to cross): 0.10 s for the 23 M☉ remnant of GW151226, 0.29 s
  for the 68 M☉ remnants of GW150914 and GW250114 (870 \(GM/c^3\) at a spin of 0.68).
- **It is the detector-frame mass that counts**: the delay is measured at the detector and is stretched by the
  redshift like every time interval of the signal. No distance or cosmology is needed.

The remnant mass and spin are measured from the main signal to a percent or so, so the delay of the echoes is
known in advance to a few percent. This is what makes a search possible: the echoes are far too weak to be seen one
by one, but their times are known, and they can be added.

## What the echoes look like

The simplest model, that of [\[141\]](../references.md#ref-141), takes the end of the observed signal as the shape
of each echo:

- the first echo arrives one delay after the merger, the next ones at intervals \(\Delta t_{\rm echo}\);
- each echo is weaker than the previous one by a factor γ, the fraction of the wave amplitude that stays in the
  cavity after a round trip (reflection on the surface and on the inside of the barrier);
- the sign changes from one echo to the next, a reflection inverting the wave;
- the first echo has an amplitude \(A\) relative to the main signal.

A real cavity is more selective than that. The barrier is nearly transparent to the frequencies of the ringdown
and nearly opaque to lower ones: the high frequencies leak out in the first echoes, the low ones stay trapped and
come out slowly, so that later echoes should be lower-pitched and longer. The surface may also absorb part of the
wave, at a rate that depends on the frequency. Copies of the merger are a first approximation, good enough for a
search guided by the delay, not a prediction of the waveform.

## What the searches found

Abedi, Dykaar and Afshordi searched the three events of the first observing run (GW150914, LVT151012, GW151226)
with this template and reported tentative evidence: a combined p-value of 0.011, about 2.5σ
[\[141\]](../references.md#ref-141). The estimate of that significance was contested
[\[142\]](../references.md#ref-142): the p-value depends on how the background is measured and on the ranges over
which the template is tuned. The LVK tests of general relativity with the second catalog include a search with
templates of the same family on 31 binary black holes, and found no evidence for echoes
[\[143\]](../references.md#ref-143).

The detectors have since improved, and the argument can be made on one event. GW250114 has a network SNR of about
80, three times that of GW150914 with nearly the same masses: an echo train with a given fraction of the signal's
amplitude is three times easier to see.

## In gwtc_analysis

The [echoes](../modes/echoes.md) mode does the search on the public strain, for GW250114 first:

- the delay from the remnant mass and spin of the PE samples, with the exact integral for a spinning remnant;
- the event fitted without echoes, then the template of [\[141\]](../references.md#ref-141) added to that fit; the
  statistic is the squared matched-filter SNR of the best echo train on what the fit leaves in the data;
- the same procedure on off-source noise with the fitted signal injected, which gives the p-value: tuning four
  template parameters always finds *something* in noise, and only the background says how much;
- several events combined.

A null result says that this template, at this delay, is not in the data above the noise. It does not exclude
reflecting surfaces in general: weaker echoes, a different delay or a different shape are outside the search.
The other test of the horizon in the documentation is the [area law](../modes/area-law.md), which uses the ringdown
of the same event.
