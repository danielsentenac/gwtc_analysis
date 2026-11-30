# echoes

Are there **echoes after the ringdown** of a binary black hole? If something reflects waves just outside
where the horizon should be, the end of the signal comes back as a train of fainter and fainter copies at
regular intervals, about 0.3 s for a remnant of 68 M☉. The mode adds the echo template of Abedi, Dykaar and
Afshordi [\[141\]](../references.md#ref-141) to the best fit of an event on its public strain, and calibrates the
improvement on off-source noise, as [scalar_cloud](scalar-cloud.md) does for a scalar cloud. The first event is
**GW250114**, the loudest binary black hole so far (network SNR 80), also used by [area_law](area-law.md). The
physics, without the formulas of the search, is in
[Echoes and the horizon of black holes](../science/echoes.md).

```bash
gwtc_analysis echoes --jobs 3                                  # GW250114: all stages (~1 h 15 on 3 processes)
gwtc_analysis echoes --event GW250114 GW150914_095045 --jobs 3 # several events, then their combination
gwtc_analysis echoes --stages combine report                   # again from the results in the work directory
```

## The model

In general relativity nothing comes back from the horizon. If quantum effects replace it by a structure that
reflects part of the waves, the region between that structure and the angular-momentum barrier (the peak of the
potential that gravitational waves see, near the light ring) is a cavity. The waves of the merger that fall inwards
bounce between the two walls, and a fraction leaks out through the barrier at each round trip: the **echoes**.

**The delay.** A round trip takes twice the travel time between the walls in the tortoise coordinate
(Eq. 2 of [\[141\]](../references.md#ref-141)):

\[
\Delta t_{\rm echo} = 2 \int_{r_+ + \Delta r}^{r_{\max}} \frac{r^2 + a^2 M^2}{r^2 - 2 M r + a^2 M^2}\, dr ,
\]

with \(M\) and \(a\) the mass and dimensionless spin of the remnant (\(G = c = 1\)), \(r_\pm = M (1 \pm \sqrt{1-a^2})\)
the horizons, \(r_{\max}\) the peak of the barrier of the (2, 2) mode (the root below \(3M\) of their Eq. 3) and
\(\Delta r\) the coordinate distance of a structure one Planck length \(l_p\) outside the horizon, measured on the
polar axis (their Eq. 5):

\[
\Delta r = \frac{\sqrt{1-a^2}\; l_p^2}{4 M \left(1 + \sqrt{1-a^2}\right)} .
\]

The integral diverges logarithmically at the horizon, so that to leading order
\(\Delta t_{\rm echo} \simeq 8 M \ln(M / l_p)\): the Planck length enters only through a logarithm, about 92 for a
stellar-mass black hole, and the delay is a few hundred times the light-crossing time of the black hole. \(M\) is
the **detector-frame** (redshifted) mass, since the delay is measured at the detector. The mode computes the
integral in closed form; it reproduces the three delays of the paper's Eq. 6 to 0.3%:

| Event | \(M\) (M☉, detector frame), \(a\) | Paper (s) | gwtc_analysis (s) |
|---|---|---|---|
| GW150914 | 67.8, 0.68 | 0.2925 | 0.2917 |
| GW151226 | 22.6, 0.74 | 0.1013 | 0.1010 |
| LVT151012 | 42, 0.66 | 0.1778 | 0.1773 |

**The template** (their Eqs. 7–9) is made from the fitted waveform \(h(t)\) of the event itself. Its end is kept
by a smooth cut before the merger,

\[
h_T(t) = \Theta(t)\, h(t), \qquad
\Theta(t) = \tfrac{1}{2}\left\{1 + \tanh\left[\tfrac{1}{2}\,\omega(t)\,(t - t_{\rm merger} - t_0)\right]\right\},
\]

with \(\omega(t)\) the angular frequency of the waveform and \(t_{\rm merger}\) the time of its peak, and repeated:

\[
h_E(t) = A \sum_{n \ge 0} (-1)^{n+1}\, \gamma^n\, h_T(t - t_{\rm echo} - n\, \Delta t_{\rm echo}) .
\]

| Parameter | Meaning | Range searched (as the paper) |
|---|---|---|
| \(\Delta t_{\rm echo}\) | delay between echoes | the central `--delay-credible` (90%) interval of the delays of the PE remnant samples (the paper: their 1σ range) |
| \(t_{\rm echo}\) | first echo, after the merger | 0.99–1.01 \(\Delta t_{\rm echo}\) |
| \(t_0\) | where the template is cut | from 0.1 \(\overline{\Delta t}_{\rm echo}\) before the merger to the merger (\(\overline{\Delta t}_{\rm echo}\): the median prediction) |
| \(\gamma\) | damping from one echo to the next | 0.1–0.9 |
| \(A\) | amplitude of the first echo against the signal | free, \(A \ge 0\) |

The sign changes at each echo (a reflection inverts the wave), which is why \(A\) is kept positive: a train of the
opposite sign is not this model.

## The test

The event is first fitted **without echoes**: IMRPhenomXPHM, 13 binary parameters, on the likelihood of bilby with
the noise spectra of the PE file. The echo template built on that fit is then added, the binary kept fixed (the
first echo comes a delay after the merger, where the signal is over). The statistic is the **deviance**

\[
\mathcal{D} = 2 \left(\ln L_{\rm echoes} - \ln L_{\rm no\ echoes}\right),
\]

the likelihood-ratio test statistic, as in [scalar_cloud](scalar-cloud.md#the-test). The template is linear in
\(A\), so that the best amplitude is known in closed form: with \(r = d - h\) the residual of the fit and \(e\) the
template for \(A = 1\),

\[
\mathcal{D} = \max_{\Delta t_{\rm echo},\, t_{\rm echo},\, t_0,\, \gamma}\ \frac{\max(\langle r, e\rangle, 0)^2}{\langle e, e\rangle},
\qquad A = \frac{\langle r, e\rangle}{\langle e, e\rangle},
\]

with \(\langle\cdot,\cdot\rangle\) the noise-weighted inner product summed over the detectors.
\(\sqrt{\mathcal{D}}\) is the matched-filter **SNR of the best echo template** on the residual. Because
\(\mathcal{D}\) is maximised over four parameters, it is positive in pure noise, typically several units: its
value alone means nothing, and it is read against a **background**. The fit without echoes of the event is
injected into off-source segments around it, and the whole procedure (fit without echoes, then echo search) is
rerun on each: the p-value is \((k+1)/(n+1)\), with \(k\) of the \(n\) segments at a \(\mathcal{D}\) at least the
event's.

**Several events** (`combine`) are added as in the paper (its Eq. 10, the sum of the squared SNRs), each event with
its own five echo parameters: the total \(\sum \mathcal{D}\) is compared with sums of one background value drawn for
each event (400,000 draws). That p-value is not given below what the backgrounds can resolve, the product of
\(1/(n+1)\) over the events. Fisher's combination of the single-event p-values is given alongside
(\(-2 \sum \ln p\) against a χ² of \(2 N\) degrees of freedom); it weights the events equally, while the sum of
deviances gives more weight to the loud ones.

## Method

### The inputs

- **PE file**: the event's file of the GWTC PE release on Zenodo, or `--pe-file`; for GW250114, not yet in a GWTC
  catalog, `posterior_samples_PhenomXPHM.h5` of its discovery-paper release (Zenodo
  [16877102](https://zenodo.org/records/16877102), 27 MB, kept in the Zenodo cache next to the files of
  `area_law`). From the analysis `--pe-label` (default: the IMRPhenomXPHM one) the mode reads the segment start,
  `f_low`, `f_ref`, the highest frequency, the detectors and their noise spectra (PSDs), the 2000 samples of highest
  likelihood, and the **final mass and spin** samples, hence the predicted delay and the range searched.
- **GWOSC strain**: fetched with gwpy at 4096 Hz and resampled to `--sampling-frequency`. The segments start with
  the PE segment and last `--duration` (16 s; the PE segment of GW250114 is 8 s, with the merger 2 s before its
  end: too short for more than a few echoes). The `--n-background` off-source segments have the same length,
  alternately before and after the event, at least 64 s from it and within an hour, inside the GWOSC data of every
  detector.

### What the mode does

1. **`prepare`** writes these inputs into `<workdir>/<event>/`, once.
2. **`fit`**: the fit without echoes, Nelder–Mead from the best PE sample in coordinates whitened by the covariance
   of the PE samples, then a second pass from its end (2500 likelihood calls each; the sky position stays that of
   the starting point). Then the echo search on the residual. For each cut \(t_0\) (11 values) the truncated
   template of each detector is filtered against the residual, which gives \(\langle r, h_T(t - \tau)\rangle\) for
   every delay \(\tau\), and against itself: \(\langle r, e\rangle\) is a comb of samples of the first series and
   \(\langle e, e\rangle\) a sum of samples of the second, so that the grid (\(\Delta t_{\rm echo}\) in steps of
   20 µs, 61 values of \(t_{\rm echo}/\Delta t_{\rm echo}\), 17 of γ) costs under 2 s. The echoes are those that
   end at least 0.5 s before the end of the segment (31 for GW250114), 40 at most.
3. **`background`**: in each off-source segment, the fit without echoes of the event is injected at the same place
   in the segment and step 2 is rerun, started from the injected parameters.
4. **`combine`**: the events of `--event` that have a fit and a background (`<workdir>/combined.json`).
5. **`report`**. Next to each event it gives the **LVK residual test** of the same event, from the data release of
   the GWTC-5.0 tests of general relativity [\[144\]](../references.md#ref-144) (`RES.tar.gz`, 89 kB, LIGO DCC
   P2600410, downloaded once into the Zenodo cache; 167 events from GWTC-1 to GWTC-5.0): the p-value of the power
   left after subtracting the best-fit waveform, against about 200 off-source runs, the 90% upper limit on the
   residual SNR and the 90% lower limit on the fitting factor. An event is matched by its name, or as the only
   event of the table on that day (the table names GW150914 what the PE release names GW150914_095045). Without
   network the comparison is left out.

`--jobs` runs the events (fit) and the segments (background) in parallel. There is no Slurm executor: a segment
takes about 2 CPU-minutes ([on a cluster](#on-a-cluster): one job per segment).

## GW250114

Run of 30 November 2026 (`gwtc_analysis echoes --jobs 3`, the default options): H1 and L1, 16 s at 2048 Hz,
20–896 Hz, from the IMRPhenomXPHM-SpinTaylor analysis of the discovery-paper release.

| Quantity | Value |
|---|---|
| remnant (PE samples, detector frame) | 68.2 M☉ (90%: 67.3–69.1), spin 0.678 (0.666–0.689) |
| predicted delay \(\Delta t_{\rm echo}\) | 0.2932 s; searched 0.2867–0.2994 s (90%) |
| fit without echoes | ln L = 2843.2 (2800.8 at the best PE sample, with this likelihood) |
| **deviance** \(\mathcal{D}\) | **13.83** (SNR of the best echo template: 3.72) |
| best echo parameters | \(\Delta t_{\rm echo}\) = 0.2918 s, first echo at 0.991 \(\Delta t_{\rm echo}\), cut \(t_0\) = −0.01 \(\overline{\Delta t}_{\rm echo}\), γ = 0.9, A = 0.039, 31 echoes |
| background, 100 off-source segments | median \(\mathcal{D}\) = 12.6 (5–95%: 8.6–18.7) |
| **p-value** | **0.34** (33 of 100 segments at or above the event) |
| LVK residual test of the event [\[144\]](../references.md#ref-144) | p = 0.22 over 199 off-source runs; residual SNR < 7.40 (90%); fitting factor ≥ 0.9955 |

**No evidence for echoes**: the event's \(\mathcal{D}\) is what noise gives, a third of the off-source segments
doing at least as well. An SNR of 3.7 looks like something only until the search is counted: about 630 delays,
61 first-echo times, 11 cuts and 17 dampings are tried, and the best of them in pure noise has an SNR of 3.6 in the
median.

![GW250114: matched filter of the truncated template on the residual, and the deviance against the delay](../img/modes/echoes_search_GW250114.png)

*Top: the residual of the fit without echoes filtered with the end of the fitted signal, over the 9 s after the
merger; the markers are the 31 times of the best comb, which adds the filter there with alternating signs and
weights γⁿ. No single echo stands out of the noise (|SNR| < 3 at every marker). Bottom: the deviance maximised
over the other parameters against the delay; several delays give peaks of similar height, as expected of noise.*

![GW250114: the deviance of the event against the off-source background](../img/modes/echoes_background_GW250114.png)

Three remarks on the run:

- **The best damping is at the edge of its range** (γ = 0.9), for the event and for 78% of the background
  segments: with slowly damped echoes the comb adds more noise samples, and the maximisation favours it. The
  paper's combined best fit was also at γ = 0.9 and at the edge of the cut range.
- **One off-source segment has \(\mathcal{D}\) = 1171**: a noise transient after the injected signal, which the
  truncated template matches. It counts as one segment above the event, as any other; it shows that a large
  \(\mathcal{D}\) is not by itself an echo.
- **What would have been seen.** Echoes with A = 0.3 and γ = 0.7 at the predicted delay, added to the data of the
  event, are recovered with an SNR of 23.6 (\(\mathcal{D}\) = 555), at their parameters. The SNR being
  proportional to A, echoes of that damping reach the 95th percentile of the background (\(\mathcal{D}\) = 18.7)
  for A ≈ 0.055: the search is sensitive to a first echo of about 6% of the signal's amplitude. This is an
  indication from one injection, not an upper limit.

The network SNR of the fit is 75.5 (49.7 in H1, 56.8 in L1), against 76.9 quoted by the LVK (77.8 for the fit of
its residual test). The residual of the fit
has more power than the noise spectra of the PE segment predict (\(\chi^2\) per degree of freedom 1.44 in H1, 1.16
in L1, over the 16 s): these spectra were estimated for 8 s around the event. The background, analysed with the
same spectra, carries the same excess.

## GW150914 and the combination

GW150914_095045 was added as a second event (`--event GW250114 GW150914_095045`), from the `C01:IMRPhenomXPHM`
analysis of its GWTC-2.1 PE file; its fit and its background were run on the LIGO cluster at Caltech
([below](#on-a-cluster)).

| Quantity | GW250114 | GW150914_095045 |
|---|---|---|
| remnant (detector frame), spin | 68.2 M☉, 0.678 | 67.3 M☉ (90%: 64.1–70.4), 0.683 (0.632–0.735) |
| predicted delay; range searched (s) | 0.2932; 0.2867–0.2994 | 0.2901; 0.2687–0.3153 |
| fit without echoes, ln L | 2843.2 | 295.7 |
| echoes in the segment | 31 | 40 |
| \(\mathcal{D}\) (SNR) | 13.83 (3.72) | 14.00 (3.74) |
| best \(\Delta t_{\rm echo}\) (s), γ, A | 0.2918, 0.9, 0.039 | 0.3091, 0.9, 0.170 |
| background median \(\mathcal{D}\) (5–95%) | 12.6 (8.6–18.7) | 16.9 (12.2–21.9) |
| p-value | 0.34 | 0.80 |
| LVK residual test: p-value; residual SNR (90%); fitting factor | 0.22; < 7.40; ≥ 0.9955 | 0.47; < 6.13; ≥ 0.97 |

**Combined**: \(\sum \mathcal{D}\) = 27.83, p = **0.68** against the sums of the two backgrounds; Fisher's
combination of the two p-values gives 0.62. No evidence for echoes in either event or together.

![The sum of the deviances of GW250114 and GW150914 against sums of their backgrounds](../img/modes/echoes_combined.png)

The two events have nearly the same \(\mathcal{D}\) and very different p-values, which shows why the background is
needed. The remnant of GW150914 is measured four times less precisely, so the range of delays searched is almost
four times wider, and its 4 s PE segment leaves room for 40 echoes instead of 31: more combinations are tried, and
noise alone reaches a higher \(\mathcal{D}\) (median 16.9 against 12.6). The best amplitude also scales with the
noise: A = 0.17 for GW150914, whose signal is three times weaker, is the same noise fluctuation as A = 0.04 for
GW250114.

The paper [\[141\]](../references.md#ref-141) found an SNR of 4.21 for GW150914 alone, with p = 0.11. The two numbers
are not the same quantity as here (its SNR is built per detector on the 2016 data and waveform, its background from
other times of the same segment), so the comparison is only qualitative: neither analysis finds GW150914 significant
by itself.

### On a cluster

The mode has no cluster executor, but each background segment is one independent call,
`echoes.run_background(workdir, k)`, which reads `event.json`, `no_echo.json`, `catalog_samples.npz`, the
`psd_<det>.txt` files, `offsource/starts.json` and the two strain files `offsource/<k>_<det>.npy`, and writes
`background/inj_<k>.json`. For GW150914 the 100 segments were run as 100 HTCondor jobs at Caltech (1 CPU, 3 GB,
1.5 min each, the IGWN conda environment of CVMFS), these files transferred with each job as in
[LIGO clusters (HTCondor)](../cluster.md#ligo-clusters-htcondor); the results are then copied into
`<workdir>/<event>/background/` and `--stages combine report` run locally. The end point of the fit depends
slightly on the machine (numpy and LAL versions): the same segment gave \(\mathcal{D}\) = 17.7 at Caltech and 18.1
on a laptop, with the same best delay and damping. The event should therefore be fitted on the machine of its
background (GW150914: \(\mathcal{D}\) = 14.00 at Caltech, 14.03 on the laptop).

### Against the LVK residual test

The residual test asks a broader question than the echo search: after the best-fit waveform is subtracted, is the
coherent power left in the detectors more than noise gives, whatever its shape? The echo search asks whether one
shape, the echo train, is in that residual. Both rest on the same step, the fit without echoes, and both find
nothing for the two events (GW250114: 0.22 and 0.34; GW150914: 0.47 and 0.80). The p-values measure different
things and need not agree, but a poor fit of the event would show in both: the fitting factor of at least 0.9955
for GW250114 says that the LVK fit captures at least 99.5% of the signal's SNR, and our fit, made with another
waveform version and without calibration model, reaches 97% of its SNR (75.5 against 77.8).

## Limits

- **One model of echoes.** The delay is that of a structure one Planck length from the horizon; another distance
  changes it only through the logarithm, but a delay outside the range searched is not looked for. The echoes are
  copies of the fitted merger and ringdown, the same at all frequencies, while a physical cavity filters them
  (low frequencies leak out more slowly): the template of [\[141\]](../references.md#ref-141) is a first model, and
  a null result constrains that model, not echoes in general.
- **A disputed claim.** The paper reported tentative evidence in the three events of O1 (p ≈ 0.011 combined); the
  estimate of its significance was contested [\[142\]](../references.md#ref-142). The background of the mode is
  measured on off-source noise with the whole procedure, the maximisation over the template parameters included.
- The mode maximises the coherent likelihood of all detectors (one amplitude, the same times); the paper maximises
  an SNR built per detector and adds them. The numbers are not directly comparable.
- The binary is not refitted together with the echoes.
- The echoes beyond the end of the segment are left out (their weight is \(\gamma^{n}\): 4% at \(n = 31\) for
  γ = 0.9); `--duration` moves that end.
- The noise spectra are those of the PE segment, used as they are on the 16 s of the event and on the off-source
  segments, with no calibration model. The background, analysed in the same way, absorbs the difference.
- A p-value cannot be smaller than \(1/(n+1)\): 0.01 with the default 100 segments.

## Outputs

- The HTML report ends with the **PE files of this run** (recorded in `event.json` by `prepare`) and the options of
  the run; see [Which PE file is read](../data-sources.md#which-pe-file-is-read);
- `--out-report` (HTML): for each event the remnant, the predicted delay, the fit, \(\mathcal{D}\), the best echo
  parameters, the background and the p-value; the combination; the plots;
- `--out-summary` (TSV): one line per event (and `combined`), with the LVK residual-test values of the event
  (`lvk_residual_p_value`, `lvk_residual_snr90`, `lvk_fitting_factor90`, `lvk_snr`);
- `<workdir>/<event>/`: `event.json` (settings, remnant, predicted delay), `no_echo.json` (the fit without echoes),
  `echoes.json` (\(\mathcal{D}\), stored as `Lambda`, the best echo parameters and the profile of \(\mathcal{D}\)
  against the delay), `background/inj_<k>.json`; `<workdir>/combined.json`; `<workdir>/plots/`
  (`<event>_search.png`, `<event>_background.png`, `combined.png`).

## Options

| Option | Default | Meaning |
|---|---|---|
| `--event` | `GW250114` | one or several events (names of the GWTC PE releases), each in `<workdir>/<event>` |
| `--pe-file`, `--pe-label` | the event's Zenodo file, its IMRPhenomXPHM analysis | settings, noise spectra, remnant and starting point (`--pe-file` with a single event) |
| `--workdir` | `echoes` | work directory |
| `--stages` | `prepare fit background combine report` | stages to run |
| `--duration` | 16 | s: length of the analysed segments, from the start of the PE segment |
| `--sampling-frequency` | 2048 | Hz |
| `--n-background` | 100 | off-source injections of each event |
| `--delay-credible` | 0.9 | central credible interval of the predicted delay in which \(\Delta t_{\rm echo}\) is searched (set at `prepare`, as `--duration`, `--sampling-frequency` and the PE options) |
| `--jobs` | 1 | local parallel processes (fit, background) |
| `--out-report`, `--out-summary` | `echoes.html`, `echoes.tsv` | report and table of the events |
| `--data-repo {zenodo,s3,galaxy}` | `zenodo` | where the PE file are downloaded from: their public sources, or a mirror holding the same files, `s3` (the MinIO bucket, faster) or `galaxy` (the public usegalaxy.org history), else the public source ([S3 mirror of the public files](../data-sources.md#s3-mirror-of-the-public-files)) |

Cost for GW250114 (16 s at 2048 Hz, two detectors): a likelihood 0.02 s; the fit without echoes about 2 min, the
echo search under 2 s; the background of 100 segments about 3.5 CPU-hours.
