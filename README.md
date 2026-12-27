# GWTC Analysis

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23077807.svg)](https://doi.org/10.5281/zenodo.23077807)
[![conda-forge](https://img.shields.io/conda/vn/conda-forge/gwtc_analysis.svg)](https://anaconda.org/conda-forge/gwtc_analysis)

> **GWTC-6.0 is out, and supported (December 2026).** The LVK has released the catalog of the O4c run
> ([paper](https://arxiv.org/abs/2612.23563), [data](https://zenodo.org/records/24406113)): 101 candidates, 68 of them
> with parameter estimates and sky maps. Use it with `--catalogs GWTC-6`. It needs version 0.11.0
> or later.

## Overview

**GWTC Analysis** is a command-line analysis suite for exploring publicly released
**Gravitational-Wave Transient Catalogs (GWTC)** from the **LIGO–Virgo–KAGRA (LVK) Collaboration**.

The tool provides:

- Search of gravitational-wave sky localizations around a given sky position
- Visualization of parameter-estimation results for individual events
- Selection of events based on physical constraints (masses, distance, χ_eff), or by class of sources: neutron stars, the lower mass gap (3–5 M☉), hierarchical-merger candidates (pair-instability gap, negative χ_eff)
- Global catalog statistics, including detector-network participation, sky-localization performance, and remnants (radiated energy, final-spin estimate)
- BNS, NSBH and BBH merger-rate estimates (R = N / ⟨VT⟩) from the catalogs and the LVK search-sensitivity injections, with fixed populations or FullPop-4.0 (one rate for all compact binaries), optionally over a population posterior
- Hubble-constant estimate (`hubble_constant --method`): from the BBH mass spectrum (spectral siren) or with a galaxy catalog (dark siren), with icarogw; from an event with an identified host (bright siren: GW170817, the candidate GW190521 flare); the joint posterior of independent results
- BBH effective-spin population and its correlation with the mass ratio
- Neutron-star equation of state from GW170817 and GW190425 jointly (Λ₁.₄, R₁.₄)
- Predicted background of unresolved compact binaries, Ω_GW(f), against the stochastic upper limits
- Upper limits on the fraction of dark matter in primordial black holes (`primordial_black_holes`), 0.35–150 M☉: the LVK sub-solar searches (O4a + O4b, reproducing the published limits) and the catalog injections and events
- Test of Hawking's area law with GW250114 (inspiral against ringdown, reproducing the published 4.4σ)
- Electromagnetic counterparts in the GW posterior (`counterpart`): searched probability, distance along the line of sight against the host redshift, viewing angle and an independent constraint on it
- Multi-messenger coincidences in the sky maps (`search_skymaps --counterparts`): gamma-ray bursts and neutrinos
- A binary black hole in an ultralight scalar-field cloud (`scalar_cloud`, GW190728) and the LVK continuous-wave limits (`continuous_waves`)
- Echoes after the ringdown (`echoes`, GW250114): the template of Abedi, Dykaar and Afshordi added to the best fit, calibrated on off-source noise, several events combined
- Strongly lensed pairs (`lens_pairs`): every pair of BBH events ranked by posterior overlap and time delay, reproducing the LVK O4a screen

All gravitational-wave data products are retrieved from the **Gravitational Wave Open Science Center (GWOSC)**,
or from supported alternative repositories (Zenodo / S3 / Galaxy collections).

📖 **Documentation:** https://danielsentenac.github.io/gwtc_analysis/ (user guide, methods of the rates and Hubble-constant modes, references).

<!-- CATALOG_COVERAGE_BEGIN -->
> **Catalogs covered**: GWTC-1, GWTC-2.1, GWTC-3, GWTC-4.0, GWTC-5.0, GWTC-6.0, and the update GWTC-4.1 (of GWTC-4.0), observing runs O1 to O4c. **Latest catalog: GWTC-6.0 (O4c)**. Registry checked against GWOSC and Zenodo on 2026-12-26; catalogs published later need a newer version of the package (`gwtc_analysis check_catalogs` tells whether GWOSC has published one).
<!-- CATALOG_COVERAGE_END -->

---

## Containerized Distribution (Docker)

`gwtc_analysis` is distributed as a ready-to-use **Docker container** named **`gwtc-tool`**.

- **Docker image name:** `gwtc-tool`
- **Docker Hub repository:** https://hub.docker.com/r/danielsentenac/gwtc-tool/

Using the Docker image is recommended for reproducibility, portability, and integration with workflow systems
(e.g. CI pipelines, computing clusters).

---

## Astrophysical Sources

The GWTC catalogs contain compact binary merger events involving:

- **Binary Black Holes (BBH)**
- **Binary Neutron Stars (BNS)**
- **Neutron Star – Black Hole systems (NSBH)**

These mergers are detected by the **LVK detector network**:
**H1 (Hanford), L1 (Livingston), V1 (Virgo), K1 (KAGRA)**.

---

## Supported GW Catalog Names

Catalog identifiers are **case-sensitive**. All of them are **confident catalogs** (see below the table):

| Key | Catalog | Observing runs of its events | Events | PE and skymaps on Zenodo |
|---|---|---|---|---|
| `GWTC-1` | GWTC-1 | O1, O2 | 11 | the GWTC-2.1 release, [Zenodo 6513631](https://zenodo.org/records/6513631), which re-analysed O1–O2 |
| `GWTC-2.1` | GWTC-2.1 | O3a, plus 10 O1–O2 events re-analysed | 54 | [Zenodo 6513631](https://zenodo.org/records/6513631) |
| `GWTC-3` | GWTC-3 | O3b | 35 | [Zenodo 22685054](https://zenodo.org/records/22685054) |
| `GWTC-4` | GWTC-4.0 | O4a, plus GW230518 from the engineering run ER15 | 129 | [Zenodo 17602505](https://zenodo.org/records/17602505) |
| `GWTC-4.1` | GWTC-4.1, update of GWTC-4.0 | O4a, plus two events from ER15 | 140 | [Zenodo 20275769](https://zenodo.org/records/20275769) |
| `GWTC-5` | GWTC-5.0 | O4b, plus 5 events of 6–8 April 2024, just before O4b | 161 | [Zenodo 20348005](https://zenodo.org/records/20348005) (part 1, with the skymaps) and [20348006](https://zenodo.org/records/20348006) (part 2) |
| `GWTC-6` | GWTC-6.0 | O4c (PE and skymaps for 68 of them) | 101 | [Zenodo 24406113](https://zenodo.org/records/24406113) |
| `ALL` | all the catalogs above except the update GWTC-4.1 | O1 to O4c | | |

`GWTC-4.1` is an **update** of GWTC-4.0: the same O4a data re-analysed, with the 129 events of
GWTC-4.0 and 11 new ones. It is used only when named (`--catalogs GWTC-4.1`), in place of `GWTC-4` for
the O4a events: `ALL` and the defaults of every mode keep GWTC-4.0, the catalog of the published
analyses. Its PE files are read only on request (`--zenodo-version GWTC-4.1=latest`).

All the keys are confident catalogs: every event of their GWOSC lists has p_astro ≥ 0.5 (the
re-analysed O1–O2 events of GWTC-2.1 carry no p_astro value). Event counts of the GWOSC lists in
September 2026; the Zenodo version read is resolved at run time (see below).

`GWTC-4`, `GWTC-5` and `GWTC-6` resolve to the GWOSC `GWTC-4.0`, `GWTC-5.0` and `GWTC-6.0` endpoints, and to the
Zenodo records below.

All the catalogs, runs and injection releases are described in `gwtc_analysis/catalog_registry.py`.
`gwtc_analysis check_catalogs` compares it with what GWOSC and Zenodo publish, and drafts the registry
entry of any new catalog (see [Adding a new catalog](https://danielsentenac.github.io/gwtc_analysis/data-sources/#adding-a-new-catalog)).

---

## Command-Line Interface (CLI)

```text
usage: gwtc_analysis [-h] [--version] MODE ...

positional arguments:
  MODE
    catalog_statistics
    rates
    hubble_constant
    galaxy_catalog
    counterpart
    continuous_waves
    area_law
    scalar_cloud
    echoes
    stochastic
    primordial_black_holes
    neutron_star_eos
    spin_population
    lens_pairs
    event_selection
    search_skymaps
    parameters_estimation
    build_unofficial_pe
    check_catalogs
    zenodo_releases
```

Each mode has its own help:

```bash
gwtc_analysis <MODE> -h
```

The help answers in a fraction of a second: the analysis libraries (numpy, pandas, healpy, ligo.skymap, the waveform packages) are loaded only when a mode runs.

The `gwtc_analysis` command is installed with the package (conda-forge, PyPI or Docker); from a source checkout that is not installed, `python -m gwtc_analysis.cli` is equivalent.

---

## General Units and Ranges

- Right Ascension: degrees [0, 360)
- Declination: degrees [-90, +90]
- Probability threshold: [0, 1]
- Masses: solar masses (M☉)
- Distances: megaparsecs (Mpc)

---

## Data repositories

The GWTC catalogs (Parameter Estimation and Skymaps) can be directly downloaded from different supports:

- The Zenodo portal (official catalogs PE/skymaps tarballs): GWTC-2.1 (https://zenodo.org/records/6513631), GWTC-3 (https://zenodo.org/records/22685054), GWTC-4.0 (https://zenodo.org/records/17602505), GWTC-4.1 (https://zenodo.org/records/20275769), GWTC-5.0, which is split across two records: https://zenodo.org/records/20348005 (part 1, plus the archived skymaps tarball) and https://zenodo.org/records/20348006 (part 2), and GWTC-6.0 (https://zenodo.org/records/24406113). These records are only the starting point: the Zenodo version used is resolved at run time (see [Zenodo release versions](#zenodo-release-versions)).
- A s3 Minio bucket called gwtc on  https://minio-dev.odahub.fr. It does not hold GWTC-6.0 yet (27 December 2026): with `--data-repo s3`, the GWTC-6.0 files come from Zenodo
- Galaxy collections under the name GWTC at https://usegalaxy.org, GWTC-5.0 and GWTC-6.0 included. With `--data-repo galaxy`, parameter-estimation files are first looked up in locally staged Galaxy collections (`./galaxy_inputs/<CATALOG>-PE`) and, if none is found, downloaded over HTTP from the public usegalaxy.org **"GWTC" published history** (anonymous, no API key — works while the history stays published).

### Zenodo release versions

The Zenodo releases are versioned (for instance GWTC-3 has v1, v2 and v3). With `--data-repo zenodo`, each catalog uses its **latest** version by default; the version listings are fetched from the Zenodo API and cached for one day in `~/.cache_gwtc_analysis/zenodo`, so a new release is picked up automatically.

To read an older version, pass `--zenodo-version CATALOG=VERSION` (modes `catalog_statistics`, `search_skymaps`, `parameters_estimation`). Versions are numbered from the oldest (`v1`); `latest` is also accepted:

```bash
gwtc_analysis zenodo_releases --catalogs GWTC-3 GWTC-4   # list the versions
gwtc_analysis search_skymaps --catalogs GWTC-3 --ra-deg 40 --dec-deg -30 --zenodo-version GWTC-3=v2
gwtc_analysis parameters_estimation --src-name GW200105_162426 --zenodo-version GWTC-3=v2
```

Skymap tarballs are cached per Zenodo record (`.cache_gwosc/zenodo_<record>_<file>`), and the PE index is rebuilt when the selected records change. If zenodo.org is unreachable, the cached version listing is used; with no cache at all, the latest version falls back to the record listed above.

---

## Usage

The tool runs as a Python package installed from conda-forge or PyPI, or as a Docker tool:

- [conda package](https://anaconda.org/conda-forge/gwtc_analysis) on conda-forge: `conda install -c conda-forge gwtc_analysis`
- [PyPI package](https://pypi.org/project/gwtc_analysis/): `pip install gwtc_analysis` (PyPI displays it as `gwtc-analysis`, the same project; light dependencies only: the PE, strain and skymap modes also need the GW software stack, e.g. an IGWN conda environment)
- [docker image](https://hub.docker.com/r/danielsentenac/gwtc-tool/): `docker pull danielsentenac/gwtc-tool`

Galaxy, like the S3 bucket, is only a data repository (`--data-repo galaxy`, below).

### Inputs
- Catalog selections are passed as parameters separated by space
- Data repositories accept `--data-repo` to choose where data products are read from:
	- `galaxy`: read inputs from locally staged Galaxy collections, falling back to the public usegalaxy.org "GWTC" published history over HTTP when no staged file is found
	- `zenodo`: official releases from Zenodo
	- `s3`: S3-compatible bucket

### Outputs
- TSV tables
- HTML reports, each ending with an "Options of this run" table (every option and its value, defaults included)
- Plot images

---

## CLI options (auto-generated)

The tables below are generated directly from `cli.py` to stay aligned with the real CLI.

To regenerate locally (from the repository root):

```bash
python gwtc_analysis/gen_readme_cli_tables.py
```

<!-- CLI_TABLES_BEGIN -->

### `catalog_statistics`

| Option | Default | Description |
|---|---:|---|
| `-h, --help` | `` | show this help message and exit |
| `--catalogs` | `` | Catalog keys, space-separated (e.g. GWTC-1 GWTC-2.1 GWTC-3 GWTC-4 GWTC-4.1 GWTC-5 GWTC-6). ALL takes them all except the updates (GWTC-4.1, update of GWTC-4), which are used only when named. |
| `--out-events` | `catalogs_statistics.tsv` | Output TSV path (per-event table). |
| `--out-report` | `catalogs_statistics.html` | Output HTML report path. |
| `--include-detectors` | `False` | Include detector network via GWOSC v2 calls. |
| `--include-area` | `False` | Compute sky localization area Axx if skymaps are available. |
| `--area-cred` | `0.9` | Credible level for sky area: 0.9→A90, 0.5→A50, 0.95→A95. |
| `--plots-dir` | `cat_plots` | Directory for plots (default: cat_plots). |
| `--data-repo` | `zenodo` | Where the skymaps are read from: zenodo (the release tarballs); s3 (the MinIO mirror, faster) or galaxy (staged collections, else the public usegalaxy.org history), when they hold the maps of the selected release version, else Zenodo (a staged collection must hold them). |
| `--zenodo-version` | `` | Read an older Zenodo release version of a catalog instead of the latest, with any --data-repo (e.g. --zenodo-version GWTC-3=v2 GWTC-4=v1). Versions are numbered from the oldest (v1); list them with the zenodo_releases mode. |

### `rates`

| Option | Default | Description |
|---|---:|---|
| `-h, --help` | `` | show this help message and exit |
| `--out-rates` | `merger_rates.tsv` | Output TSV of rates per population. |
| `--out-events` | `merger_rates_events.tsv` | Output TSV of the events counted. |
| `--out-report` | `merger_rates.html` | Output HTML report path. |
| `--plots-dir` | `rates_plots` | Directory for plots (default: rates_plots). |
| `--sensitivity-release` | `gwtc6` | LVK search-sensitivity release retrieved automatically from Zenodo: gwtc6 = GWTC-6.0 cumulative, real O3 + O4a + O4b + O4c injections (~1.2 GB); gwtc5 = GWTC-5.0 cumulative, real O3 + O4a + O4b injections (~900 MB); gwtc4 = GWTC-4.0 cumulative, real O3 + O4a injections (~400 MB). |
| `--sensitivity-file` | `` | Local LVK injection HDF file to use instead of --sensitivity-release. |
| `--far-threshold` | `1.0` | FAR threshold [1/yr] for both injections and events. |
| `--ns-max-mass` | `2.5` | Maximum neutron-star mass [Msun] separating NS from BH. |
| `--bbh-kappa` | `2.9` | BBH rate evolution R ∝ (1+z)^kappa. |
| `--bbh-z-ref` | `0.2` | Redshift at which the evolving BBH rate is reported. |
| `--catalogs` | `` | Catalog keys (GWTC-1 GWTC-2.1 GWTC-3 GWTC-4 GWTC-4.1 GWTC-5 GWTC-6, or ALL): events and injections are restricted to their observing runs (GWTC-1: O1-O2, GWTC-2.1: O3a, GWTC-3: O3b, GWTC-4: O4a, GWTC-4.1: O4a, GWTC-5: O4b, GWTC-6: O4c). Default: the runs of the real-injection mixture (O3 onward). |
| `--snr-threshold` | `10.0` | Network SNR threshold for the semi-analytic O1+O2 injections (with GWTC-1). |
| `--mass-model` | `plp` | Mass model: plp = Power Law + Peak (GWTC-3 values unless --population-posterior); mltp = Multi Peak, two peaks near 10 and 35 Msun (needs --population-posterior); fullpop4 = FullPop-4.0, all compact binaries in one distribution, split into BNS, NSBH and BBH (GWTC-4.0 medians unless --population-posterior). |
| `--population-posterior` | `` | Samples of the population: a hubble_constant work directory of the same --mass-model, or its posterior TSV file. The BBH rate (with fullpop4, all the rates) is then computed over them. |
| `--n-draws` | `200` | Posterior draws with --population-posterior. |
| `--data-repo` | `zenodo` | Where the search-sensitivity injections are downloaded from: zenodo, their public sources (Zenodo, LIGO DCC); s3, the MinIO mirror (faster); or galaxy, the public usegalaxy.org history. The files are the same: a file the mirror does not have comes from its public source. |

### `hubble_constant`

| Option | Default | Description |
|---|---:|---|
| `-h, --help` | `` | show this help message and exit |
| `--method` | `spectral` | spectral (mass spectrum), dark (mass spectrum + galaxy catalog), bright (identified host) or joint (product of independent results). |
| `--stages` | `['prepare', 'sample', 'combine', 'reweight', 'report']` | Stages to run (default: all). |
| `--workdir` | `` | Work directory (inputs, runs, posterior); default hubble_constant_<method>. |
| `--out-report` | `` | Output HTML report path; default hubble_constant_<method>.html. |
| `--out-summary` | `` | Output TSV of the posterior summary; default hubble_constant_<method>.tsv. |
| `--sensitivity-release` | `gwtc4` | LVK search-sensitivity release (and matching catalogs and runs): gwtc4 = GWTC-4.0 cumulative, semi-analytic O1+O2 + real O3+O4a injections; gwtc5 = GWTC-5.0 cumulative, semi-analytic O1+O2 + real O3+O4a+O4b injections; gwtc6 = GWTC-6.0 cumulative, semi-analytic O1+O2 + real O3+O4a+O4b+O4c injections. |
| `--catalogs` | `` | Catalog keys (GWTC-1 GWTC-2.1 GWTC-3 GWTC-4 GWTC-4.1 GWTC-5 GWTC-6, or ALL): events and injections are restricted to their observing runs. Default: all the runs of --sensitivity-release (gwtc4: O1-O4a; gwtc5: O1-O4b; gwtc6: O1-O4c; gwtc4: the published analysis). |
| `--sensitivity-file` | `` | Local LVK injection mixture file (semi-analytic O1+O2 + real) instead of the release's. |
| `--far-threshold` | `0.25` | FAR threshold [1/yr] for the events and the real injections. |
| `--snr-threshold` | `10.0` | Network SNR threshold for the semi-analytic O1+O2 injections. |
| `--min-mass` | `` | Minimum source-frame mass [Msun] of both components: by default 3 for the BBH models plp and mltp (potential neutron stars excluded), 0 for fullpop4. |
| `--exclude` | `['GW231123_135430', 'GW200105_162426']` | Events left out. |
| `--pe-cache` | `` | PE cache directory (files/, samples/, index/); default ~/.cache_gwtc_analysis/pe_catalog or $GWTC_PE_CACHE. |
| `--keep-pe-files` | `False` | Keep the full PE files after extraction. |
| `--mass-model` | `plp` | Mass model: plp = Power Law + Peak; mltp = Multi Peak; fullpop4 = FullPop-4.0. plp and mltp model BBH only; fullpop4 all compact binaries (its events: no minimum mass, GW170817 left out, the bright siren). Use one work directory per model (fullpop4 needs its own prepare). |
| `--seeds` | `[1]` | One sampler run per seed. |
| `--parallel` | `1` | Seeds run at the same time on this machine (each with --npool processes; logs in <workdir>/logs). |
| `--nlive` | `100` | dynesty live points per run. |
| `--npool` | `4` | Worker processes per run: random walks of one seed run at the same time. |
| `--naccept` | `60` | dynesty accepted steps per MCMC walk. |
| `--pe-samples` | `1500` | PE samples per event. |
| `--inj-fraction` | `auto` | Fraction of the found injections used by the sampler runs: 'auto' (a probe chooses the fastest reliable subset, the posterior being then reweighted to all the injections), or a number in (0, 1], 1 = all the injections, as in the paper. |
| `--min-ess-fraction` | `0.5` | With --inj-fraction auto: smallest predicted effective-sample-size fraction accepted for the reweighting to all the injections. |
| `--probe-points` | `30` | With --inj-fraction auto: finite-likelihood prior points used by the probe. |
| `--reweight-pe-samples` | `` | PE samples per event of the reweighting target (default: those of the runs). |
| `--icarogw-python` | `` | Python interpreter of the icarogw environment (default: the current one). |
| `--executor` | `local` | local: runs on this machine; slurm: the sample, combine and reweight stages as a chain of sbatch scripts in <workdir>/slurm (probe, plan, one array task per seed, combine, reweight); run the report stage afterwards. |
| `--slurm-option` | `[]` | Extra #SBATCH option, repeatable (e.g. --slurm-option=--partition=<partition> --slurm-option=--mem=16G). |
| `--slurm-env-setup` | `` | Shell lines run first in each Slurm job. |
| `--submit` | `False` | With --executor slurm: submit the scripts. |
| `--settings` | `` | JSON (or YAML) file of option values, keys as the long option names (e.g. pe-samples, neff-pe); options given on the command line override it. |
| `--neff-pe` | `` | Effective PE samples each event needs at a likelihood point, else the point is rejected (default 10; recorded in <workdir>/likelihood.json and used by every stage). |
| `--neff-inj` | `` | Effective injections needed at a likelihood point (default: 4 x the number of events). |
| `--reweight-jobs` | `` | With --executor slurm: array tasks of the reweighting (default 16). |
| `--galaxy-catalog` | `` | [dark] icarogw galaxy catalog made by the galaxy_catalog mode (the prepare stage then keeps the sky positions of the PE samples). |
| `--event` | `GW170817` | [bright] Event: one of the built-in list of known counterparts (GW170817, GW190521), which gives its counterpart's position, host redshift and PE file; or any event of the GWTC PE releases (full name GWYYMMDD_HHMMSS) with --ra, --dec and --redshift, e.g. the afterglow of a coincident GRB and its host. |
| `--ra` | `` | [bright] Right ascension of the counterpart (deg). |
| `--dec` | `` | [bright] Declination of the counterpart (deg). |
| `--pe-label` | `` | [bright] Analyses of the PE file to use, by label (one waveform model and prior each, e.g. C02:IMRPhenomPv2_NRTidal-HighSpin): one result per label, plots from the first. Default: the labels set for the event (GW190521: C01:IMRPhenomXPHM), else all those of the file, LowSpin first. |
| `--pe-file` | `` | [bright] PE file to read instead of the event's. |
| `--cache-dir` | `.cache_gwosc` | [bright] Cache root of the unofficial PE bundle of GW170817 (as in build_unofficial_pe). |
| `--v-recession` | `` | [bright] Recession velocity of the host and its uncertainty, km/s (default for GW170817: 3327 72, the NGC 4993 group in the CMB frame). |
| `--v-peculiar` | `` | [bright] Peculiar velocity of the host and its uncertainty, km/s (default for GW170817: 310 150). |
| `--redshift` | `` | [bright] Hubble-flow redshift of the host and its uncertainty, instead of the velocities (default for GW190521: 0.438 0.0015). |
| `--host` | `` | [bright] Name of the host galaxy (for an event outside the list). |
| `--counterpart-class` | `` | [bright] Class of the binary, the mass model of the selection (default: the event's, or for an event outside the list BNS when both catalog masses are below 3 M_sun, else BBH). |
| `--sky-radius` | `3.0` | [bright] For samples not fixed to the counterpart's position: keep those within this angle (deg). |
| `--viewing-angle` | `` | [bright] Independent Gaussian constraint on the viewing angle (deg, 0-90), e.g. from the jet; weights the PE samples. |
| `--pe-distance-prior` | `` | [bright] Luminosity-distance prior of the PE samples, divided out of the distance posterior: dl2 (D_L^2), comoving or source-frame (uniform in comoving volume, or in comoving volume and source-frame time; Planck15_LAL). Default: the prior recorded in the PE file, else D_L^2 up to O3 and source-frame from O4. |
| `--selection` | `auto` | [bright] Selection term: euclidean (GW-limited, nearby sources: beta ∝ H0^3), injections (LVK sensitivity injections of the event's run), auto (euclidean below z = 0.05, injections above or with --population fullpop4). |
| `--population` | `volume` | [bright] Population of the sources: volume (uniform in comoving volume and source-frame time; with injections, the mass model of the class, Power Law + Peak or uniform neutron stars, weights both the PE samples and the selection) or fullpop4 (FullPop-4.0 masses and the Madau-Dickinson rate fixed to the GWTC-4.0 spectral-siren medians, as the GWTC-4.0 reanalysis of GW170817; selection by injections with --selection auto). |
| `--h0-range` | `[10.0, 200.0]` | [bright] Flat H0 prior range, km/s/Mpc (that of the spectral siren, needed by joint). |
| `--inputs` | `` | [joint] Independent results to combine: hubble_constant work directories (spectral, dark or bright) or posterior TSV files (H0 samples, or an H0 grid with a p column). |
| `--data-repo` | `zenodo` | Where the PE files and the search-sensitivity injections are downloaded from: zenodo, their public sources (Zenodo, LIGO DCC); s3, the MinIO mirror (faster); or galaxy, the public usegalaxy.org history. The files are the same: a file the mirror does not have comes from its public source. |

### `galaxy_catalog`

| Option | Default | Description |
|---|---:|---|
| `-h, --help` | `` | show this help message and exit |
| `--settings` | `` | JSON (or YAML) file of option values, keys as the long option names (e.g. zcut, glade-types); options given on the command line override it. |
| `--workdir` | `galaxy_catalog_run` | Work directory (restartable). |
| `--stages` | `['galaxies', 'shard', 'pixels', 'gather', 'prepare', 'init', 'interpolate', 'finish', 'summary', 'report']` | Stages to run (default: all). |
| `--source` | `glade-kband` | Galaxy source when neither --galaxies nor --input-catalog is given: GLADE+ Ks band (VizieR). |
| `--galaxies` | `` | Standard galaxy file already made (skips the download). |
| `--input-catalog` | `` | Any catalog to convert: a Parquet file or directory (HATS/LSDB tree), FITS, HDF5 or CSV. |
| `--input-format` | `` | Format of --input-catalog (default: from the name). |
| `--columns` | `` | Column mapping of --input-catalog: ra=... dec=... z=... m=... [sigmaz=...]. |
| `--band` | `` | icarogw band of the magnitude (K-glade+, W1-glade+, bJ-glade+, ...); GLADE+: K-glade+. |
| `--angle-unit` | `deg` | Unit of ra and dec in --input-catalog. |
| `--sigmaz` | `` | Constant redshift uncertainty: for a catalog without a sigmaz column, or instead of the GLADE+ errors. |
| `--sigmaz-relative` | `False` | --sigmaz is per (1 + z). |
| `--where` | `` | pandas query on the catalog's columns applied to each chunk (quality cuts, star-galaxy separation); for GLADE+ on its VizieR columns RAJ2000, DEJ2000, Kmag, zhelio, zcmb, f_zcmb, e_z, e_zhelio. |
| `--glade-types` | `` | GLADE+ object types kept: G galaxies (default), Q quasars. |
| `--glade-redshift` | `` | GLADE+ redshift: zcmb, CMB frame, peculiar velocities corrected below z = 0.05 (default); zhelio, heliocentric. |
| `--glade-sigmaz` | `` | GLADE+ redshift uncertainty: measurement and peculiar-velocity errors in quadrature (default), the measurement error alone (e_zhelio), or the peculiar-velocity error alone (e_z). |
| `--nside` | `64` | HEALPix nside of the catalog. |
| `--nside-mthr` | `32` | HEALPix nside of the apparent-magnitude threshold map. |
| `--mthr-percentile` | `50.0` | Percentile of the magnitudes defining the threshold (50: the median). |
| `--epsilon` | `1.0` | Luminosity weight of the galaxies, L^epsilon (0: none, 1: linear). |
| `--nintegration` | `logspace:0.0001:5000` | Redshift grid: logspace:ZMIN:N = one logarithmic grid up to --zcut (default); an integer = icarogw's adaptive grid (points per galaxy), only for catalogs with broad redshift errors. |
| `--numsigma` | `3` | Width of each galaxy redshift likelihood, in sigma. |
| `--zmin` | `0.0` | Lowest redshift of the in-catalog term: galaxies below it are left out and the catalog counts as empty there (completeness correction alone); needs a logspace grid. |
| `--zcut` | `0.5` | Highest redshift of the in-catalog term. |
| `--ptype` | `gaussian` | Galaxy redshift probability: gaussian = Gaussian likelihood x uniform-in-comoving-volume prior (default); gaussian_nocom = the Gaussian itself; uniform = uniform in volume within +-numsigma. |
| `--nshards` | `1024` | Shard files of the pixelation (by pixel range). |
| `--jobs` | `4` | Chunks of the chunked stages (parallel processes or array jobs). |
| `--executor` | `local` | local: parallel processes; slurm: write sbatch array scripts chained by dependencies. |
| `--slurm-option` | `[]` | Extra #SBATCH option, repeatable (e.g. --slurm-option=--partition=<partition> --slurm-option=--mem=8G). |
| `--slurm-assembly-option` | `[]` | Extra #SBATCH option of the init, finish and summary jobs, which hold the whole catalog in memory (e.g. --slurm-assembly-option=--mem=16G); repeatable. |
| `--slurm-env-setup` | `` | Shell lines run first in each Slurm job (e.g. 'source /path/conda.sh; conda activate icarogw'). |
| `--submit` | `False` | With --executor slurm: submit the scripts. |
| `--icarogw-python` | `` | Python interpreter of the icarogw environment. |
| `--out-report` | `galaxy_catalog.html` | Output HTML report path. |

### `counterpart`

| Option | Default | Description |
|---|---:|---|
| `-h, --help` | `` | show this help message and exit |
| `--event` | `GW170817` | Event: one of the built-in list of known counterparts (GW170817, GW190521), which gives its counterpart's position, host redshift and PE file; or any event of the GWTC PE releases (full name) with --ra, --dec and --redshift. |
| `--ra` | `` | Right ascension of the counterpart, or of another position to test (deg). |
| `--dec` | `` | Declination of the counterpart, or of another position to test (deg). |
| `--pe-label` | `` | Analyses of the PE file to use, by label (one waveform model and prior each, e.g. C02:IMRPhenomPv2_NRTidal-HighSpin): one result per label, plots from the first. Default: the labels set for the event (GW190521: C01:IMRPhenomXPHM), else all those of the file, LowSpin first. |
| `--pe-file` | `` | PE file to read instead of the event's. |
| `--cache-dir` | `.cache_gwosc` | Cache root of the unofficial PE bundle of GW170817 (as in build_unofficial_pe). |
| `--v-recession` | `` | Recession velocity of the host and its uncertainty, km/s (default for GW170817: 3327 72, the NGC 4993 group in the CMB frame). |
| `--v-peculiar` | `` | Peculiar velocity of the host and its uncertainty, km/s (default for GW170817: 310 150). |
| `--redshift` | `` | Hubble-flow redshift of the host and its uncertainty, instead of the velocities (default for GW190521: 0.438 0.0015). |
| `--host` | `` | Name of the host galaxy (for an event outside the list). |
| `--counterpart-class` | `` | Class of the binary, the mass model of the selection (default: the event's, or for an event outside the list BNS when both catalog masses are below 3 M_sun, else BBH). |
| `--sky-radius` | `3.0` | For samples not fixed to the counterpart's position: keep those within this angle (deg). |
| `--viewing-angle` | `` | Independent Gaussian constraint on the viewing angle (deg, 0-90), e.g. from the jet; weights the PE samples. |
| `--sky-map` | `` | FITS sky map for the searched probability of the position (default: the event's LVK map when its PE file comes from Zenodo; 'none': a kernel estimate on the PE samples). |
| `--pe-cache` | `` | PE cache of the events read from Zenodo (default: that of hubble_constant). |
| `--out-report` | `counterpart.html` | Output HTML report path. |
| `--out-summary` | `counterpart.tsv` | Output TSV of the summary, one row per PE label. |
| `--plots-dir` | `counterpart_plots` | Directory for the plots. |
| `--data-repo` | `zenodo` | Where the PE file are downloaded from: zenodo, their public sources (Zenodo, LIGO DCC); s3, the MinIO mirror (faster); or galaxy, the public usegalaxy.org history. The files are the same: a file the mirror does not have comes from its public source. |

### `continuous_waves`

| Option | Default | Description |
|---|---:|---|
| `-h, --help` | `` | show this help message and exit |
| `--boson-mass` | `` | Boson-mass band to draw, eV (default: GW190728 with the superradiance prior, 90%: 0.67e-12 0.86e-12 1.17e-12). |
| `--boson-label` | `` | Label of the band (default: GW190728 (scalar_cloud)). |
| `--refresh` | `False` | Download the data releases again. |
| `--out-report` | `continuous_waves.html` | Output HTML report path. |
| `--out-summary` | `continuous_waves.tsv` | Output TSV of the summary (pulsars in <name>.pulsars.tsv, narrowband limits in <name>.narrowband.tsv, boson reach in <name>.boson_reach.tsv). |
| `--plots-dir` | `continuous_waves_plots` | Directory for the plots. |
| `--data-repo` | `zenodo` | Where the LVK upper-limit files are downloaded from: zenodo, their public sources (Zenodo, LIGO DCC); s3, the MinIO mirror (faster); or galaxy, the public usegalaxy.org history. The files are the same: a file the mirror does not have comes from its public source. |

### `area_law`

| Option | Default | Description |
|---|---:|---|
| `-h, --help` | `` | show this help message and exit |
| `--src-name` | `GW250114` | Event (only GW250114). |
| `--cache-dir` | `` | Where the release is extracted (default: the Zenodo cache). |
| `--with-imr` | `False` | Also show the area change of the full-signal PE, made with an IMR (inspiral-merger-ringdown) waveform: its remnant comes from numerical-relativity fits, which obey the law by construction, so it is a consistency check, not a test (27 MB more). |
| `--out-report` | `area_law.html` | Output HTML report path. |
| `--out-summary` | `area_law.tsv` | Output TSV of the comparison with the paper (scans in <name>.truncation.tsv and <name>.ringdown.tsv). |
| `--plots-dir` | `area_law_plots` | Directory for the plots. |
| `--data-repo` | `zenodo` | Where the GW250114 data release are downloaded from: zenodo, their public sources (Zenodo, LIGO DCC); s3, the MinIO mirror (faster); or galaxy, the public usegalaxy.org history. The files are the same: a file the mirror does not have comes from its public source. |

### `scalar_cloud`

| Option | Default | Description |
|---|---:|---|
| `-h, --help` | `` | show this help message and exit |
| `--event` | `GW190728_064510` | Event name (as in the GWTC PE releases). |
| `--pe-file` | `` | PE file to read instead of the event's Zenodo file. |
| `--pe-label` | `C01:IMRPhenomXPHM` | Analysis of the PE file: settings, noise spectra, starting points of the fits. |
| `--workdir` | `scalar_cloud` | Work directory. |
| `--stages` | `['prepare', 'fit', 'report']` | Stages to run. |
| `--sampling-frequency` | `2048.0` | Sampling frequency of the fits (Hz). |
| `--n-background` | `150` | Off-source injections of the background. |
| `--jobs` | `1` | Local parallel processes (fit, background, seeded) or sampler pool (sample). |
| `--sample-models` | `['vacuum', 'agnostic', 'superradiance']` | Models of the sample stage. |
| `--tau-d` | `1000000.0` | Superradiance prior: years between black-hole formation and merger. |
| `--npool` | `32` | With --executor slurm: CPUs of each sampling job. |
| `--executor` | `local` | slurm: the fit, background, sample and seeded stages as sbatch scripts in <workdir>/slurm, <workdir>/slurm_sample and <workdir>/slurm_seeded; run the report stage afterwards. |
| `--python` | `` | With --executor slurm: Python of the jobs (default: this one). |
| `--slurm-option` | `[]` | Extra #SBATCH option, repeatable (e.g. --slurm-option=--partition=<partition>). |
| `--slurm-env-setup` | `` | Shell lines run first in each Slurm job. |
| `--submit` | `False` | With --executor slurm: submit the scripts. |
| `--out-report` | `scalar_cloud.html` | Output HTML report path. |
| `--out-summary` | `scalar_cloud.tsv` | Output TSV of the fits. |
| `--data-repo` | `zenodo` | Where the PE file are downloaded from: zenodo, their public sources (Zenodo, LIGO DCC); s3, the MinIO mirror (faster); or galaxy, the public usegalaxy.org history. The files are the same: a file the mirror does not have comes from its public source. |

### `echoes`

| Option | Default | Description |
|---|---:|---|
| `-h, --help` | `` | show this help message and exit |
| `--event` | `['GW250114']` | Event name(s), as in the GWTC PE releases (GW250114: the release of its discovery paper). |
| `--pe-file` | `` | PE file to read instead of the event's Zenodo file (with a single --event). |
| `--pe-label` | `` | Analysis of the PE file: settings, noise spectra, remnant, starting point of the fit (default: its IMRPhenomXPHM analysis). |
| `--workdir` | `echoes` | Work directory (one sub-directory per event). |
| `--stages` | `['prepare', 'fit', 'background', 'combine', 'report']` | Stages to run. |
| `--duration` | `16.0` | Length of the analysed segments (s), from the start of the PE segment: the echoes that end before its last 0.5 s are searched. |
| `--sampling-frequency` | `2048.0` | Sampling frequency of the fits (Hz). |
| `--n-background` | `100` | Off-source injections of the background of each event. |
| `--delay-credible` | `0.9` | The delay between echoes is searched in this central credible interval of the delay predicted by the remnant samples. |
| `--jobs` | `1` | Local parallel processes (fit, background). |
| `--out-report` | `echoes.html` | Output HTML report path. |
| `--out-summary` | `echoes.tsv` | Output TSV of the events. |
| `--data-repo` | `zenodo` | Where the PE file are downloaded from: zenodo, their public sources (Zenodo, LIGO DCC); s3, the MinIO mirror (faster); or galaxy, the public usegalaxy.org history. The files are the same: a file the mirror does not have comes from its public source. |

### `stochastic`

| Option | Default | Description |
|---|---:|---|
| `-h, --help` | `` | show this help message and exit |
| `--spectral-posterior` | `` | hubble_constant work directory (--mass-model plp or mltp) or its posterior TSV. |
| `--rates` | `` | TSV written by the rates mode (--out-rates). |
| `--high-z` | `sfr` | BBH rate beyond the farthest detected events: the star-formation history (sfr), or the fitted shape, which there is the prior's (posterior). |
| `--z-horizon` | `` | Redshift of the farthest detected events (default: from the work directory, else 1). |
| `--n-draws` | `200` | Posterior draws. |
| `--out-report` | `stochastic.html` | Output HTML report path. |
| `--out-summary` | `stochastic.tsv` | Output TSV of Omega_GW(25 Hz) (the spectrum goes to <name>.spectrum.tsv). |
| `--plots-dir` | `stochastic_plots` | Directory for the plots. |

### `primordial_black_holes`

| Option | Default | Description |
|---|---:|---|
| `-h, --help` | `` | show this help message and exit |
| `--masses` | `` | PBH masses [Msun] for the catalog part (default: 22 values from e^w to 150). |
| `--mass-window` | `0.2` | Half-width w of the mass window in ln m: binaries in [m e^-w, m e^w]. |
| `--attribute` | `window` | Events that may be primordial: those with their chirp mass in the window (window), or none, the observed events being astrophysical (none: tighter limits). |
| `--suppression` | `hutsi` | Suppression of the early-binary rate: S1 S2 of Hütsi et al. 2021 (hutsi), or the fit 2.3e-3 f^-0.65 of the LVK sub-solar papers (lvk, which reproduces their limits). |
| `--no-sub-solar` | `True` | Leave out the sub-solar searches (0.2-1 Msun). |
| `--lognormal-widths` | `[0.5, 1.0, 2.0]` | Widths sigma (in ln m) of the log-normal mass functions of the unequal-mass limits. |
| `--lognormal-masses` | `` | Peak masses m_c [Msun] of the log-normal mass functions (default: 24 values from 0.3 to 150). |
| `--no-extended` | `True` | Leave out the unequal masses: the map F_PBH(m1, m2) and the log-normal limits. |
| `--far-threshold` | `1.0` | FAR threshold [1/yr] for injections and events. |
| `--sensitivity-release` | `gwtc6` | LVK search-sensitivity release of the catalog part, as in the rates mode. |
| `--sensitivity-file` | `` | Local LVK injection HDF file instead of the release. |
| `--out-limits` | `pbh_limits.tsv` | Output TSV of the limits per mass; the unequal-mass tables go next to it (<name>.map.tsv, <name>.lognormal.tsv). |
| `--out-report` | `pbh_limits.html` | Output HTML report path. |
| `--plots-dir` | `pbh_plots` | Directory for the plots. |
| `--data-repo` | `zenodo` | Where the search-sensitivity injections and the sub-solar data release are downloaded from: zenodo, their public sources (Zenodo, LIGO DCC); s3, the MinIO mirror (faster); or galaxy, the public usegalaxy.org history. The files are the same: a file the mirror does not have comes from its public source. |

### `neutron_star_eos`

| Option | Default | Description |
|---|---:|---|
| `-h, --help` | `` | show this help message and exit |
| `--events` | `['GW170817', 'GW190425']` | Binary neutron stars to combine. |
| `--spin-prior` | `low` | PE analyses with the low-spin (\|chi\| <= 0.05) or high-spin (\|chi\| <= 0.89) prior. |
| `--lambda-max` | `5000.0` | Upper bound of the uniform PE priors on Lambda_1, Lambda_2. |
| `--cache-dir` | `.cache_gwosc` | Cache root of the GW170817 bundle. |
| `--pe-cache` | `` | PE cache of the Zenodo files (default: that of hubble_constant). |
| `--out-report` | `neutron_star_eos.html` | Output HTML report path. |
| `--out-summary` | `neutron_star_eos.tsv` | Output TSV of Lambda_1.4 and R_1.4 (the posteriors go to <name>.posterior.tsv). |
| `--plots-dir` | `neutron_star_eos_plots` | Directory for the plots. |
| `--data-repo` | `zenodo` | Where the PE files and the GWTC-1 products of GW170817 are downloaded from: zenodo, their public sources (Zenodo, LIGO DCC); s3, the MinIO mirror (faster); or galaxy, the public usegalaxy.org history. The files are the same: a file the mirror does not have comes from its public source. |

### `spin_population`

| Option | Default | Description |
|---|---:|---|
| `-h, --help` | `` | show this help message and exit |
| `--no-correlation` | `False` | Gaussian chi_eff model without the q slope. |
| `--sensitivity-release` | `` | Injections and catalogs (default: gwtc4). |
| `--sensitivity-file` | `` | Local sensitivity file instead of the release. |
| `--far-threshold` | `0.25` | Events and found injections: FAR below this. |
| `--snr-threshold` | `10.0` | Found semi-analytic O1+O2 injections. |
| `--min-mass` | `3.0` | Both source-frame masses above it. |
| `--exclude` | `['GW231123_135430', 'GW200105_162426']` | Events left out. |
| `--pe-cache` | `` | PE cache (default: that of hubble_constant). |
| `--pe-samples` | `5000` | PE samples per event. |
| `--data-repo` | `zenodo` | Where the PE files are downloaded from: zenodo, s3 (the MinIO mirror, faster) or galaxy (the public usegalaxy.org history). The files are the same, those of the latest Zenodo versions: a file the mirror does not have comes from Zenodo. |
| `--max-injections` | `250000` | Random subset of the found injections (0: all). |
| `--walkers` | `20` | emcee walkers. |
| `--steps` | `1200` | emcee steps (the first third is burn-in). |
| `--out-report` | `spin_population.html` | Output HTML report path. |
| `--out-summary` | `spin_population.tsv` | Output TSV of the posterior quantiles (the samples go to <name>.posterior.tsv). |
| `--plots-dir` | `spin_population_plots` | Directory for the plots. |

### `lens_pairs`

| Option | Default | Description |
|---|---:|---|
| `-h, --help` | `` | show this help message and exit |
| `--catalogs` | `['GWTC-4']` | Catalogs whose events are paired: GWTC-1 GWTC-2.1 GWTC-3 GWTC-4 GWTC-4.1 GWTC-5 GWTC-6, or ALL (GWTC-4.1, update of GWTC-4). Default: GWTC-4, the O4a events of the LVK GWTC-4.0 lensing search. |
| `--far-threshold` | `1.0` | Events with a FAR at most this (per year). |
| `--min-mass` | `3.0` | Both source-frame masses above it (BBH). |
| `--exclude` | `[]` | Events left out (full or common names). |
| `--pe-cache` | `` | PE cache (default: that of hubble_constant). |
| `--pe-samples` | `2000` | PE samples per event. |
| `--data-repo` | `zenodo` | Where the PE files are downloaded from: zenodo, s3 (the MinIO mirror, faster) or galaxy (the public usegalaxy.org history). The files are the same, those of the latest Zenodo versions: a file the mirror does not have comes from Zenodo. |
| `--workers` | `4` | Parallel PE downloads. |
| `--keep-pe-files` | `False` | Keep the downloaded PE files (only the extracted samples are kept by default). |
| `--fpp-threshold` | `0.01` | Flag the pairs with an FPP at most this. |
| `--seed` | `1` | Random seed (sample subsets, lens population). |
| `--out-report` | `lens_pairs.html` | Output HTML report path. |
| `--out-summary` | `lens_pairs.tsv` | Output TSV of all the pairs, ranked (the events go to <name>.events.tsv). |
| `--plots-dir` | `lens_pairs_plots` | Directory for the plots. |

### `event_selection`

| Option | Default | Description |
|---|---:|---|
| `-h, --help` | `` | show this help message and exit |
| `--catalogs` | `` | Catalog keys, space-separated (e.g. GWTC-1 GWTC-2.1 GWTC-3 GWTC-4 GWTC-4.1 GWTC-5 GWTC-6). ALL takes them all except the updates (GWTC-4.1, update of GWTC-4), which are used only when named. |
| `--out-selection` | `event_selection.tsv` | Output TSV path for the selected events. |
| `--m1-min` | `` | Minimum primary mass (source frame). |
| `--m1-max` | `` | Maximum primary mass (source frame). |
| `--m2-min` | `` | Minimum secondary mass (source frame). |
| `--m2-max` | `` | Maximum secondary mass (source frame). |
| `--dl-min` | `` | Minimum luminosity distance (Mpc). |
| `--dl-max` | `` | Maximum luminosity distance (Mpc). |
| `--chi-eff-min` | `` | Minimum effective spin chi_eff. |
| `--chi-eff-max` | `` | Maximum effective spin chi_eff. |
| `--q-min` | `` | Minimum mass ratio q = m2/m1 (GWOSC medians, source frame; q <= 1). |
| `--q-max` | `` | Maximum mass ratio q = m2/m1 (e.g. 0.35 for unequal masses). |
| `--snr-min` | `` | Minimum network matched-filter SNR. |
| `--p-astro-min` | `` | Minimum probability of astrophysical origin p_astro (GWOSC: the pipeline ranking the event best). |
| `--far-max` | `` | Maximum false-alarm rate, per year (GWOSC: the pipeline ranking the event best). |
| `--runs` | `` | Observing runs of the events, from their GPS time: O1 O2 O3a O3b O4a O4b O4c. |
| `--preset` | `` | Class of sources (the cuts apply on top): neutron-stars (a component below --ns-max-mass), mass-gap (a component in --mass-gap), hierarchical (primary above --pisn-gap-min, or chi_eff < 0 at 90%: earlier-generation black holes). |
| `--ns-max-mass` | `3.0` | Maximum neutron-star mass (M_sun). |
| `--mass-gap` | `[3.0, 5.0]` | Lower mass gap between neutron stars and black holes (M_sun). |
| `--pisn-gap-min` | `50.0` | Lower edge of the pair-instability mass gap (M_sun; ~45-65 in the literature). |
| `--out-plot` | `` | Optional PNG of the selected events among all the events of the catalogs (m2 and D_L against m1). |
| `--detectors` | `` | Detectors of the event's network, among H L V (also K G; H1, HLV and H,L are read too): keeps the events by the network GWOSC lists for them (one query per event passing the other cuts; added to the TSV). |
| `--detectors-match` | `all` | How --detectors is applied: all (the network holds all of them, others allowed), exact (these detectors and no other), any (at least one of them). |
| `--area-max` | `` | Maximum sky area (deg²) of the --area-cred credible region, from the skymaps (read only for the events passing the other cuts; events without a skymap are dropped). |
| `--area-cred` | `0.9` | Credible level of --area-max: 0.9→A90, 0.5→A50. |
| `--data-repo` | `zenodo` | Where the skymaps of --area-max are read from (as catalog_statistics). |
| `--zenodo-version` | `` | Read an older Zenodo release version of a catalog instead of the latest, with any --data-repo (e.g. --zenodo-version GWTC-3=v2 GWTC-4=v1). Versions are numbered from the oldest (v1); list them with the zenodo_releases mode. |

### `search_skymaps`

| Option | Default | Description |
|---|---:|---|
| `-h, --help` | `` | show this help message and exit |
| `--catalogs` | `[]` | Catalog keys, space-separated (e.g. GWTC-1 GWTC-2.1 GWTC-3 GWTC-4 GWTC-4.1 GWTC-5 GWTC-6). ALL takes them all except the updates (GWTC-4.1, update of GWTC-4), which are used only when named. |
| `--ra-deg` | `` | Right ascension (deg); not with --counterparts. |
| `--dec-deg` | `` | Declination (deg); not with --counterparts. |
| `--counterparts` | `` | Search the GRB and/or neutrino coincidences of each GW map instead of a position. |
| `--sources` | `` | With --counterparts: the external catalogs (default: all those of the messengers). |
| `--grb-window` | `` | With --counterparts: GRB time window around the merger, s (default -1 5, as RAVEN). |
| `--neutrino-window` | `` | With --counterparts: neutrino time window around the merger, s (default -500 500). |
| `--skymap` | `[]` | With --counterparts: GW sky map files (FITS) to search, e.g. a GraceDB alert map. |
| `--refresh-catalogs` | `False` | With --counterparts: download the external catalogs again (otherwise weekly). |
| `--prob` | `0.9` | Credible-level threshold (above 0, at most 1). Common values: 0.9, 0.5, 0.95. |
| `--skymap-label` | `Mixed` | Analysis whose skymap is used, one per event (default: Mixed; without one, Mixed, then IMRPhenomXPHM_SpinTaylor, the GWTC-5.0 and GWTC-6.0 case, then the other waveforms in a fixed order). 'any': every map of every event; with --counterparts, one map per event, as Mixed. |
| `--out-events` | `search_skymaps.tsv` | Output TSV file (default: search_skymaps.tsv). |
| `--out-report` | `search_skymaps.html` | Optional output HTML report path for hits. |
| `--plots-dir` | `sky_plots` | Directory for hit plots (default: sky_plots). |
| `--data-repo` | `zenodo` | Where the skymaps are read from: zenodo (the release tarballs); s3 (the MinIO mirror, faster) or galaxy (staged collections, else the public usegalaxy.org history), when they hold the maps of the selected release version, else Zenodo (a staged collection must hold them). |
| `--zenodo-version` | `` | Read an older Zenodo release version of a catalog instead of the latest, with any --data-repo (e.g. --zenodo-version GWTC-3=v2 GWTC-4=v1). Versions are numbered from the oldest (v1); list them with the zenodo_releases mode. |

### `parameters_estimation`

| Option | Default | Description |
|---|---:|---|
| `-h, --help` | `` | show this help message and exit |
| `--out-report` | `parameters_estimation.html` | Output HTML report path. |
| `--src-name` | `` | Source event name (e.g. GW231223_032836). |
| `--data-repo` | `zenodo` | Where to download the PE file from: zenodo, s3 (the MinIO mirror) or galaxy (staged collections, else the public usegalaxy.org history). The file itself is chosen in the Zenodo listing: s3 and galaxy serve it when they have it, else it comes from Zenodo. |
| `--zenodo-version` | `` | Read an older Zenodo release version of a catalog instead of the latest (e.g. --zenodo-version GWTC-3=v2 GWTC-4=v1), with any --data-repo. Versions are numbered from the oldest (v1); list them with the zenodo_releases mode. |
| `--pe-vars` | `` | Extra posterior sample variables to plot (space-separated). Example: --pe-vars chi_eff chi_p luminosity_distance. |
| `--pe-pairs` | `` | Extra 2D posterior pairs to plot as 'x:y' tokens. Example: --pe-pairs mass_1_source:mass_2_source chi_eff:chi_p. |
| `--plots-dir` | `pe_plots` | Directory for output PE plots (default: pe_plots). |
| `--start` | `` | Seconds before GPS time for the overlay and q-transform windows (default 0.2; a BNS-like event without it gets the BNS profile). |
| `--stop` | `` | Seconds after GPS time for the overlay and q-transform windows (default 0.1; a BNS-like event without it gets the BNS profile). |
| `--fmin` | `` | Low frequency bound (Hz) of the overlay filtering and q-transform range (default 20; a BNS-like event without it gets the BNS profile). |
| `--fmax` | `` | High frequency bound (Hz) of the overlay filtering and q-transform range (default 300; a BNS-like event without it gets the BNS profile). |
| `--overlay-start` | `` | Override seconds before GPS time for the whitened overlay window. |
| `--overlay-stop` | `` | Override seconds after GPS time for the whitened overlay window. |
| `--overlay-fmin` | `` | Override low frequency bound (Hz) for overlay whitening/bandpass. |
| `--overlay-fmax` | `` | Override high frequency bound (Hz) for overlay whitening/bandpass. |
| `--q-start` | `` | Override seconds before GPS time for the q-transform window. |
| `--q-stop` | `` | Override seconds after GPS time for the q-transform window. |
| `--q-fmin` | `` | Override low frequency bound (Hz) for the q-transform. |
| `--q-fmax` | `` | Override high frequency bound (Hz) for the q-transform. |
| `--q-fscale` | `log` | Frequency axis scaling for q-transform plots (default: log). |
| `--pe-label` | `` | PE label used to select posterior samples and metadata. If omitted and --waveform-engine is provided, the tool selects the closest PE label by substring match in the PE label. If both are omitted: the Mixed label for the posteriors, and for the strain overlay the IMRPhenomXPHM label when the Mixed one has no PSD. |
| `--waveform-engine` | `` | Waveform engine used to generate a time-domain waveform for strain overlay. If omitted, a sensible default engine is used for overlays. |
| `--no-skymap-3d` | `True` | Skip the 3D sky map (FITS map of the Zenodo skymap archive: credible volume, distance by direction, host-galaxy candidates). |
| `--galaxies` | `glade` | Galaxy catalog cross-matched with the 3D sky map: 'glade' (GLADE+ via VizieR, default), a CSV/TSV file with ra, dec and dist [Mpc] or z columns, or 'none'. |
| `--galaxy-max-area` | `100.0` | Largest 90 percent credible area (deg2) for which GLADE+ is queried (default: 100). |

### `build_unofficial_pe`

| Option | Default | Description |
|---|---:|---|
| `-h, --help` | `` | show this help message and exit |
| `--src-name` | `` | Source event name (e.g. GW170817). |
| `--cache-dir` | `.cache_gwosc` | Cache root where unofficial_pe/<bundle>.h5 will be written. |
| `--force` | `False` | Force rebuilding the unofficial bundle even if a cached copy already exists and is up to date. |
| `--data-repo` | `zenodo` | Where the GWTC-1 products of GW170817 are downloaded from: zenodo, their public sources (Zenodo, LIGO DCC); s3, the MinIO mirror (faster); or galaxy, the public usegalaxy.org history. The files are the same: a file the mirror does not have comes from its public source. |

### `check_catalogs`

| Option | Default | Description |
|---|---:|---|
| `-h, --help` | `` | show this help message and exit |
| `--out-json` | `` | Optional JSON file with the full report. |
| `--sample-events` | `3` | Events of each new list whose PE links are used to find its Zenodo records. |

### `zenodo_releases`

| Option | Default | Description |
|---|---:|---|
| `-h, --help` | `` | show this help message and exit |
| `--catalogs` | `['ALL']` | Catalog keys, space-separated (e.g. GWTC-3 GWTC-4). ALL key takes them all. |

<!-- CLI_TABLES_END -->

### `rates`: Merger Rates From The Catalogs

`rates` estimates the BNS, NSBH and BBH merger rates (per Gpc³ per year) as R = N / ⟨VT⟩:

- **N**: GWOSC candidates (confident and marginal lists of GWTC-2.1, GWTC-3, GWTC-4.0, GWTC-5.0, GWTC-6.0) inside the observing periods covered by the injections, with FAR below `--far-threshold` (default 1/yr), classified by their median source-frame masses (neutron stars below `--ns-max-mass`, default 2.5 M☉).
- **⟨VT⟩**: the sensitive volume-time, from the LVK search-sensitivity injections (simulated signals added to the real data and searched by the real pipelines), reweighted to each population by importance sampling. The injection file is retrieved automatically from Zenodo (latest version of the record) and cached in `~/.cache_gwtc_analysis/zenodo`. Choose the release with `--sensitivity-release`:
  - `gwtc6` (default): GWTC-6.0 cumulative, real O3 + O4a + O4b + O4c injections ([Zenodo 22286569](https://zenodo.org/records/22286569), ~1.2 GB);
  - `gwtc5`: GWTC-5.0 cumulative, real O3 + O4a + O4b injections ([Zenodo 19500052](https://zenodo.org/records/19500052), ~900 MB);
  - `gwtc4`: GWTC-4.0 cumulative, real O3 + O4a injections ([Zenodo 16740128](https://zenodo.org/records/16740128), ~400 MB).

  `--sensitivity-file` uses a local injection file instead (same LVK mixture format).
- **Populations** (fixed shapes): BNS with both masses uniform in [1, 2.5] M☉; NSBH with the black hole ∝ m^-2.35 on [2.5, 40] M☉; BBH with the GWTC-3 *Power Law + Peak* model, reported with R ∝ (1+z)^κ at z = 0.2 (`--bbh-kappa`, `--bbh-z-ref`) and without evolution.
- **Intervals**: 90% Poisson (Jeffreys prior). The LVK population papers fit the population shapes together with the rates, so their intervals are wider and model-dependent.
- **Population posterior and FullPop-4.0**: `--population-posterior` computes the BBH rate over the samples of a `hubble_constant` run (`--mass-model plp` or `mltp`), so the interval includes the population uncertainty. `--mass-model fullpop4` uses FullPop-4.0, one distribution for all compact binaries: one rate fitted to the events of all classes, split into BNS, NSBH and BBH by the fraction of the population in each (neutron stars below `--ns-max-mass`), with the Madau–Dickinson evolution (classes at z = 0, BBH also at z = 0.2).

  ```bash
  gwtc_analysis rates --mass-model fullpop4                                   # GWTC-4.0 medians, Poisson only
  gwtc_analysis rates --mass-model fullpop4 --population-posterior h0_fullpop4 --sensitivity-release gwtc4
  ```

  | Rates (Gpc⁻³ yr⁻¹), median [90%] | BNS, z = 0 | NSBH, z = 0 | BBH, z = 0 | BBH, z = 0.2 |
  |---|---|---|---|---|
  | GWTC-4.0 medians, `gwtc5` injections (253 events) | 98 [88, 103] | 22 [20, 23] | 19 [17, 20] | 36.5 [33, 39] |
  | GWTC-4.0 medians, `gwtc6` injections (320 events) | 94 [86, 98] | 21 [19, 22] | 18 [17, 19] | 35 [32, 37] |
  | FullPop-4.0 posterior (200 draws), `gwtc4` injections (149 events) | 68 [7, 670] | 21 [6, 73] | 22 [12.5, 35] | 40 [27, 60] |
  | LVK *FullPop-4.0*, [GWTC-4.0](https://arxiv.org/abs/2508.18083) | 89 [22, 248] | 23 [10, 43] | 19 [14, 26] | — |
  | LVK *FullPop*, [GWTC-5.0](https://arxiv.org/abs/2605.27226) | 59 [15, 155] | 14 [7, 26] | — | 36 [27.5, 47] |

  With fixed parameters the intervals are Poisson only and the BNS rate is the BBH-dominated total times the model's BNS fraction, not a measurement of the one BNS; over the posterior, the classes agree with the LVK intervals.

- **Catalogs** (`--catalogs`, as in the other modes): the events **and** the injections are restricted to the observing runs of the selected catalogs (GWTC-1: O1–O2, GWTC-2.1: O3a, GWTC-3: O3b, GWTC-4: O4a, GWTC-5: O4b, GWTC-6: O4c; `ALL` for O1 to O4c), so that counts and ⟨VT⟩ describe the same observing time. GWTC-1 uses the release's mixture with semi-analytic O1+O2 injections (`--snr-threshold`, 10). For O4b alone (`--catalogs GWTC-5`): 104 BBH candidates, BBH rate 24.8 [21.0, 29.0] Gpc⁻³ yr⁻¹ at z = 0.2; for O4c alone (`--catalogs GWTC-6`): 67, 21.6 [17.5, 26.2].

Outputs: `--out-rates` (TSV per population), `--out-events` (TSV of the events counted), `--out-report` (HTML report with the observed and the selection-corrected primary-mass distributions).

```bash
gwtc_analysis rates                               # GWTC-6.0 injections (O3 + O4a + O4b + O4c)
gwtc_analysis rates --sensitivity-release gwtc4   # GWTC-4.0 injections (O3 + O4a)
```

| Release | Candidates | BNS | NSBH | BBH at z = 0.2 |
|---|---|---|---|---|
| `gwtc6` (O3–O4c, 3.33 yr) | 327 | 21 [3, 69] | 26 [10, 53] | 24 [22, 27] |
| `gwtc5` (O3–O4b, 2.59 yr) | 259 | 26 [4, 87] | 33 [13, 67] | 25 [23, 28] |
| `gwtc4` (O3–O4a, 1.7 yr) | 155 | 43 [6, 143] | 54 [21, 109] | 26 [23, 30] |

Rates in Gpc⁻³ yr⁻¹, median [90%]. Each is compared with the LVK model closest to it, not with the headline LVK intervals (the union of two models): the uniform BNS with the *Simple Uniform BNS* of [GWTC-4.0](https://arxiv.org/abs/2508.18083) (13–170); the fixed Power Law + Peak BBH at z = 0.2 with the BBH-only *Broken Power Law + 2 Peaks* of GWTC-4.0 (29 [22.5, 37.5]) and *Default BBH* of [GWTC-5.0](https://arxiv.org/abs/2605.27226) (30 [25, 37]), at whose low edge it sits. The fixed NSBH model has no LVK counterpart. Model by model: [rates](https://danielsentenac.github.io/gwtc_analysis/modes/rates/#comparison-with-the-lvk-model-by-model).

### `hubble_constant`: Hubble Constant From The BBH Mass Spectrum

`hubble_constant` measures H₀ by four methods, `--method spectral` (default), `dark` (with a galaxy catalog built by `galaxy_catalog`), `bright` (an event with an identified host, [below](#hubble_constant---method-bright-hubble-constant-from-an-identified-host)) and `joint` (the product of independent results). This section is about the **spectral-siren** method. Each event gives its luminosity distance D_L and its detector-frame masses m_det = m_src (1+z), but not its redshift. The redshift comes from the population: for a trial H₀, every D_L gives a z and every m_det a source-frame mass, and only the right H₀ makes the events near and far fall on one distance-independent mass distribution. The *Power Law + Peak* (PLP) mass model and the Madau–Dickinson rate evolution are therefore fitted together with H₀ (flat ΛCDM, Ω_m = 0.3065), with the hierarchical likelihood of [icarogw](https://github.com/icarogw-developers/icarogw) and bilby/dynesty. Selection effects are corrected with the LVK search-sensitivity injections.

The default setup reproduces the spectral-siren measurements of the [GWTC-4.0 cosmology paper](https://arxiv.org/abs/2509.04348) (published version v3): H₀ = 105.5 (+46.4 / −35.8) km/s/Mpc with the *Power Law + Peak* mass model (`--mass-model plp`, the default) and 72.3 (+42.5 / −25.6) km/s/Mpc with the *Multi Peak* model (`--mass-model mltp`: a power law and two Gaussian peaks, found near 10 and 30 M☉ in the reproduction run; the paper's 8.9 and 26.6 M☉ are the FullPop-4.0 values, reproduced at 9.0 and 26.7 M☉). With *FullPop-4.0*, the paper's fiducial population of all compact binaries (`--mass-model fullpop4`, 141 events, GW170817 kept for the bright siren), it gives 75.1 (+25.8 / −19.2) km/s/Mpc against the published 72.9 (+21.9 / −18.8). Use one work directory per mass model. The setup:

- **Catalogs** (`--catalogs`): events and injections restricted to the observing runs of the selected catalogs; by default all the runs of `--sensitivity-release` (`gwtc4`: O1–O4a, the published analysis; `gwtc5`: O1–O4b, compared with the GWTC-5.0 cosmology paper, MLTP 71.0 (+21.0 / −17.5) km/s/Mpc).
- **Events**: BBHs of O1–O4a from the GWOSC confident and marginal lists, lowest FAR at most 0.25/yr (`--far-threshold`; the published FARs are rounded, so they are compared inclusively), both source-frame masses above 3 M☉ (`--min-mass`), GW231123 and GW200105 left out (`--exclude`): 137 events, as in the paper.
- **PE samples**: from the Zenodo PE releases, `C01:IMRPhenomXPHM` up to O3 and `C00:IMRPhenomXPHM-SpinTaylor` in O4a, reduced to (m1_det, m2_det, D_L). The PE distance prior of each event is read from its file (D_L² up to O3, uniform in source-frame comoving volume in O4a) and divided out.
- **Injections** (`--sensitivity-release`): `gwtc4` (default), the GWTC-4.0 semi-analytic O1+O2 + real O3+O4a mixture ([Zenodo 16740128](https://zenodo.org/records/16740128)), found when the semi-analytic SNR exceeds 10 (`--snr-threshold`) or the lowest search FAR is below the threshold; `gwtc5` adds GWTC-5.0 and O4b ([Zenodo 19500052](https://zenodo.org/records/19500052)) and is not yet validated against a published result.
- **Priors**: those of the paper (Tables 3 to 6), H₀ uniform in [10, 200] km/s/Mpc; with `--sensitivity-release gwtc5`, those of the GWTC-5.0 paper; with `gwtc6`, those of the GWTC-6.0 paper for FullPop-4.0.

The work is split into stages (`--stages`, all by default), sharing `--workdir`:

| Stage | Does | Cost |
|---|---|---|
| `prepare` | selects the events, downloads their PE files (restartable; only the extracted samples are kept in `--pe-cache` unless `--keep-pe-files`), prepares the injections → `inputs.h5`, `events.tsv` | ~35 GB of downloads the first time |
| `sample` | with `--inj-fraction auto` (default), first a probe (a few minutes) that chooses the fastest reliable subset of the injections; then one dynesty run per `--seeds` value (`--mass-model`, `--nlive`, `--npool`, `--naccept`, `--pe-samples`), `--parallel` of them at a time on this machine (logs in `<workdir>/logs`); resumable from its checkpoint | hours per run |
| `combine` | merges the runs → `posterior.tsv`, `corner.png`, `summary.json`, with the effective numbers of injections and PE samples over the posterior (icarogw's stability criteria) | minutes |
| `reweight` | when the runs used a subset of the injections, reweights their posterior to all of them (importance weights exp(ln L_all − ln L_runs)) → `posterior_reweighted.tsv`, with the effective sample size in `summary.json` | minutes to an hour |
| `report` | `--out-report` (HTML) and `--out-summary` (TSV of the posterior quantiles) | seconds |

**icarogw.** `gwtc_analysis/h0_icarogw.py` is a driver of icarogw, not a modified copy: icarogw is used as installed, through its public API. icarogw provides the hierarchical likelihood (PE and injection reweighting, selection term, scale-free rate marginalisation, effective-sample-size checks), the population models (`massprior_PowerLawPeak` or `massprior_MultiPeak` with the `m1m2_conditioned_lowpass` smoothing, or `m1m2_paired_massratio_bplmulti_dip` for FullPop-4.0, `rateevolution_Madau`, `FlatLambdaCDM_wrap`, combined by `CBC_vanilla_rate`, or `CBC_catalog_vanilla_rate` with a galaxy catalog) and the detector-frame conversion for each trial H₀. The driver reads `inputs.h5` into icarogw's `posterior_samples` and `injections` objects, chooses the model components and the priors (Tables 3 to 6 of the paper), runs bilby/dynesty, merges the runs and computes the diagnostics with icarogw's own methods. The analysis choices made here, outside icarogw, are the input preparation in `hubble_constant.py` (event selection, PE distance prior read from each file, injection draw density carried to the detector frame with the spin part divided out and the mixture weights applied) and three settings of the driver: at least 10 effective PE samples per event (the paper's choice; the default of icarogw's likelihood class is 20), at least 4 × N_events effective injections (icarogw's default), and the `--inj-fraction` subset of the injections.

Only the `sample`, `combine` and `reweight` stages need icarogw; `prepare` and `report` run in the gwtc_analysis environment. icarogw needs Python ≥ 3.12, so it usually has its own environment; pass its interpreter with `--icarogw-python` (default: the interpreter running gwtc_analysis; the mode stops with an error before sampling if icarogw or bilby cannot be imported there). The stages run `h0_icarogw.py` with it, in CPU mode (a `config.py` with `CUPY=False` in the work directory) and with the environment's `lib/` on `LD_LIBRARY_PATH` (for its `libstdc++`). icarogw is not on PyPI; an installation that works:

```bash
conda create -n icarogw python=3.12
conda activate icarogw
export TMPDIR=~/tmp                                                  # the torch wheels are large
pip install torch --index-url https://download.pytorch.org/whl/cpu   # CPU torch first, not the CUDA build
pip install git+https://github.com/icarogw-developers/icarogw.git
```

If other packages in that environment need an older numpy (e.g. ligo.skymap), pin it (`numpy==2.1.1 scipy==1.14.1` worked).

```bash
# prepare in the gwtc_analysis environment, then 4 runs, 2 at a time with 2 processes each, and the report
gwtc_analysis hubble_constant --stages prepare
gwtc_analysis hubble_constant --stages sample combine reweight report \
    --icarogw-python ~/.conda/envs/icarogw/bin/python --seeds 1 2 3 4 --parallel 2 --npool 2
```

**Seeds.** Each seed is an independent dynesty run (`result/<model>_seed<N>_result.json`, with `<model>` = `plp`, `mltp` or `fullpop4`); `combine` merges all the finished ones, weighted by their evidence. All runs sample the same likelihood: the PE samples are shuffled once in `prepare` and the injection subset is drawn with a fixed seed, and `run_settings.json` refuses runs with other `--mass-model`, `--nlive`, `--pe-samples` or `--inj-fraction` values in the same work directory. Launching again resumes the interrupted runs from their checkpoint and skips the finished ones. A lock file (`result/<model>_seed<N>.lock`) prevents the same seed from running twice at once; interrupting the launcher (Ctrl-C) stops its runs after they write their checkpoint.

**`--npool` and `--parallel`.** Nearly all the time of a run goes into likelihood evaluations. At each iteration dynesty replaces the live point of lowest likelihood L_min by a new point with L > L_min, found by a random walk (about `--naccept` accepted steps, one likelihood evaluation per step) from another live point. With `--npool N`, bilby starts N worker processes, each holding a copy of the likelihood, and dynesty runs N such walks at the same time; their new points replace the next N worst points. The walks all start from the same L_min, so some of their points are no longer good enough when used: N workers give less than N times the speed. `--npool` makes one seed finish sooner without changing its result; `--parallel` runs several seeds at the same time. The machine then runs `--parallel` × `--npool` processes, which should not exceed its number of CPUs, and each of them holds the likelihood data in memory. For the same CPUs, several seeds with few workers each use the machine better than one seed with many workers.

| Machine | Suggested settings |
|---|---|
| 4 CPUs, 8 GB (laptop) | `--parallel 1 --npool 4`, or `--parallel 2 --npool 2` if memory allows |
| 8 CPUs, 16 GB | `--parallel 2 --npool 4` |

**How many seeds?** The seeds do not change the physics: they set how precisely the sampler describes the posterior. They serve two purposes:

1. **Checking that the runs agree** (at least 2 seeds). The evidences ln Z of the runs should agree within their quoted errors (about 0.4), and so should their H₀ intervals. Runs that disagree beyond their errors are not fixed by more seeds but by more live points (`--nlive`).
2. **Precision of the quoted numbers.** One run of 100 live points gives about 560 posterior samples, so its median wanders. In the 10 runs of the reproduction above, the per-run H₀ medians range from 111.7 to 126.1 km/s/Mpc (standard deviation 4.8), and the ln Z values have a standard deviation of 0.32, consistent with their errors. Combining N runs divides the scatter by about √N:

| Seeds (100 live points) | Uncertainty on the H₀ median | Relative to the posterior width (±40) |
|---|---|---|
| 1 | ±4.8 km/s/Mpc | 12% |
| 4 | ±2.4 km/s/Mpc | 6% |
| 10 | ±1.5 km/s/Mpc | 4% |

The PLP posterior is broad, so 3–5 seeds give the result to two significant digits; 10 seeds allow a comparison with a published value at the level of a few km/s/Mpc. The error is a fixed fraction of the posterior width, so the same numbers of seeds hold for narrower posteriors. Fewer runs with more live points are equivalent: 10 runs of 100 live points give about as many samples as one run of about 1000, but small runs can be spread over machines and interrupted, and each explores less carefully, which makes the agreement check more important.

| Purpose | Settings |
|---|---|
| Quick look | 2 seeds |
| Result to report | 4–5 seeds, or 2 seeds with `--nlive 500` |
| Precise comparison with a paper | about 10 seeds |

Runs can be spread over several machines that share the work directory: start `python gwtc_analysis/h0_icarogw.py run --workdir DIR --seed N --mass-model M` with the icarogw interpreter on each (the same `--mass-model`, `--prior-set`, `--pe-samples` and `--inj-fraction` for every seed: the runner has its own defaults, `plp`, `gwtc4`, 1500 and 0.1), then run the `combine`, `reweight` and `report` stages once.

**Without icarogw on the local machine.** `h0_icarogw.py` only needs numpy, h5py, icarogw and bilby, so the sampling can run on another machine that has icarogw (e.g. a computing cluster):

1. locally: `hubble_constant --stages prepare --workdir DIR`, then copy `DIR/inputs.h5` (about 45 MB) and `gwtc_analysis/h0_icarogw.py` to a work directory on the remote machine;
2. remotely, with the icarogw interpreter (and `LD_LIBRARY_PATH=<env>/lib` if needed): `python h0_icarogw.py run --workdir RDIR --seed N --mass-model M --prior-set P --inj-fraction 1` for each seed, then `python h0_icarogw.py combine --workdir RDIR`. With a subset of the injections (`--inj-fraction 0.1`), correct it with `reweight --workdir RDIR --chunk 0 --nchunks 1` and `reweight-merge --workdir RDIR` (the subset alone biases H₀ by about +13 km/s/Mpc);
3. locally: copy `RDIR/summary.json`, `RDIR/posterior.tsv` (and `posterior_reweighted.tsv`) and `RDIR/corner.png` (a few MB) back into `DIR`, which still holds `events.tsv`, and run `hubble_constant --stages report --workdir DIR`.

With 8 runs of 100 live points on the paper's 137 events, sampled with 10% of the found injections and 1500 PE samples per event, then reweighted to all the injections and all 5000 PE samples, the result is H₀ = 107.6 (+45.6 / −35.2) km/s/Mpc [68%], 90%: 57.0–178.4, and μ_g = 28.4 (+3.9 / −4.3) M☉ (PLP), against 105.5 (+46.4 / −35.8), 90%: 50.5–176.1, and 28.3 (+4.1 / −4.4) M☉ in the published paper; MLTP gives 81.6 (+41.0 / −26.0) against 72.3 (+42.5 / −25.6). Combined with GW170817 (`--method joint`), they give 80.2 (+22.5 / −12.1) and 75.4 (+17.5 / −9.1), against 80.6 (+21.8 / −13.2) and 73.6 (+15.5 / −9.2). Without the reweighting, the 10% subset alone shifts H₀ by about +13 km/s/Mpc for PLP (128.0 against 114.6) and +10 for MLTP (94.3 against 83.7): a subset estimates the detectable fraction without bias, but its Monte Carlo noise, raised to the power N = 136 in the likelihood, tilts the posterior. This is why `--inj-fraction auto` (the default) probes the subsets before sampling and reweights afterwards; `--inj-fraction 1` samples with all the injections, as the paper does. The PE samples matter too: with 1500 per event, their choice moves H₀ by up to about 8 km/s/Mpc, and all 5000 lower the PLP value by 7. H₀ is strongly anti-correlated with μ_g, and the upper part of its interval depends on the prior bound of 200 km/s/Mpc. The lower peak of MLTP, near 9–10 M☉ (σ ≈ 1 M☉ in the run), is a much sharper feature than the ~28–30 M☉ bump, hence its tighter and lower H₀. FullPop-4.0 (seven runs of 100 live points, 141 events, reweighted to all the injections and 5000 PE samples) gives 75.1 (+25.8 / −19.2) km/s/Mpc, 90%: 44.6–125.3, against 72.9 (+21.9 / −18.8), 90%: 44.0–111.9, in the paper: the same lower end, a longer upper tail (74.4, 90%: 44.4–122.9, with 1500 PE samples).

### `hubble_constant --method bright`: Hubble Constant From An Identified Host

`hubble_constant --method bright` measures H₀ with the **bright-siren** method: the luminosity distance of an event from the GW signal alone, at the sky position of its counterpart, against the Hubble-flow redshift of its host, with d_L = (c/H₀) D(z) in flat ΛCDM (Ω_m = 0.3065). The likelihood marginalizes over the true redshift with a population uniform in comoving volume, divides out the PE distance prior recorded in the file, and corrects for selection effects. It runs in seconds. `--method joint` multiplies it with the spectral or dark siren.

```bash
gwtc_analysis hubble_constant --method bright                          # GW170817 and NGC 4993
gwtc_analysis hubble_constant --method bright --viewing-angle 20 3     # with the viewing angle of the radio jet
gwtc_analysis hubble_constant --method bright --event GW190521         # candidate AGN flare ZTF19abanrhr
gwtc_analysis hubble_constant --method joint --inputs hubble_constant_bright hubble_constant_spectral
```

| Event | Host | Selection term | H₀ (km/s/Mpc): maximum a posteriori, 68% |
|---|---|---|---|
| GW170817, LowSpin | NGC 4993: v_H = 3327 − 310 = 3017 ± 166 km/s ([LVK 2017](https://arxiv.org/abs/1710.05835)) | euclidean, β ∝ H₀³ | 69.8 (+23.6 / −8.2) |
| GW170817, HighSpin | | | 69.4 (+14.8 / −7.4) |
| GW170817, published (2017 distance) | | | 70.0 (+12.0 / −8.0) |
| GW170817, viewing angle 20 ± 3° (radio jet, [Hotokezaka et al. 2019](https://arxiv.org/abs/1806.10596): 70.3 (+5.3 / −5.0)) | | | 68.2 (+4.7 / −4.4) |
| GW170817 × spectral siren (Power Law + Peak), `--method joint` | | | 71.7 (+22.3 / −8.0) |
| GW170817 × dark siren (Power Law + Peak, GLADE+ K), `--method joint` | | | 73.2 (+24.2 / −8.4) |
| GW190521, IMRPhenomXPHM | **candidate** AGN flare at z = 0.438 ([Graham et al. 2020](https://arxiv.org/abs/2006.14122)) | O3a injections, BBH population | 32.9 (+115.6 / −4.6), bimodal; dominated by the mass model (the primary lies beyond its 87 M☉) |

- **Selection term** (`--selection`, `auto` by default):
  - **nearby events** (z < 0.05): GW-limited detection, β ∝ H₀³. This cancels the volume factor and gives the LVK 2017 formula p(H₀) ∝ Σᵢ N(v_H; H₀ dᵢ, σ).
  - **distant events:** β is computed from the LVK sensitivity injections of the event's run, reweighted at each trial H₀ to the population of its class.
- **Population** (`--population`): `volume` (default), sources uniform in comoving volume and source-frame time; with the injection selection the mass model of the class (Power Law + Peak for black holes, uniform 1–2.5 M☉ for neutron stars) weights both the PE samples and the selection. `fullpop4`: the FullPop-4.0 masses and Madau–Dickinson rate at the GWTC-4.0 medians, as the GWTC-4.0 reanalysis of GW170817.
- **Other options:** `--event`, or any PE-release event with `--ra --dec --redshift`; `--pe-label`, `--pe-file`, `--pe-distance-prior`, `--sky-radius`, `--viewing-angle`, `--v-recession`/`--v-peculiar`, `--counterpart-class`, `--sensitivity-release`, `--h0-range`.
- **GW170817:** the upper side of its interval is wider than published because the public GWTC-1 distance has a longer low-distance tail, from the distance–inclination degeneracy; an independent constraint on the viewing angle (`--viewing-angle MEAN SIGMA`) removes it. Its samples come from the [unofficial bundle](#build_unofficial_pe-unofficial-bundle-workflow), whose sky position is fixed to AT2017gfo.
- **GW190521:** the association with ZTF19abanrhr is not established; [Ashton et al. 2021](https://arxiv.org/abs/2009.12346) find odds between 1 and 12 in favour of a common source, depending on the waveform model. The report gives H₀ *if* the flare is the counterpart.
- **Validation:** mock bright sirens (simulated detections at z ≈ 0.5 with a known H₀) check the analysis. It recovers H₀ = 70 to within its uncertainty with the selection term, against a 3σ bias without it, and passes a P–P coverage test.
- **Joint posterior:** `--method joint --inputs` takes `hubble_constant` work directories (or TSVs); the posteriors multiply (same flat prior 10–200 km/s/Mpc). The inputs are checked to be independent: at most one spectral or dark siren, no event in two inputs.

Method, validation and options: [bright siren](https://danielsentenac.github.io/gwtc_analysis/modes/hubble-constant-bright/) in the documentation.

### `counterpart`: Electromagnetic Counterpart In The GW Posterior

`counterpart` shows where a counterpart and its host sit in the GW posterior of an event: the searched probability of its position (from the LVK sky map, else the PE samples), the distance along its line of sight against the distance of the host redshift for Planck and SH0ES H₀, the viewing angle and the distance–inclination degeneracy, and, with `--viewing-angle`, an independent constraint on the angle.

```bash
gwtc_analysis counterpart                          # GW170817 and AT2017gfo
gwtc_analysis counterpart --event GW190521         # ZTF19abanrhr: searched probability 0.64
```

Details: [counterpart](https://danielsentenac.github.io/gwtc_analysis/modes/counterpart/) in the documentation.

### `area_law`: Hawking's Area Law With GW250114

`area_law` tests Hawking's area law, A_f ≥ A₁ + A₂, with GW250114 (network SNR 80), from the LVK data release of its discovery paper ([Zenodo 16877102](https://zenodo.org/records/16877102), [arXiv:2509.08054](https://arxiv.org/abs/2509.08054)). The Kerr horizon area is A = 8π (GM/c²)² (1 + √(1 − χ²)).

- **The two sides come from different parts of the signal:** the initial areas from parameter estimation on the data truncated before the peak, and the remnant area from fits of the ringdown quasinormal modes, which use the Kerr spectrum alone. The full-signal PE, whose remnant comes from fits to numerical relativity, obeys the law by construction; `--with-imr` shows it only for comparison.
- **Result:** A_f > A_i at 4.45σ (published 4.4σ) for a truncation 40 M before the peak; at least 3.36σ over all the truncations (3.4σ); above 5σ from −10 M (−10 M); 3.63σ with the overtone from 6 M_f (3.6σ). (A_f − A_i)/A_i = 0.73 (90%: 0.41–1.16).
- **Only GW250114** has a public release of inspiral-only and ringdown-only analyses.

```bash
gwtc_analysis area_law               # downloads 114 MB once
```

### `stochastic`: Predicted Compact-Binary Background

`stochastic` predicts the gravitational-wave background of the compact binaries too faint to be detected one by one, Ω_GW(f) = f/(ρ_c c²) ∫ dz R(z) ⟨dE/df_s⟩(f(1+z)) / [(1+z) H(z)], and compares it with the upper limits of the stochastic searches.

- **BBH:** the Power Law + Peak or Multi Peak masses and the Madau–Dickinson rate shape of each draw of a spectral-siren posterior (`hubble_constant`), normalized to the BBH rate at z = 0.2 of the `rates` mode, with the inspiral–merger–ringdown spectrum of Ajith et al. 2008. Beyond the farthest detected events (z ≈ 1) the rate follows the star-formation history (`--high-z sfr`, default) or the fitted shape, there the prior's (`--high-z posterior`).
- **BNS, NSBH:** the local rates of `rates`, the star-formation history, the inspiral spectrum up to the ISCO.
- **Result (GWTC-4.0 posterior, rates of the `gwtc5` release):** Ω_GW(25 Hz) = 7.5 × 10⁻¹⁰ (90%: 5.3–12.0 × 10⁻¹⁰), BBH 5.9 × 10⁻¹⁰. The LVK prediction from GWTC-5.0 is 6.3 (+5.0 / −2.2) × 10⁻¹⁰, and the upper limit from the data through April 2025 is 2.0 × 10⁻⁹ ([arXiv:2608.23477](https://arxiv.org/abs/2608.23477)): a factor 2.7 below detection.

```bash
gwtc_analysis rates --out-rates merger_rates.tsv
gwtc_analysis stochastic --spectral-posterior hubble_constant_spectral --rates merger_rates.tsv
```

The `hubble_constant` report now also plots the fitted merger-rate evolution R(z)/R(0) against the star-formation history, and the `parameters_estimation` report summarizes the remnant (final mass and spin, radiated energy, peak luminosity) of every label.

### `neutron_star_eos`: Joint Neutron-Star Equation Of State

`neutron_star_eos` constrains the equation of state of neutron-star matter with GW170817 and GW190425 together. All neutron stars share one equation of state, so the tidal deformabilities of the four stars follow one curve, Λ(m) = Λ₁.₄ (m / 1.4 M☉)⁻⁶ ([De et al. 2018](https://arxiv.org/abs/1804.08583)). The likelihood of Λ₁.₄ is built from each event's PE samples of the measured combination Λ̃, with the PE priors on Λ divided out exactly; the events multiply. The radius follows from Λ₁.₄ = 2.88 × 10⁻⁶ (R₁.₄/km)^7.5 ([Annala et al. 2018](https://arxiv.org/abs/1711.02644)).

| Analysis (low-spin priors) | Λ₁.₄, median (90%) | R₁.₄ (km) |
|---|---|---|
| GW170817 | 216 (80–628) | 11.2 (9.8–12.9) |
| GW190425 | 628 (109–1783) | 12.9 (10.2–14.9) |
| **joint** | **241 (97–631)** | **11.4 (10.1–12.9)** |
| GW170817, LVK 2018 | 190 (70–580) | |

```bash
gwtc_analysis neutron_star_eos
```

### `spin_population`: BBH Effective-Spin Population

`spin_population` infers the distribution of the effective spin χ_eff of the binary black holes, and its correlation with the mass ratio q, hierarchically over the 137 events of the `hubble_constant` selection, with the LVK search-sensitivity injections for the selection effects. The model is χ_eff | q ~ N(μ₀ + α (q − 0.5), σ) on [−1, 1] ([Callister et al. 2021](https://arxiv.org/abs/2106.00521); `--no-correlation` for α = 0), with the other spin components isotropic and the masses and redshifts of the `rates` population.

| Parameter (GWTC-4.0 setup) | Median (90%) |
|---|---|
| μ₀, mean χ_eff at q = 0.5 | 0.165 (0.095–0.225) |
| σ | 0.079 (0.068–0.100) |
| α, slope with q | −0.39 (−0.56 to −0.18), P(α < 0) = 0.998 |
| fraction with χ_eff < 0 | 0.39 (0.30–0.48) over the astrophysical mass ratios (Power Law + Peak); GWTC-4.0: 0.24–0.42 |

Unequal-mass binaries have larger effective spins, as Callister et al. found; [GWTC-4.0](https://arxiv.org/abs/2508.18083) also finds evidence for a χ_eff–q correlation. A run takes about 30 minutes.

```bash
gwtc_analysis spin_population                    # PE files from Zenodo
gwtc_analysis spin_population --data-repo s3      # from the MinIO mirror (faster), deleted after extraction
```

### `lens_pairs`: Strongly Lensed Pairs

`lens_pairs` tests every pair of binary black holes for being two lensed images of one merger: the same detector-frame masses, spins and sky position, a delay typical of galaxy lenses. The statistic is the posterior-overlap Bayes factor ([Haris et al. 2018](https://arxiv.org/abs/1807.07062)) times the ratio of the delay densities of galaxy-lensed (isothermal lenses) and unrelated pairs, and the false-positive probability of a pair is its rank among all the pairs. It is the tier-1 screen of the LVK lensing searches: a flagged pair is a candidate for joint parameter estimation, not a detection.

- **Validation (O4a):** the 84 binary black holes and 3486 pairs of the LVK GWTC-4.0 search ([arXiv:2512.16347](https://arxiv.org/abs/2512.16347)); the same top pair, the LVK's five highest pairs in the first six, 28 of their 38 pairs flagged at FPP < 1 %, and their time-delay factor reproduced (rank correlation 1.000).

```bash
gwtc_analysis lens_pairs                                   # O4a, as the LVK
gwtc_analysis lens_pairs --catalogs ALL --data-repo s3     # every run
```

### `parameters_estimation`: Shared Defaults And Overrides

The `parameters_estimation` workflow now separates shared plotting defaults from
per-product overrides.

- Shared defaults apply to both the whitened overlay and the q-transform:
  `--start`, `--stop`, `--fmin`, `--fmax`
- Overlay-only overrides affect only the whitened waveform overlay:
  `--overlay-start`, `--overlay-stop`, `--overlay-fmin`, `--overlay-fmax`
- Q-transform-only overrides affect only the time-frequency panel:
  `--q-start`, `--q-stop`, `--q-fmin`, `--q-fmax`, `--q-fscale {linear,log}`

If an override is omitted, the corresponding shared default is used.

When the posterior is BNS-like (median `chirp_mass` < 5 M☉), the workflow
automatically switches the overlay and q-transform windows to a BNS profile
(overlay 0.2 s on each side of the merger, 20–300 Hz; q-transform from 2 s before to 1 s after, 50–1000 Hz) for any parameter you did **not** set
explicitly on the CLI (`--start`, `--stop`, `--fmin`, `--fmax`, or an `--overlay-*` / `--q-*` value).

### `parameters_estimation`: Higher multipoles and precession

From GWTC-4.0 on, the PE samples store the network SNR of the (3,3), (4,4) and (2,1) multipoles beyond the (2,2) one ([Mills & Fairhurst 2021](https://arxiv.org/abs/2007.04313)) and the precession SNR ρ_p ([Fairhurst et al. 2020](https://arxiv.org/abs/1908.05707)). The report summarizes them for every label of the file:

- the median and 90% interval of each SNR, written to `<event>_multipoles_precession.tsv`, and a plot of the selected label's posteriors;
- a comparison with noise alone: without the effect, ρ follows a Rayleigh distribution, with P(ρ > 2.1) = 11% and P(ρ > 3) = 1%. Medians ≥ 3 count as clear evidence and 2.1–3 as a hint;
- a note when the waveform models disagree.

GW231123, for example, shows a clear (4,4) multipole with the default `C00:Mixed` label, but its (3,3) SNR ranges from 2.1 to 10.5 across the waveform models. The GWTC-1 to GWTC-3 files do not store these SNRs, and the report says so.

### `parameters_estimation`: Matched-filter SNR

For each detector present in the PE file, the workflow also produces a
**matched-filter SNR** time series `|ρ(t)|`: the maximum-likelihood projected
waveform is matched-filtered against the detector strain, and the peak should
sit at the coalescence time and rise to the detector's recovered SNR.

- The strain is conditioned the canonical PyCBC way before filtering (high-pass
  at 15 Hz, resampled to a 2048 Hz grid, edges cropped of filter transients), so
  the off-source `|ρ(t)|` has unit-scale RMS (~0.7). A normalization guard warns
  if it strays from that range.
- **Long (BNS-like) templates.** When the template is longer than the strain fetched
  for the plots, up to ±512 s of strain are fetched for the filter; if that fails,
  the matched-filter SNR is skipped with a warning and the other plots are still
  produced. A single maximum-likelihood template can still lose part of the SNR
  over thousands of inspiral cycles (a search uses a template bank).
- The filter uses the full band of the conditioned data (to 1024 Hz), not the
  overlay's display band.

### `build_unofficial_pe`: Unofficial Bundle Workflow

For supported special-case events such as `GW170817`, `build_unofficial_pe`
creates a PESummary-compatible `PEDataRelease` bundle from locally cached source
products such as posterior samples, PSDs, and skymaps.

- `GW170817` is reconstructed from public GWTC-1 releases only, downloaded into
  `~/.gwcache` the first time they are needed:

  | Product | DCC release | File |
  |---|---|---|
  | Posterior samples (IMRPhenomPv2_NRTidal, low and high spin) | [LIGO-P1800370](https://dcc.ligo.org/LIGO-P1800370/public) | `GW170817_GWTC-1.hdf5` |
  | PSDs (H1, L1, V1) | [LIGO-P1900011](https://dcc.ligo.org/LIGO-P1900011/public) | `GWTC1_GW170817_PSDs.dat` |
  | Calibration uncertainty envelopes | [LIGO-P1900040](https://dcc.ligo.org/LIGO-P1900040/public) | `GWTC1_GW170817_CalEnv/GWTC1_GW170817_{H,L,V}_CalEnv.txt` |
  | Skymap | [LIGO-P1800381](https://dcc.ligo.org/LIGO-P1800381/public) | `GW170817_skymap.fits.gz` |

- The public samples carry no polarization, phase, coalescence time or
  likelihood. The builder draws `psi` and `phase` from their priors, sets
  `geocent_time` to the trigger time and derives a synthetic ranking
  `log_likelihood`. For the sample it ranks first (the "maxL" sample used by the
  strain overlay), it then fits `geocent_time`, `phase` and `psi` to the GWOSC
  strain by maximizing the coherent network likelihood with the public PSDs,
  keeping the intrinsic parameters and sky position. The build log reports the
  recovered matched-filter SNRs (about H1 18, L1 25, network 31 for GW170817).
  All other samples keep their prior-drawn extrinsic values.
- Detector arrival times (`H1_time`, `L1_time`, `V1_time`) are derived from
  `geocent_time`, `ra` and `dec` with LAL detector delays.
- If a source file is missing and cannot be downloaded, the bundle is not built
  and strain overlays will not proceed from this special-case path. The strain
  fit needs network access to GWOSC; if it fails, the bundle is still built and
  the log warns that the overlay will not be coherent.
- The built bundle is cached with a recipe fingerprint
  (`<bundle>.recipe.json`); it is rebuilt when the recipe or a source file changes.

- Use `gwtc_analysis build_unofficial_pe --src-name GW170817` to
  build or reuse the cached unofficial bundle explicitly.
- Use `--force` to rebuild the bundle even if the cached output is up to date.
- `parameters_estimation` keeps its transparent fallback for supported special
  cases, but the explicit builder is the recommended way to prepare an uploadable
  bundle for S3 or local inspection.

### `parameters_estimation`: Missing PSDs and skymaps in official releases

A few official PE files ship without noise PSDs (empty `psds` groups) or
skymaps. The strain overlay needs a PSD to whiten the data, so the policy is:
if a PE label has no PSD (or no skymap), the event is looked up in a registry of
public supplementary releases (`gwtc_analysis/pe_supplements.py`), usually the
data release of the event's discovery paper, and the missing product is taken
from there and attached to every label that lacks one. Only the PSD group is
read (over HTTP range requests where the server allows it), and the result is
cached in `~/.gwcache/psd_supplements`. The log names the source and its caveat.

| Event | Missing in | Supplementary source | Caveat |
|---|---|---|---|
| `GW230529_181500` | GWTC-4.0 / 4.1 (PSDs and skymaps) | Discovery release, [Zenodo 10845779](https://zenodo.org/records/10845779) | L1 PSD identical in all 15 discovery runs |
| `GW190425_081805` | GWTC-2.1 (PSDs) | Discovery release, [LIGO-P2000026](https://dcc.ligo.org/LIGO-P2000026/public) | PSDs of the earlier LALInference analysis, not the GWTC-2.1 bilby ones |
| `GW200105_162426` | GWTC-3 v1/v2 (PSDs; fixed in v3) | Discovery release, [LIGO-P2100143](https://dcc.ligo.org/LIGO-P2100143/public) | Agree with the GWTC-3 v3 PSDs to ~2% median, mostly differing on lines |

Events with missing PSDs and no registered supplement are reported in the log,
and the overlay then whitens with a PSD estimated from the strain.

### Choosing `--pe-label` and `--waveform-engine`

The **parameter estimation** workflow distinguishes between **which PE label is used** (to read posteriors and metadata from the PE file) and **which waveform engine is requested** (to synthesize a time-domain signal for strain overlays).

**`--pe-label` (PE samples / posteriors)**

* Selects the PE label used to read posterior samples and associated metadata (e.g. `C00:Mixed`, `C00:IMRPhenomXPHM-SpinTaylor`, `C00:SEOBNRv5PHM`).
* If explicitly provided, this choice takes priority.

**`--waveform-engine` (waveform engine for strain overlay)**

* Selects the waveform generator used to build the time-domain waveform for strain overlays (engine name, e.g. `IMRPhenomXPHM`).
* This is an engine name and does not have to exactly match a PE label stored in the file.

---

#### Automatic label selection rules

1. **If `--pe-label` is explicitly provided**
   * That label is used for posterior plots.
   * The same label is also used as the source of PSDs and maximum-likelihood parameters for strain overlays.

2. **If `--pe-label` is *not* provided but `--waveform-engine` *is***
   * The tool selects the PE label whose waveform string best matches the requested engine by **substring match** on the PE label string (no hardcoded waveform mappings).
   * The selected label is then used consistently for posteriors, PSDs/detector lists, and maximum-likelihood parameters.

   Example:
   * `--waveform-engine IMRPhenomXPHM`
   * → selects `C00:IMRPhenomXPHM-SpinTaylor` if present in the PE file

3. **If neither option is provided**
   * The `Mixed` PE label is used for the posteriors (the plain `Cxx:Mixed` one when there are variants such as `Mixed:NSBH:*`).
   * The strain overlay needs a PSD, which the `Mixed` labels of the Zenodo releases do not carry: it then uses the `IMRPhenomXPHM` label (e.g. `C00:IMRPhenomXPHM-SpinTaylor`), else the first label with a PSD.
   * Files without a `Mixed` label (the GW170817 bundle) use their first label.

---

#### Waveform synthesis fallback

If the requested waveform engine cannot be instantiated (e.g. unsupported parameter range), the tool:

* logs a clear warning
* falls back to an alternative engine when possible
* explicitly reports both the requested and the actually used engine in the logs and plot titles

This ensures robustness while keeping model choices transparent.

### `parameters_estimation`: Tidal deformability of neutron stars

As the binary spirals in, each neutron star is distorted by the tidal field of
its companion. How easily it deforms is measured by the dimensionless tidal
deformability

```text
Λ = (2/3) k₂ (R c² / G m)⁵
```

where k₂ is the Love number and R the radius. Λ is 0 for a black hole and of
order 100–1000 for a 1.4 M☉ neutron star. Through the R⁵ factor it depends
steeply on the equation of state (EOS).

The deformation drains orbital energy and speeds up the end of the inspiral.
This adds a phase term at 5PN order, mostly above a few hundred Hz. The data
therefore constrain mainly one mass-weighted combination,

```text
Λ̃ = (16/13) [(m₁ + 12 m₂) m₁⁴ Λ₁ + (m₂ + 12 m₁) m₂⁴ Λ₂] / (m₁ + m₂)⁵
```

(`lambda_tilde`), while the second combination, δΛ̃ (`delta_lambda`), is
essentially unconstrained.

**Tidal samples are only in the tidal-waveform labels.** The default `Mixed`
label of BNS and NSBH events carries no tidal parameters, so select a tidal
label explicitly with `--pe-label`. Those labels provide `lambda_1`, `lambda_2`,
`lambda_tilde` and `delta_lambda`:

```bash
gwtc_analysis parameters_estimation --src-name GW170817 \
  --pe-label C02:IMRPhenomPv2_NRTidal-LowSpin \
  --pe-vars lambda_tilde delta_lambda lambda_1 lambda_2 \
  --pe-pairs lambda_1:lambda_2 chi_eff:lambda_tilde mass_ratio:lambda_tilde
```

The log lists the labels available in the PE file, and the report flags any
requested variable that the selected label does not have.

| Event | Tidal labels | Λ̃: median, 90% upper bound |
|---|---|---|
| `GW170817` (BNS, [unofficial bundle](#build_unofficial_pe-unofficial-bundle-workflow)) | `C02:IMRPhenomPv2_NRTidal-LowSpin`, `-HighSpin` | 406, ≤ 793 (low spin); 328, ≤ 746 (high spin) |
| `GW190425_081805` (BNS) | `C01:IMRPhenomPv2_NRTidal:LowSpin`, `:HighSpin` | 398, ≤ 1247 (low spin); 986, ≤ 2063 (high spin) |
| `GW200105_162426`, `GW200115_042309` (NSBH) | `C01:IMRPhenomNSBH:*`, `C01:SEOBNRv4_ROM_NRTidalv2_NSBH:*` (GW200115 also `C01:Mixed:NSBH:*`) | Λ₂ uninformative (see below) |
| `GW230529_181500` (NSBH, mass-gap primary) | `C00:IMRPhenomNSBH`, `C00:SEOBNRv4_ROM_NRTidalv2_NSBH`, `C00:IMRPhenomPv2_NRTidalv2` | Λ₂ uninformative |

Values are computed from the posterior samples the tool reads. Only GW170817 has
enough high-frequency SNR for a real measurement: its Λ̃ rules out the stiffest
EOSs and points to radii of about 11–13 km for 1.4 M☉ stars. GW190425 was seen
essentially by one detector at lower SNR, so its bound is weak.

**NSBH events: read `lambda_2`, not `lambda_tilde`.** The NSBH models fix
Λ₁ = 0 for the black hole, and the heavy primary dominates the mass weighting,
so `lambda_tilde` comes out small (median ~20–150) *whatever the neutron star
is*. The informative quantity is `lambda_2`, and for these events it stays close
to its flat 0–5000 prior (median ~2500): the neutron star was swallowed without
measurable tidal disruption. `C00:IMRPhenomPv2_NRTidalv2` for GW230529 instead
treats both objects as neutron stars (Λ₁ ≠ 0).

**Spin and tides are correlated.** The tidal effect does not depend on spin
directly, but the measurement does:

- The aligned spin (`chi_eff`, entering at 1.5PN) is degenerate with the mass
  ratio. Λ depends steeply on mass, so a wider spin prior spreads q and hence
  Λ₁ and Λ₂. This is why LVK publishes a **LowSpin** prior (|χ| ≤ 0.05, like the
  Galactic double neutron stars) and a **HighSpin** prior (|χ| ≤ 0.89). Compare
  the two labels, and look at the `chi_eff:lambda_tilde` and
  `mass_ratio:lambda_tilde` pair plots.
- A spinning neutron star also has a spin-induced quadrupole moment (2PN), which
  depends on the EOS (κ = 1 for a black hole, ~2–14 for a neutron star). The
  waveform models tie it to Λ through quasi-universal Love–Q relations instead of
  fitting it separately.
- Tidal torques do not spin up the stars: viscosity is far too low for tidal
  locking, so the models assume irrotational stars.

BNS signals are long, so a run with the strain overlays takes several minutes
(about 7 min for GW170817).

---

## Testing

```bash
gwtc_analysis search_skymaps --catalogs GWTC-4 --ra-deg 265.0 --dec-deg -46.0 --prob 0.6 --data-repo s3
gwtc_analysis event_selection --catalogs GWTC-4
gwtc_analysis event_selection --catalogs ALL --preset hierarchical --out-plot hierarchical.png
gwtc_analysis catalog_statistics --catalogs GWTC-4 --data-repo s3
gwtc_analysis catalog_statistics --catalogs GWTC-5 --data-repo zenodo
gwtc_analysis build_unofficial_pe --src-name GW170817
gwtc_analysis hubble_constant --method bright
gwtc_analysis counterpart
gwtc_analysis area_law
gwtc_analysis lens_pairs --data-repo s3
gwtc_analysis rates --mass-model fullpop4
gwtc_analysis spin_population --data-repo s3
gwtc_analysis parameters_estimation --src-name GW231223_032836 --data-repo zenodo
gwtc_analysis parameters_estimation --src-name GW170817 --overlay-start 0.2 --overlay-stop 0.2 --overlay-fmax 1000 --q-start 2 --q-stop 2 --q-fmax 1000 --q-fscale log
```

---

## LIGO–Virgo–KAGRA (LVK)

- LIGO Scientific Collaboration: https://www.ligo.org
- Virgo Collaboration: https://www.virgo-gw.eu
- KAGRA Collaboration: https://gwcenter.icrr.u-tokyo.ac.jp/en

---

## Software Stack

- **GWpy** – detector strain handling and time-series analysis: https://gwpy.github.io
- **GWOSC** – public access to gravitational-wave data and metadata: https://gwosc.org
- **pesummary** – parameter-estimation posteriors handling and visualization: https://pesummary.readthedocs.io
- **ligo.skymap** – sky-localization map I/O and plotting: https://lscsoft.docs.ligo.org/ligo.skymap
- **icarogw** – hierarchical population likelihood and spectral-siren cosmology (`hubble_constant` mode): https://github.com/icarogw-developers/icarogw

---

## Acknowledgements

`gwtc_analysis` is developed as part of **ACME**, the [Astrophysics Centre for Multi-messenger studies in Europe](https://www.acme-astro.eu/).

This software is part of a project that has received funding from the European Union's Horizon Europe Research and innovation programme under Grant Agreement No 101131928.

<p>
  <a href="https://www.acme-astro.eu/"><img src="https://raw.githubusercontent.com/danielsentenac/gwtc_analysis/main/docs/img/acme_logo_dark.jpg" alt="ACME – Astrophysics Centre for Multimessenger studies in Europe" height="100"></a>
  &nbsp;&nbsp;
  <img src="https://raw.githubusercontent.com/danielsentenac/gwtc_analysis/main/docs/img/funded_by_eu.png" alt="Funded by the European Union" height="100">
</p>

Funded by the European Union. Views and opinions expressed are however those of the author(s) only and do not necessarily reflect those of the European Union or of the European Research Executive Agency (REA). Neither the European Union nor the granting authority can be held responsible for them.
