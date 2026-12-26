from __future__ import annotations

import argparse
import json
from typing import List, Optional

from .cli_defaults import (ALLOWED_CATALOGS, COUNTERPART_EVENTS as COUNTERPARTS, H0_DEFAULT_EXCLUDE,
                           H0_DEFAULT_MASS_MODEL, H0_DEFAULT_RELEASE, H0_MASS_MODELS, H0_SENSITIVITY_RELEASES,
                           H0_STAGES, LENS_DEFAULT_CATALOGS, MASS_GAP as SC_MASS_GAP, NS_EOS_EVENTS,
                           NS_MAX_MASS as SC_NS_MAX, PISN_GAP_MIN as SC_PISN_MIN, RATES_DEFAULT_RELEASE,
                           RATES_SENSITIVITY_RELEASES, SOURCE_PRESETS, EVENT_RUNS)
from .unofficial_pe import build_unofficial_pe_bundle, get_unofficial_pe_spec, list_unofficial_pe_specs
from .catalog_registry import DEFAULT_H0_RELEASE, catalog_help, catalog_runs_help, release_runs_help, update_help

DEFAULT_H0_RELEASE_TEXT = f"{DEFAULT_H0_RELEASE}: the published analysis"
from .data_repo import parse_zenodo_version, zenodo_catalogs
import sys
from pathlib import Path


def _format_allowed_catalogs() -> str:
    return ", ".join(ALLOWED_CATALOGS)


def _validate_catalogs(catalogs: list[str]) -> None:
    bad = [c for c in catalogs if c != "ALL" and c not in ALLOWED_CATALOGS]
    if bad:
        raise ValueError(
            "Unknown catalog(s): "
            + ", ".join(bad)
            + ". Allowed catalogs are: "
            + _format_allowed_catalogs()
        )


def _split_csv(s: str) -> List[str]:
    return [x.strip() for x in s.split(",") if x.strip()]


def _parse_catalogs(items: Optional[List[str]]) -> List[str]:
    """Parse catalogs passed as space-separated items, each item optionally comma-separated."""
    if not items:
        return []
    out: List[str] = []
    for it in items:
        out.extend(_split_csv(it))
    return out


def _parse_zenodo_versions(items: Optional[List[str]], data_repo: str,
                           any_repo: bool = False) -> Optional[dict[str, str]]:
    """Parse --zenodo-version CAT=VER items into {catalog: version}. `any_repo`: the mode chooses its files in the
    Zenodo listing whatever --data-repo (parameters_estimation), so the version applies to every repository."""
    if not items:
        return None
    # every repository serves the selected version (a mirror that lacks it falls back to Zenodo); only collections
    # staged by the Galaxy tool are taken as they are
    out: dict[str, str] = {}
    for it in _parse_catalogs(items):
        cat, sep, ver = it.partition("=")
        cat, ver = cat.strip(), ver.strip()
        if not sep or not cat or not ver:
            raise ValueError(f"Invalid --zenodo-version {it!r}: expected CATALOG=VERSION, e.g. GWTC-3=v2")
        if cat not in zenodo_catalogs():
            raise ValueError(
                f"No Zenodo release for catalog {cat!r} in --zenodo-version. "
                f"Catalogs with Zenodo releases: {', '.join(zenodo_catalogs())}"
            )
        parse_zenodo_version(ver)  # validate the format early
        out[cat] = ver
    return out


def _add_zenodo_version_arg(p: argparse.ArgumentParser, help: Optional[str] = None) -> None:
    p.add_argument(
        "--zenodo-version",
        nargs="+",
        default=None,
        metavar="CATALOG=VERSION",
        help=help or (
            "Read an older Zenodo release version of a catalog instead of the latest, with any --data-repo "
            "(e.g. --zenodo-version GWTC-3=v2 GWTC-4=v1). Versions are numbered from the oldest (v1); "
            "list them with the zenodo_releases mode."
        ),
    )


def _fraction_or_auto(x: str):
    """'auto' or a fraction in (0, 1]."""
    if str(x).lower() == "auto":
        return "auto"
    try:
        f = float(x)
    except ValueError:
        raise argparse.ArgumentTypeError(f"expected 'auto' or a number in (0, 1], got {x!r}") from None
    if not 0 < f <= 1:
        raise argparse.ArgumentTypeError(f"expected a number in (0, 1], got {f}")
    return f


def _probability(x: str) -> float:
    """A credible level: a number above 0 and at most 1."""
    try:
        f = float(x)
    except ValueError:
        raise argparse.ArgumentTypeError(f"expected a number above 0 and at most 1, got {x!r}") from None
    if not 0 < f <= 1:
        raise argparse.ArgumentTypeError(f"expected a number above 0 and at most 1 (0.9 for 90%), got {x}")
    return f


def _none_if_empty(x):
    """Argparse with nargs can yield [] instead of None."""
    if x is None:
        return None
    if isinstance(x, list) and len(x) == 0:
        return None
    return x


H0_METHODS = ("spectral", "dark", "bright", "joint")


def _add_counterpart_options(p: argparse.ArgumentParser, tag: str) -> None:
    """Options shared by hubble_constant --method bright and counterpart: PE samples, host redshift, viewing angle."""
    p.add_argument("--pe-label", nargs="+", default=None,
                   help=tag + "Analyses of the PE file to use, by label (one waveform model and prior each, e.g. "
                              "C02:IMRPhenomPv2_NRTidal-HighSpin): one result per label, plots from the first. Default: "
                              "the labels set for the event (GW190521: C01:IMRPhenomXPHM), else all those of the file, "
                              "LowSpin first.")
    p.add_argument("--pe-file", default=None, help=tag + "PE file to read instead of the event's.")
    p.add_argument("--cache-dir", default=".cache_gwosc",
                   help=tag + "Cache root of the unofficial PE bundle of GW170817 (as in build_unofficial_pe).")
    p.add_argument("--v-recession", nargs=2, type=float, metavar=("V", "SIGMA"), default=None,
                   help=tag + "Recession velocity of the host and its uncertainty, km/s (default for GW170817: "
                              "3327 72, the NGC 4993 group in the CMB frame).")
    p.add_argument("--v-peculiar", nargs=2, type=float, metavar=("V", "SIGMA"), default=None,
                   help=tag + "Peculiar velocity of the host and its uncertainty, km/s (default for GW170817: 310 150).")
    p.add_argument("--redshift", nargs=2, type=float, metavar=("Z", "SIGMA"), default=None,
                   help=tag + "Hubble-flow redshift of the host and its uncertainty, instead of the velocities "
                              "(default for GW190521: 0.438 0.0015).")
    p.add_argument("--host", default=None, help=tag + "Name of the host galaxy (for an event outside the list).")
    p.add_argument("--counterpart-class", choices=("BNS", "BBH"), default=None,
                   help=tag + "Class of the binary, the mass model of the selection (default: the event's, or for an "
                              "event outside the list BNS when both catalog masses are below 3 M_sun, else BBH).")
    p.add_argument("--sky-radius", type=float, default=3.0,
                   help=tag + "For samples not fixed to the counterpart's position: keep those within this angle (deg).")
    p.add_argument("--viewing-angle", nargs=2, type=float, metavar=("MEAN", "SIGMA"), default=None,
                   help=tag + "Independent Gaussian constraint on the viewing angle (deg, 0-90), e.g. from the jet; "
                              "weights the PE samples.")
    # counterpart does not use it (its distances are the PE posterior as released): parsed there only to say so
    p.add_argument("--pe-distance-prior", choices=("dl2", "comoving", "source-frame"), default=None,
                   help=argparse.SUPPRESS if not tag else
                   tag + "Luminosity-distance prior of the PE samples, divided out of the distance posterior: "
                         "dl2 (D_L^2), comoving or source-frame (uniform in comoving volume, or in comoving "
                         "volume and source-frame time; Planck15_LAL). Default: the prior recorded in the PE "
                         "file, else D_L^2 up to O3 and source-frame from O4.")


def build_parser() -> argparse.ArgumentParser:
    fmt = argparse.ArgumentDefaultsHelpFormatter

    p = argparse.ArgumentParser(
        prog="gwtc_analysis",
        description=(
            "GWTC analysis tool.\n\n"
            "Use one of the MODE subcommands below. Each mode has its own detailed help:\n"
            "  gwtc_analysis catalog_statistics -h\n"
            "  gwtc_analysis rates -h\n"
            "  gwtc_analysis hubble_constant -h\n"
            "  gwtc_analysis galaxy_catalog -h\n"
            "  gwtc_analysis counterpart -h\n"
            "  gwtc_analysis area_law -h\n"
            "  gwtc_analysis continuous_waves -h\n"
            "  gwtc_analysis scalar_cloud -h\n"
            "  gwtc_analysis echoes -h\n"
            "  gwtc_analysis stochastic -h\n"
            "  gwtc_analysis primordial_black_holes -h\n"
            "  gwtc_analysis neutron_star_eos -h\n"
            "  gwtc_analysis spin_population -h\n"
            "  gwtc_analysis lens_pairs -h\n"
            "  gwtc_analysis event_selection -h\n"
            "  gwtc_analysis search_skymaps -h\n"
            "  gwtc_analysis parameters_estimation -h\n"
            "  gwtc_analysis build_unofficial_pe -h\n"
            "  gwtc_analysis zenodo_releases -h\n"
            "  gwtc_analysis check_catalogs -h\n"
        ),
        formatter_class=argparse.RawTextHelpFormatter,
    )

    from . import __version__
    from . import catalog_registry as _reg_v
    p.add_argument("--version", action="version",
                   version=f"gwtc_analysis {__version__}\n" + _reg_v.coverage_text(__version__).replace("`", ""),
                   help="Show the version and the catalogs it covers, then exit.")

    sub = p.add_subparsers(dest="mode", required=True, metavar="MODE")
    p._mode_parsers = sub.choices        # for --settings (see _apply_settings_file)

    # ---------------------------------------------------------------------
    # catalog_statistics
    # ---------------------------------------------------------------------
    p_cat = sub.add_parser(
        "catalog_statistics",
        help="Build per-event TSV table and HTML summary report (with PIE plots) from GW catalogs.",
        description=(
            "Fetch events statistics for one or more catalogs.\n\n"
            "Outputs:\n"
            "  --out-events : TSV table of events\n"
            "  --out-report : HTML report (tables + plots)\n\n"
            "Optional additions:\n"
            "  --include-detectors : detector network via GWOSC calls\n"
            "  --include-area      : sky localization area Axx\n"
        ),
        formatter_class=argparse.RawTextHelpFormatter,
    )
    p_cat.add_argument(
        "--catalogs",
        required=True,
        nargs="+",
        help=f"Catalog keys, space-separated (e.g. {catalog_help()}). ALL takes them all except the updates "
             f"({update_help()}), which are used only when named.",
    )
    p_cat.add_argument("--out-events", default="catalogs_statistics.tsv", help="Output TSV path (per-event table).")
    p_cat.add_argument("--out-report", default="catalogs_statistics.html", help="Output HTML report path.")
    p_cat.add_argument("--include-detectors", action="store_true", help="Include detector network via GWOSC v2 calls.")
    p_cat.add_argument("--include-area", action="store_true", help="Compute sky localization area Axx if skymaps are available.")
    p_cat.add_argument("--area-cred", type=_probability, default=0.9, help="Credible level for sky area: 0.9→A90, 0.5→A50, 0.95→A95.")
    p_cat.add_argument("--plots-dir", default="cat_plots", help="Directory for plots (default: cat_plots).")
    p_cat.add_argument("--data-repo", choices=["galaxy", "zenodo", "s3"], default="zenodo", help="Where the skymaps are read from: zenodo (the release tarballs); s3 (the MinIO mirror, faster) or galaxy (staged collections, else the public usegalaxy.org history), when they hold the maps of the selected release version, else Zenodo (a staged collection must hold them).")
    _add_zenodo_version_arg(p_cat)

    # ---------------------------------------------------------------------
    # rates
    # ---------------------------------------------------------------------
    p_rate = sub.add_parser(
        "rates",
        help="Estimate BNS / NSBH / BBH merger rates (per Gpc^3 per year) from the catalogs.",
        description=(
            "Merger rates R = N / <VT> per population.\n\n"
            "N: GWOSC candidates (confident and marginal lists) inside the time span of the LVK\n"
            "search-sensitivity injections with FAR below --far-threshold, classified by median\n"
            "source-frame masses. <VT>: sensitive volume-time from the injections, reweighted to\n"
            "fixed population models. The injection file of --sensitivity-release is retrieved\n"
            "automatically from Zenodo (latest version of the record) and cached.\n\n"
            "BBH mass model (--mass-model): Power Law + Peak with the GWTC-3 values by default. With\n"
            "--population-posterior (e.g. a hubble_constant work directory), the BBH rate is computed\n"
            "over posterior draws of the mass model and of the rate evolution, so its interval includes\n"
            "the population uncertainty; Multi Peak (mltp) needs such a posterior.\n\n"
            "Outputs:\n"
            "  --out-rates  : TSV of rates per population\n"
            "  --out-events : TSV of the events counted\n"
            "  --out-report : HTML report with observed and selection-corrected mass distributions\n"
        ),
        formatter_class=argparse.RawTextHelpFormatter,
    )
    p_rate.add_argument("--out-rates", default="merger_rates.tsv", help="Output TSV of rates per population.")
    p_rate.add_argument("--out-events", default="merger_rates_events.tsv", help="Output TSV of the events counted.")
    p_rate.add_argument("--out-report", default="merger_rates.html", help="Output HTML report path.")
    p_rate.add_argument("--plots-dir", default="rates_plots", help="Directory for plots (default: rates_plots).")
    p_rate.add_argument(
        "--sensitivity-release",
        choices=list(RATES_SENSITIVITY_RELEASES),
        default=RATES_DEFAULT_RELEASE,
        help="LVK search-sensitivity release retrieved automatically from Zenodo: "
        + "; ".join(f"{k} = {v[1]}" for k, v in RATES_SENSITIVITY_RELEASES.items()) + ".",
    )
    p_rate.add_argument("--sensitivity-file", default=None, help="Local LVK injection HDF file to use instead of --sensitivity-release.")
    p_rate.add_argument("--far-threshold", type=float, default=1.0, help="FAR threshold [1/yr] for both injections and events.")
    p_rate.add_argument("--ns-max-mass", type=float, default=2.5, help="Maximum neutron-star mass [Msun] separating NS from BH.")
    p_rate.add_argument("--bbh-kappa", type=float, default=2.9, help="BBH rate evolution R ∝ (1+z)^kappa.")
    p_rate.add_argument("--bbh-z-ref", type=float, default=0.2, help="Redshift at which the evolving BBH rate is reported.")
    p_rate.add_argument("--catalogs", nargs="+", default=None,
                        help=f"Catalog keys ({catalog_help()}, or ALL): events and injections are restricted to "
                             f"their observing runs ({catalog_runs_help()}). Default: the runs of the real-injection "
                             "mixture (O3 onward).")
    p_rate.add_argument("--snr-threshold", type=float, default=10.0,
                        help="Network SNR threshold for the semi-analytic O1+O2 injections (with GWTC-1).")
    p_rate.add_argument("--mass-model", choices=("plp", "mltp", "fullpop4"), default="plp",
                        help="Mass model: plp = Power Law + Peak (GWTC-3 values unless --population-posterior); "
                             "mltp = Multi Peak, two peaks near 10 and 35 Msun (needs --population-posterior); "
                             "fullpop4 = FullPop-4.0, all compact binaries in one distribution, split into BNS, NSBH "
                             "and BBH (GWTC-4.0 medians unless --population-posterior).")
    p_rate.add_argument("--population-posterior", default=None,
                        help="Samples of the population: a hubble_constant work directory of the same "
                             "--mass-model, or its posterior TSV file. The BBH rate (with fullpop4, all the rates) "
                             "is then computed over them.")
    p_rate.add_argument("--n-draws", type=int, default=200, help="Posterior draws with --population-posterior.")

    # ---------------------------------------------------------------------
    # hubble_constant
    # ---------------------------------------------------------------------
    p_h0 = sub.add_parser(
        "hubble_constant",
        help="Estimate the Hubble constant: spectral, dark or bright siren, or their joint posterior.",
        description=(
            "Hubble constant by --method:\n"
            "  spectral: the mass spectrum (--mass-model: Power Law + Peak, Multi Peak or FullPop-4.0) and the Madau-Dickinson\n"
            "            rate evolution fitted together with H0 (flat LCDM, Om0 = 0.3065), with icarogw and\n"
            "            bilby/dynesty. The default setup reproduces the GWTC-4.0 cosmology paper\n"
            "            (arXiv:2509.04348, v3): H0 = 105.5 (+46.4 / -35.8) km/s/Mpc (plp), 72.3 (+42.5 / -25.6) (mltp).\n"
            "  dark    : the spectral siren with a galaxy catalog (--galaxy-catalog, made by the galaxy_catalog mode):\n"
            "            the redshift prior of each event along its line of sight follows the galaxies.\n"
            "  bright  : an event with an identified host (--event): its GW distance at the position of the\n"
            "            counterpart against the host redshift; seconds. Default GW170817 and NGC 4993, after\n"
            "            LVK 2017 (arXiv:1710.05835): H0 = 70.0 (+12.0 / -8.0) km/s/Mpc (maximum a posteriori, 68%).\n"
            "  joint   : the product of independent results (--inputs: work directories of the other methods).\n\n"
            "Stages of spectral and dark (--stages, default all, in this order):\n"
            "  prepare : select the events, download their PE samples from Zenodo (tens of GB, cached in\n"
            "            --pe-cache; only the extracted samples are kept unless --keep-pe-files), prepare\n"
            "            the found injections of --sensitivity-release -> <workdir>/inputs.h5\n"
            "  sample  : one dynesty run per --seeds value (hours each; resumable), --parallel at a time;\n"
            "            with --inj-fraction auto a probe first chooses the fastest reliable injection subset\n"
            "  combine : merge the runs, posterior + corner plot + stability diagnostics\n"
            "  reweight: when the runs used a subset of the injections, reweight their posterior to all of them\n"
            "  report  : HTML report and TSV summary\n\n"
            "icarogw needs its own environment: pass its interpreter with --icarogw-python. The sampler\n"
            "gwtc_analysis/h0_icarogw.py is standalone, so runs can also be started by hand on other\n"
            "machines sharing <workdir>:  python h0_icarogw.py run --workdir DIR --seed N\n"
            "Options marked [bright] or [joint] are for that method only; the others not marked are for\n"
            "spectral and dark, except --workdir, --out-report, --out-summary and --settings (all methods) and\n"
            "--sensitivity-release, --sensitivity-file, --far-threshold, --snr-threshold, --pe-cache (also bright).\n"
        ),
        formatter_class=argparse.RawTextHelpFormatter,
    )
    p_h0.add_argument("--method", choices=H0_METHODS, default="spectral",
                      help="spectral (mass spectrum), dark (mass spectrum + galaxy catalog), bright (identified host) "
                           "or joint (product of independent results).")
    p_h0.add_argument("--stages", nargs="+", choices=list(H0_STAGES), default=list(H0_STAGES),
                      help="Stages to run (default: all).")
    p_h0.add_argument("--workdir", default=None,
                      help="Work directory (inputs, runs, posterior); default hubble_constant_<method>.")
    p_h0.add_argument("--out-report", default=None, help="Output HTML report path; default hubble_constant_<method>.html.")
    p_h0.add_argument("--out-summary", default=None,
                      help="Output TSV of the posterior summary; default hubble_constant_<method>.tsv.")
    p_h0.add_argument(
        "--sensitivity-release",
        choices=list(H0_SENSITIVITY_RELEASES),
        default=H0_DEFAULT_RELEASE,
        help="LVK search-sensitivity release (and matching catalogs and runs): "
        + "; ".join(f"{k} = {v['label']}" for k, v in H0_SENSITIVITY_RELEASES.items()) + ".",
    )
    p_h0.add_argument("--catalogs", nargs="+", default=None,
                      help=f"Catalog keys ({catalog_help()}, or ALL): events and injections are restricted to "
                           "their observing runs. Default: all the runs of --sensitivity-release "
                           f"({release_runs_help()}; {DEFAULT_H0_RELEASE_TEXT}).")
    p_h0.add_argument("--sensitivity-file", default=None,
                      help="Local LVK injection mixture file (semi-analytic O1+O2 + real) instead of the release's.")
    p_h0.add_argument("--far-threshold", type=float, default=0.25,
                      help="FAR threshold [1/yr] for the events and the real injections.")
    p_h0.add_argument("--snr-threshold", type=float, default=10.0,
                      help="Network SNR threshold for the semi-analytic O1+O2 injections.")
    p_h0.add_argument("--min-mass", type=float, default=None,
                      help="Minimum source-frame mass [Msun] of both components: by default 3 for the BBH models plp "
                           "and mltp (potential neutron stars excluded), 0 for fullpop4.")
    p_h0.add_argument("--exclude", nargs="*", default=list(H0_DEFAULT_EXCLUDE), help="Events left out.")
    p_h0.add_argument("--pe-cache", default=None,
                      help="PE cache directory (files/, samples/, index/); default ~/.cache_gwtc_analysis/pe_catalog "
                           "or $GWTC_PE_CACHE.")
    p_h0.add_argument("--keep-pe-files", action="store_true", help="Keep the full PE files after extraction.")
    p_h0.add_argument("--mass-model", choices=list(H0_MASS_MODELS), default=H0_DEFAULT_MASS_MODEL,
                      help="Mass model: " + "; ".join(f"{k} = {v}" for k, v in H0_MASS_MODELS.items())
                      + ". plp and mltp model BBH only; fullpop4 all compact binaries (its events: no minimum mass, "
                        "GW170817 left out, the bright siren). Use one work directory per model (fullpop4 needs its "
                        "own prepare).")
    p_h0.add_argument("--seeds", nargs="+", type=int, default=[1], help="One sampler run per seed.")
    p_h0.add_argument("--parallel", type=int, default=1,
                      help="Seeds run at the same time on this machine (each with --npool processes; "
                           "logs in <workdir>/logs).")
    p_h0.add_argument("--nlive", type=int, default=100, help="dynesty live points per run.")
    p_h0.add_argument("--npool", type=int, default=4,
                      help="Worker processes per run: random walks of one seed run at the same time.")
    p_h0.add_argument("--naccept", type=int, default=60, help="dynesty accepted steps per MCMC walk.")
    p_h0.add_argument("--pe-samples", type=int, default=1500, help="PE samples per event.")
    p_h0.add_argument("--inj-fraction", type=_fraction_or_auto, default="auto",
                      help="Fraction of the found injections used by the sampler runs: 'auto' (a probe chooses the "
                           "fastest reliable subset, the posterior being then reweighted to all the injections), or a "
                           "number in (0, 1], 1 = all the injections, as in the paper.")
    p_h0.add_argument("--min-ess-fraction", type=float, default=0.5,
                      help="With --inj-fraction auto: smallest predicted effective-sample-size fraction accepted for "
                           "the reweighting to all the injections.")
    p_h0.add_argument("--probe-points", type=int, default=30,
                      help="With --inj-fraction auto: finite-likelihood prior points used by the probe.")
    p_h0.add_argument("--reweight-pe-samples", type=int, default=None,
                      help="PE samples per event of the reweighting target (default: those of the runs).")
    p_h0.add_argument("--icarogw-python", default=None,
                      help="Python interpreter of the icarogw environment (default: the current one).")
    p_h0.add_argument("--executor", choices=("local", "slurm"), default="local",
                      help="local: runs on this machine; slurm: the sample, combine and reweight stages as a chain of "
                           "sbatch scripts in <workdir>/slurm (probe, plan, one array task per seed, combine, reweight); "
                           "run the report stage afterwards.")
    p_h0.add_argument("--slurm-option", action="append", default=[], metavar="OPT",
                      help="Extra #SBATCH option, repeatable (e.g. --slurm-option=--partition=<partition> --slurm-option=--mem=16G).")
    p_h0.add_argument("--slurm-env-setup", default="", help="Shell lines run first in each Slurm job.")
    p_h0.add_argument("--submit", action="store_true", help="With --executor slurm: submit the scripts.")
    p_h0.add_argument("--settings", default=None, metavar="FILE",
                      help="JSON (or YAML) file of option values, keys as the long option names (e.g. pe-samples, "
                           "neff-pe); options given on the command line override it.")
    p_h0.add_argument("--neff-pe", type=float, default=None,
                      help="Effective PE samples each event needs at a likelihood point, else the point is rejected "
                           "(default 10; recorded in <workdir>/likelihood.json and used by every stage).")
    p_h0.add_argument("--neff-inj", type=int, default=None,
                      help="Effective injections needed at a likelihood point (default: 4 x the number of events).")
    p_h0.add_argument("--reweight-jobs", type=int, default=None,
                      help="With --executor slurm: array tasks of the reweighting (default 16).")
    p_h0.add_argument("--galaxy-catalog", default=None,
                      help="[dark] icarogw galaxy catalog made by the galaxy_catalog mode (the prepare stage then keeps "
                           "the sky positions of the PE samples).")
    p_h0.add_argument("--event", default="GW170817",
                      help="[bright] Event: one of the built-in list of known counterparts (" + ", ".join(COUNTERPARTS)
                           + "), which gives its counterpart's position, host redshift and PE file; or any event of "
                             "the GWTC PE releases (full name GWYYMMDD_HHMMSS) with --ra, --dec and --redshift, e.g. "
                             "the afterglow of a coincident GRB and its host.")
    p_h0.add_argument("--ra", type=float, default=None, help="[bright] Right ascension of the counterpart (deg).")
    p_h0.add_argument("--dec", type=float, default=None, help="[bright] Declination of the counterpart (deg).")
    _add_counterpart_options(p_h0, "[bright] ")
    p_h0.add_argument("--selection", choices=("auto", "euclidean", "injections"), default="auto",
                      help="[bright] Selection term: euclidean (GW-limited, nearby sources: beta ∝ H0^3), injections "
                           "(LVK sensitivity injections of the event's run), auto (euclidean below z = 0.05, injections above "
                           "or with --population fullpop4).")
    p_h0.add_argument("--population", choices=("volume", "fullpop4"), default="volume",
                      help="[bright] Population of the sources: volume (uniform in comoving volume and source-frame "
                           "time; with injections, the mass model of the class, Power Law + Peak or uniform neutron stars, "
                           "weights both the PE samples and the selection) or fullpop4 (FullPop-4.0 masses and the "
                           "Madau-Dickinson rate fixed to the GWTC-4.0 spectral-siren medians, as the GWTC-4.0 "
                           "reanalysis of GW170817; selection by injections with --selection auto).")
    p_h0.add_argument("--h0-range", nargs=2, type=float, metavar=("MIN", "MAX"), default=[10.0, 200.0],
                      help="[bright] Flat H0 prior range, km/s/Mpc (that of the spectral siren, needed by joint).")
    p_h0.add_argument("--inputs", nargs="+", default=None, metavar="DIR",
                      help="[joint] Independent results to combine: hubble_constant work directories (spectral, dark "
                           "or bright) or posterior TSV files (H0 samples, or an H0 grid with a p column).")

    # ---------------------------------------------------------------------
    # galaxy_catalog
    # ---------------------------------------------------------------------
    p_gc = sub.add_parser(
        "galaxy_catalog",
        help="Build the icarogw line-of-sight galaxy catalog of the dark-siren analysis (GLADE+ K band, or any catalog).",
        description=(
            "Galaxy catalog for hubble_constant --galaxy-catalog: the galaxies (GLADE+ Ks band from VizieR, or any\n"
            "catalog in Parquet, FITS, HDF5 or CSV converted in chunks with --columns) turned into icarogw's\n"
            "line-of-sight catalog by its pixelated pipeline. The defaults are those of the GWTC-4.0 cosmology\n"
            "analysis (nside 64, median apparent-magnitude threshold in nside-32 pixels, luminosity weighting).\n"
            "The chunked stages run --jobs chunks in parallel (--executor local) or as Slurm array jobs\n"
            "(--executor slurm), which deeper catalogs (DES, Rubin) need.\n"
        ),
        formatter_class=argparse.RawTextHelpFormatter,
    )
    from .galaxy_catalog import DEFAULT_SETTINGS as _GCS, GC_STAGES as _GCST

    p_gc.add_argument("--settings", default=None, metavar="FILE",
                      help="JSON (or YAML) file of option values, keys as the long option names (e.g. zcut, glade-types); "
                           "options given on the command line override it.")
    p_gc.add_argument("--workdir", default="galaxy_catalog_run", help="Work directory (restartable).")
    p_gc.add_argument("--stages", nargs="+", choices=list(_GCST), default=list(_GCST), help="Stages to run (default: all).")
    p_gc.add_argument("--source", choices=("glade-kband",), default="glade-kband",
                      help="Galaxy source when neither --galaxies nor --input-catalog is given: GLADE+ Ks band (VizieR).")
    p_gc.add_argument("--galaxies", default=None, help="Standard galaxy file already made (skips the download).")
    p_gc.add_argument("--input-catalog", default=None,
                      help="Any catalog to convert: a Parquet file or directory (HATS/LSDB tree), FITS, HDF5 or CSV.")
    p_gc.add_argument("--input-format", choices=("parquet", "fits", "hdf5", "csv"), default=None,
                      help="Format of --input-catalog (default: from the name).")
    p_gc.add_argument("--columns", nargs="+", default=None, metavar="NAME=COLUMN",
                      help="Column mapping of --input-catalog: ra=... dec=... z=... m=... [sigmaz=...].")
    p_gc.add_argument("--band", default=None,
                      help="icarogw band of the magnitude (K-glade+, W1-glade+, bJ-glade+, ...); GLADE+: K-glade+.")
    p_gc.add_argument("--angle-unit", choices=("deg", "rad"), default="deg", help="Unit of ra and dec in --input-catalog.")
    p_gc.add_argument("--sigmaz", type=float, default=None,
                      help="Constant redshift uncertainty: for a catalog without a sigmaz column, or instead of the GLADE+ errors.")
    p_gc.add_argument("--sigmaz-relative", action="store_true", help="--sigmaz is per (1 + z).")
    p_gc.add_argument("--where", default=None,
                      help="pandas query on the catalog's columns applied to each chunk (quality cuts, star-galaxy "
                           "separation); for GLADE+ on its VizieR columns RAJ2000, DEJ2000, Kmag, zhelio, zcmb, f_zcmb, e_z, e_zhelio.")
    p_gc.add_argument("--glade-types", default=None, metavar="G[,Q]",
                      help="GLADE+ object types kept: G galaxies (default), Q quasars.")
    p_gc.add_argument("--glade-redshift", choices=("zcmb", "zhelio"), default=None,
                      help="GLADE+ redshift: zcmb, CMB frame, peculiar velocities corrected below z = 0.05 (default); "
                           "zhelio, heliocentric.")
    p_gc.add_argument("--glade-sigmaz", choices=("quadrature", "measurement", "peculiar"), default=None,
                      help="GLADE+ redshift uncertainty: measurement and peculiar-velocity errors in quadrature (default), "
                           "the measurement error alone (e_zhelio), or the peculiar-velocity error alone (e_z).")
    p_gc.add_argument("--nside", type=int, default=_GCS["nside"], help="HEALPix nside of the catalog.")
    p_gc.add_argument("--nside-mthr", type=int, default=_GCS["nside_mthr"],
                      help="HEALPix nside of the apparent-magnitude threshold map.")
    p_gc.add_argument("--mthr-percentile", type=float, default=_GCS["mthr_percentile"],
                      help="Percentile of the magnitudes defining the threshold (50: the median).")
    p_gc.add_argument("--epsilon", type=float, default=_GCS["epsilon"],
                      help="Luminosity weight of the galaxies, L^epsilon (0: none, 1: linear).")
    p_gc.add_argument("--nintegration", default=str(_GCS["nintegration"]),
                      help="Redshift grid: logspace:ZMIN:N = one logarithmic grid up to --zcut (default); an integer = "
                           "icarogw's adaptive grid (points per galaxy), only for catalogs with broad redshift errors.")
    p_gc.add_argument("--numsigma", type=int, default=_GCS["numsigma"], help="Width of each galaxy redshift likelihood, in sigma.")
    p_gc.add_argument("--zmin", type=float, default=_GCS["zmin"],
                      help="Lowest redshift of the in-catalog term: galaxies below it are left out and the catalog counts as "
                           "empty there (completeness correction alone); needs a logspace grid.")
    p_gc.add_argument("--zcut", type=float, default=_GCS["zcut"], help="Highest redshift of the in-catalog term.")
    p_gc.add_argument("--ptype", choices=("gaussian", "gaussian_nocom", "uniform"), default=_GCS["ptype"],
                      help="Galaxy redshift probability: gaussian = Gaussian likelihood x uniform-in-comoving-volume prior "
                           "(default); gaussian_nocom = the Gaussian itself; uniform = uniform in volume within +-numsigma.")
    p_gc.add_argument("--nshards", type=int, default=_GCS["nshards"], help="Shard files of the pixelation (by pixel range).")
    p_gc.add_argument("--jobs", type=int, default=4, help="Chunks of the chunked stages (parallel processes or array jobs).")
    p_gc.add_argument("--executor", choices=("local", "slurm"), default="local",
                      help="local: parallel processes; slurm: write sbatch array scripts chained by dependencies.")
    p_gc.add_argument("--slurm-option", action="append", default=[], metavar="OPT",
                      help="Extra #SBATCH option, repeatable (e.g. --slurm-option=--partition=<partition> --slurm-option=--mem=8G).")
    p_gc.add_argument("--slurm-assembly-option", action="append", default=[], metavar="OPT",
                      help="Extra #SBATCH option of the init, finish and summary jobs, which hold the whole catalog in "
                           "memory (e.g. --slurm-assembly-option=--mem=16G); repeatable.")
    p_gc.add_argument("--slurm-env-setup", default="",
                      help="Shell lines run first in each Slurm job (e.g. 'source /path/conda.sh; conda activate icarogw').")
    p_gc.add_argument("--submit", action="store_true", help="With --executor slurm: submit the scripts.")
    p_gc.add_argument("--icarogw-python", default=None, help="Python interpreter of the icarogw environment.")
    p_gc.add_argument("--out-report", default="galaxy_catalog.html", help="Output HTML report path.")

    # ---------------------------------------------------------------------
    # counterpart
    # ---------------------------------------------------------------------
    p_cp = sub.add_parser(
        "counterpart",
        help="Where an electromagnetic counterpart sits in the GW posterior: sky, distance, viewing angle.",
        description=(
            "Counterpart of a GW event (GW170817 and AT2017gfo, or the candidate GW190521 flare):\n"
            "  - the searched probability of its position in the sky posterior of the PE samples;\n"
            "  - the distance along its line of sight against the distance of the host redshift (Planck, SH0ES H0);\n"
            "  - the viewing angle and the distance-inclination degeneracy;\n"
            "  - with --viewing-angle, an independent constraint on it (e.g. from the jet) applied to the samples.\n"
            "The H0 of the event: hubble_constant --method bright.\n"
        ),
        formatter_class=argparse.RawTextHelpFormatter,
    )
    p_cp.add_argument("--event", default="GW170817",
                      help="Event: one of the built-in list of known counterparts (" + ", ".join(COUNTERPARTS)
                           + "), which gives its counterpart's position, host redshift and PE file; or any event of "
                             "the GWTC PE releases (full name) with --ra, --dec and --redshift.")
    p_cp.add_argument("--ra", type=float, default=None,
                      help="Right ascension of the counterpart, or of another position to test (deg).")
    p_cp.add_argument("--dec", type=float, default=None,
                      help="Declination of the counterpart, or of another position to test (deg).")
    _add_counterpart_options(p_cp, "")
    p_cp.add_argument("--sky-map", default=None,
                      help="FITS sky map for the searched probability of the position (default: the event's LVK map "
                           "when its PE file comes from Zenodo; 'none': a kernel estimate on the PE samples).")
    p_cp.add_argument("--pe-cache", default=None,
                      help="PE cache of the events read from Zenodo (default: that of hubble_constant).")
    p_cp.add_argument("--out-report", default="counterpart.html", help="Output HTML report path.")
    p_cp.add_argument("--out-summary", default="counterpart.tsv", help="Output TSV of the summary, one row per PE label.")
    p_cp.add_argument("--plots-dir", default="counterpart_plots", help="Directory for the plots.")

    # ---------------------------------------------------------------------
    # continuous_waves
    # ---------------------------------------------------------------------
    p_cw = sub.add_parser(
        "continuous_waves",
        help="Continuous waves: the LVK upper limits (known pulsars, all-sky, boson clouds) and a boson-mass band.",
        description=(
            "No continuous wave has been detected: the upper limits of the LVK data releases (LIGO DCC, public),\n"
            "plotted as in the papers:\n"
            "  - known pulsars, O4a (45 pulsars): h0 upper limits against the spin-down limits;\n"
            "  - all-sky, O4a: the sensitivity to unknown isolated neutron stars, 20-2000 Hz;\n"
            "  - boson clouds around spinning black holes, O3: the excluded black-hole and boson masses and the\n"
            "    largest excluded distance, with a boson-mass band (default: GW190728 from scalar_cloud) at its\n"
            "    continuous-wave frequency 2 m c^2 / h.\n"
        ),
        formatter_class=argparse.RawTextHelpFormatter,
    )
    p_cw.add_argument("--boson-mass", nargs=3, type=float, metavar=("LOW", "MID", "HIGH"), default=None,
                      help="Boson-mass band to draw, eV (default: GW190728 with the superradiance prior, 90%%: "
                           "0.67e-12 0.86e-12 1.17e-12).")
    p_cw.add_argument("--boson-label", default=None, help="Label of the band (default: GW190728 (scalar_cloud)).")
    p_cw.add_argument("--refresh", action="store_true", help="Download the data releases again.")
    p_cw.add_argument("--out-report", default="continuous_waves.html", help="Output HTML report path.")
    p_cw.add_argument("--out-summary", default="continuous_waves.tsv",
                      help="Output TSV of the summary (pulsars in <name>.pulsars.tsv, narrowband limits in <name>.narrowband.tsv, "
                           "boson reach in <name>.boson_reach.tsv).")
    p_cw.add_argument("--plots-dir", default="continuous_waves_plots", help="Directory for the plots.")

    # ---------------------------------------------------------------------
    # area_law
    # ---------------------------------------------------------------------
    p_al = sub.add_parser(
        "area_law",
        help="Test Hawking's area law with GW250114 (inspiral against ringdown, LVK data release).",
        description=(
            "Hawking's area law A_f >= A_1 + A_2, with the initial areas from analyses of the data truncated\n"
            "before the peak and the remnant area from ringdown quasinormal-mode fits, reproduced from the LVK\n"
            "release of the GW250114 discovery paper (Zenodo 16877102, arXiv:2509.08054): 4.4 sigma for a\n"
            "truncation 40 M before the peak, at least 3.4 sigma after -250 M, 3.6 sigma with the overtone.\n"
            "Only GW250114 has a public release of such analyses. Downloads 114 MB once (27 MB more with\n"
            "--with-imr).\n"
        ),
        formatter_class=argparse.RawTextHelpFormatter,
    )
    p_al.add_argument("--src-name", default="GW250114", choices=["GW250114"], help="Event (only GW250114).")
    p_al.add_argument("--cache-dir", default=None, help="Where the release is extracted (default: the Zenodo cache).")
    p_al.add_argument("--with-imr", action="store_true",
                      help="Also show the area change of the full-signal PE, made with an IMR (inspiral-merger-ringdown) "
                           "waveform: its remnant comes from numerical-relativity fits, which obey the law by "
                           "construction, so it is a consistency check, not a test (27 MB more).")
    p_al.add_argument("--out-report", default="area_law.html", help="Output HTML report path.")
    p_al.add_argument("--out-summary", default="area_law.tsv",
                      help="Output TSV of the comparison with the paper (scans in <name>.truncation.tsv and "
                           "<name>.ringdown.tsv).")
    p_al.add_argument("--plots-dir", default="area_law_plots", help="Directory for the plots.")

    # ---------------------------------------------------------------------
    # scalar_cloud
    # ---------------------------------------------------------------------
    p_sc = sub.add_parser(
        "scalar_cloud",
        help="Is a binary black hole better fitted with a scalar-field cloud around it (IMRPhenomXPHM_Scalar)?",
        description=(
            "Fit of a binary black hole with the IMRPhenomXPHM_Scalar waveform of Roy et al. (arXiv:2510.17967):\n"
            "IMRPhenomXPHM plus the angular momentum lost to an ultralight scalar cloud (mean density rhobar, alpha = M m_phi).\n"
            "Stages:\n"
            "  prepare   : the PE file's settings, noise spectra and top samples; GWOSC strain of the event and of\n"
            "              --n-background off-source segments within an hour of it;\n"
            "  fit       : vacuum best fit, profile over (alpha, rhobar) and free cloud fit: deviance D = 2 (lnL_cloud - lnL_vac);\n"
            "  background: the same procedure on the vacuum best fit injected into the off-source segments (p-value);\n"
            "  sample    : nested sampling (bilby, dynesty, the paper's settings) of vacuum, agnostic and superradiance\n"
            "              priors, hence the Bayes factor (a cluster job);\n"
            "  seeded    : D with the cloud fits started from the best samples of the superradiance sampling\n"
            "              (the cloud mode, missed from vacuum), on the event and on the background (after sample);\n"
            "  report    : HTML report with the whitened strain, the fits, the background and the evidences.\n"
        ),
        formatter_class=argparse.RawTextHelpFormatter,
    )
    p_sc.add_argument("--event", default="GW190728_064510", help="Event name (as in the GWTC PE releases).")
    p_sc.add_argument("--pe-file", default=None, help="PE file to read instead of the event's Zenodo file.")
    p_sc.add_argument("--pe-label", default="C01:IMRPhenomXPHM",
                      help="Analysis of the PE file: settings, noise spectra, starting points of the fits.")
    p_sc.add_argument("--workdir", default="scalar_cloud", help="Work directory.")
    p_sc.add_argument("--stages", nargs="+", default=["prepare", "fit", "report"],
                      choices=["prepare", "fit", "background", "sample", "seeded", "report"], help="Stages to run.")
    p_sc.add_argument("--sampling-frequency", type=float, default=2048.0, help="Sampling frequency of the fits (Hz).")
    p_sc.add_argument("--n-background", type=int, default=150, help="Off-source injections of the background.")
    p_sc.add_argument("--jobs", type=int, default=1,
                      help="Local parallel processes (fit, background, seeded) or sampler pool (sample).")
    p_sc.add_argument("--sample-models", nargs="+", default=["vacuum", "agnostic", "superradiance"],
                      choices=["vacuum", "agnostic", "superradiance"], help="Models of the sample stage.")
    p_sc.add_argument("--tau-d", type=float, default=1e6,
                      help="Superradiance prior: years between black-hole formation and merger.")
    p_sc.add_argument("--npool", type=int, default=32, help="With --executor slurm: CPUs of each sampling job.")
    p_sc.add_argument("--executor", choices=("local", "slurm"), default="local",
                      help="slurm: the fit, background, sample and seeded stages as sbatch scripts in "
                           "<workdir>/slurm, <workdir>/slurm_sample and <workdir>/slurm_seeded; run the report stage "
                           "afterwards.")
    p_sc.add_argument("--python", default=None, help="With --executor slurm: Python of the jobs (default: this one).")
    p_sc.add_argument("--slurm-option", action="append", default=[], metavar="OPT",
                      help="Extra #SBATCH option, repeatable (e.g. --slurm-option=--partition=<partition>).")
    p_sc.add_argument("--slurm-env-setup", default="", help="Shell lines run first in each Slurm job.")
    p_sc.add_argument("--submit", action="store_true", help="With --executor slurm: submit the scripts.")
    p_sc.add_argument("--out-report", default="scalar_cloud.html", help="Output HTML report path.")
    p_sc.add_argument("--out-summary", default="scalar_cloud.tsv", help="Output TSV of the fits.")

    # ---------------------------------------------------------------------
    # echoes
    # ---------------------------------------------------------------------
    p_ec = sub.add_parser(
        "echoes",
        help="Search for echoes after the ringdown of a binary black hole (template of Abedi, Dykaar & Afshordi).",
        description=(
            "Echoes after the ringdown: copies of the end of the signal, of alternating sign and damped, every\n"
            "Delta t after the merger (Abedi, Dykaar & Afshordi, arXiv:1612.00266). Delta t is the delay of a\n"
            "reflecting structure one Planck length outside the horizon, from the remnant mass and spin of the PE\n"
            "file: about 0.3 s for a remnant of 68 solar masses. Each event has its own directory in --workdir.\n"
            "Stages:\n"
            "  prepare   : the PE file's settings, noise spectra, best samples and remnant; GWOSC strain of the event\n"
            "              and of --n-background off-source segments within an hour of it;\n"
            "  fit       : best fit without echoes (IMRPhenomXPHM), then the echo template added to it:\n"
            "              deviance D = 2 (lnL_echoes - lnL_no_echoes);\n"
            "  background: the fit without echoes injected into the off-source segments, same procedure (p-value);\n"
            "  combine   : the events together: the sum of their D against the sums of their backgrounds;\n"
            "  report    : HTML report with the search, the backgrounds and the combination.\n"
        ),
        formatter_class=argparse.RawTextHelpFormatter,
    )
    p_ec.add_argument("--event", nargs="+", default=["GW250114"],
                      help="Event name(s), as in the GWTC PE releases (GW250114: the release of its discovery paper).")
    p_ec.add_argument("--pe-file", default=None,
                      help="PE file to read instead of the event's Zenodo file (with a single --event).")
    p_ec.add_argument("--pe-label", default=None,
                      help="Analysis of the PE file: settings, noise spectra, remnant, starting point of the fit "
                           "(default: its IMRPhenomXPHM analysis).")
    p_ec.add_argument("--workdir", default="echoes", help="Work directory (one sub-directory per event).")
    p_ec.add_argument("--stages", nargs="+", default=["prepare", "fit", "background", "combine", "report"],
                      choices=["prepare", "fit", "background", "combine", "report"], help="Stages to run.")
    p_ec.add_argument("--duration", type=float, default=16.0,
                      help="Length of the analysed segments (s), from the start of the PE segment: the echoes that "
                           "end before its last 0.5 s are searched.")
    p_ec.add_argument("--sampling-frequency", type=float, default=2048.0, help="Sampling frequency of the fits (Hz).")
    p_ec.add_argument("--n-background", type=int, default=100,
                      help="Off-source injections of the background of each event.")
    p_ec.add_argument("--delay-credible", type=float, default=0.9,
                      help="The delay between echoes is searched in this central credible interval of the delay "
                           "predicted by the remnant samples.")
    p_ec.add_argument("--jobs", type=int, default=1, help="Local parallel processes (fit, background).")
    p_ec.add_argument("--out-report", default="echoes.html", help="Output HTML report path.")
    p_ec.add_argument("--out-summary", default="echoes.tsv", help="Output TSV of the events.")

    # ---------------------------------------------------------------------
    # stochastic
    # ---------------------------------------------------------------------
    p_sto = sub.add_parser(
        "stochastic",
        help="Predict the background of unresolved compact binaries, Omega_GW(f), against the upper limit.",
        description=(
            "Omega_GW(f) of the BBH, BNS and NSBH mergers that are not resolved individually. BBH: the masses and\n"
            "the rate shape of a Power Law + Peak or Multi Peak spectral-siren posterior (hubble_constant), normalized to the\n"
            "BBH rate at z = 0.2 of a rates TSV; BNS, NSBH: their local rates and the star-formation history.\n"
            "Compared with the upper limit from the data through April 2025, Omega_GW(25 Hz) <= 2.0e-9\n"
            "(arXiv:2608.23477), and with the LVK prediction from GWTC-5.0.\n"
        ),
        formatter_class=argparse.RawTextHelpFormatter,
    )
    p_sto.add_argument("--spectral-posterior", required=True,
                       help="hubble_constant work directory (--mass-model plp or mltp) or its posterior TSV.")
    p_sto.add_argument("--rates", required=True, help="TSV written by the rates mode (--out-rates).")
    p_sto.add_argument("--high-z", choices=("sfr", "posterior"), default="sfr",
                       help="BBH rate beyond the farthest detected events: the star-formation history (sfr), or the "
                            "fitted shape, which there is the prior's (posterior).")
    p_sto.add_argument("--z-horizon", type=float, default=None,
                       help="Redshift of the farthest detected events (default: from the work directory, else 1).")
    p_sto.add_argument("--n-draws", type=int, default=200, help="Posterior draws.")
    p_sto.add_argument("--out-report", default="stochastic.html", help="Output HTML report path.")
    p_sto.add_argument("--out-summary", default="stochastic.tsv",
                       help="Output TSV of Omega_GW(25 Hz) (the spectrum goes to <name>.spectrum.tsv).")
    p_sto.add_argument("--plots-dir", default="stochastic_plots", help="Directory for the plots.")

    # ---------------------------------------------------------------------
    # primordial_black_holes
    # ---------------------------------------------------------------------
    p_pbh = sub.add_parser(
        "primordial_black_holes",
        help="Upper limits on the fraction of dark matter in primordial black holes, from the merger rates.",
        description=(
            "Upper limits (90%) on f_PBH for primordial black holes of a single mass, early binaries (Raidal et al.\n"
            "2019, Hütsi et al. 2021) and late binaries in clusters (Phukon et al. 2021).\n"
            "0.2-1 Msun: the sensitive volume-time of the LVK sub-solar-mass searches, O4a + O4b (arXiv:2610.20276,\n"
            "Zenodo 23346454), no candidate: R_90 = 2.30 / VT. Above 1 Msun: the search-sensitivity injections of the\n"
            "rates mode, reweighted to equal-mass binaries in [m e^-w, m e^w], and the events whose chirp mass is in\n"
            "that window (all may be primordial, --attribute window; or none, --attribute none).\n"
            "Unequal masses: the map F_PBH(m1, m2) of the LVK (one limit per mass bin) and the limits on the total\n"
            "f_PBH of log-normal mass functions (Hütsi et al. 2021), from the (m1, m2) tables of the sub-solar\n"
            "searches and the injections.\n"
        ),
        formatter_class=argparse.RawTextHelpFormatter,
    )
    p_pbh.add_argument("--masses", nargs="+", type=float, default=None,
                       help="PBH masses [Msun] for the catalog part (default: 22 values from e^w to 150).")
    p_pbh.add_argument("--mass-window", type=float, default=0.2,
                       help="Half-width w of the mass window in ln m: binaries in [m e^-w, m e^w].")
    p_pbh.add_argument("--attribute", choices=("window", "none"), default="window",
                       help="Events that may be primordial: those with their chirp mass in the window (window), "
                            "or none, the observed events being astrophysical (none: tighter limits).")
    p_pbh.add_argument("--suppression", choices=("hutsi", "lvk"), default="hutsi",
                       help="Suppression of the early-binary rate: S1 S2 of Hütsi et al. 2021 (hutsi), or the fit "
                            "2.3e-3 f^-0.65 of the LVK sub-solar papers (lvk, which reproduces their limits).")
    p_pbh.add_argument("--no-sub-solar", dest="sub_solar", action="store_false",
                       help="Leave out the sub-solar searches (0.2-1 Msun).")
    p_pbh.add_argument("--lognormal-widths", nargs="+", type=float, default=[0.5, 1.0, 2.0],
                       help="Widths sigma (in ln m) of the log-normal mass functions of the unequal-mass limits.")
    p_pbh.add_argument("--lognormal-masses", nargs="+", type=float, default=None,
                       help="Peak masses m_c [Msun] of the log-normal mass functions (default: 24 values from 0.3 to 150).")
    p_pbh.add_argument("--no-extended", dest="extended", action="store_false",
                       help="Leave out the unequal masses: the map F_PBH(m1, m2) and the log-normal limits.")
    p_pbh.add_argument("--far-threshold", type=float, default=1.0, help="FAR threshold [1/yr] for injections and events.")
    p_pbh.add_argument(
        "--sensitivity-release",
        choices=list(RATES_SENSITIVITY_RELEASES),
        default=RATES_DEFAULT_RELEASE,
        help="LVK search-sensitivity release of the catalog part, as in the rates mode.",
    )
    p_pbh.add_argument("--sensitivity-file", default=None, help="Local LVK injection HDF file instead of the release.")
    p_pbh.add_argument("--out-limits", default="pbh_limits.tsv", help="Output TSV of the limits per mass; the unequal-mass tables go next to it (<name>.map.tsv, <name>.lognormal.tsv).")
    p_pbh.add_argument("--out-report", default="pbh_limits.html", help="Output HTML report path.")
    p_pbh.add_argument("--plots-dir", default="pbh_plots", help="Directory for the plots.")

    # ---------------------------------------------------------------------
    # neutron_star_eos
    # ---------------------------------------------------------------------
    p_eos = sub.add_parser(
        "neutron_star_eos",
        help="Constrain the neutron-star equation of state jointly from GW170817 and GW190425 (Lambda_1.4, R_1.4).",
        description=(
            "One equation of state for all neutron stars: the tidal deformabilities of the four stars follow\n"
            "Lambda(m) = Lambda_1.4 (m / 1.4 M_sun)^-6 (De et al. 2018). The likelihood of Lambda_1.4 is built\n"
            "from each event's PE samples of the measured combination Lambda~, with the PE priors on Lambda\n"
            "divided out; the events multiply. R_1.4 from Lambda_1.4 = 2.88e-6 (R / km)^7.5 (Annala et al. 2018).\n"
            "Published for GW170817 (common EOS, arXiv:1805.11581): Lambda_1.4 = 190 (+390 / -120).\n"
        ),
        formatter_class=argparse.RawTextHelpFormatter,
    )
    p_eos.add_argument("--events", nargs="+", choices=list(NS_EOS_EVENTS), default=list(NS_EOS_EVENTS),
                       help="Binary neutron stars to combine.")
    p_eos.add_argument("--spin-prior", choices=("low", "high"), default="low",
                       help="PE analyses with the low-spin (|chi| <= 0.05) or high-spin (|chi| <= 0.89) prior.")
    p_eos.add_argument("--lambda-max", type=float, default=5000.0,
                       help="Upper bound of the uniform PE priors on Lambda_1, Lambda_2.")
    p_eos.add_argument("--cache-dir", default=".cache_gwosc", help="Cache root of the GW170817 bundle.")
    p_eos.add_argument("--pe-cache", default=None, help="PE cache of the Zenodo files (default: that of hubble_constant).")
    p_eos.add_argument("--out-report", default="neutron_star_eos.html", help="Output HTML report path.")
    p_eos.add_argument("--out-summary", default="neutron_star_eos.tsv",
                       help="Output TSV of Lambda_1.4 and R_1.4 (the posteriors go to <name>.posterior.tsv).")
    p_eos.add_argument("--plots-dir", default="neutron_star_eos_plots", help="Directory for the plots.")

    # ---------------------------------------------------------------------
    # spin_population
    # ---------------------------------------------------------------------
    p_spin = sub.add_parser(
        "spin_population",
        help="Infer the BBH effective-spin distribution and its correlation with the mass ratio.",
        description=(
            "Hierarchical inference of chi_eff | q ~ N(mu_0 + alpha (q - 0.5), sigma) on [-1, 1] (Callister et al.\n"
            "2021; --no-correlation: alpha = 0) over the BBH events of hubble_constant's selection, with the LVK\n"
            "search-sensitivity injections for the selection effects. The other spin degrees of freedom are\n"
            "isotropic; masses and redshifts follow the fixed population of the rates mode. Sampler: emcee.\n"
        ),
        formatter_class=argparse.RawTextHelpFormatter,
    )
    p_spin.add_argument("--no-correlation", action="store_true", help="Gaussian chi_eff model without the q slope.")
    p_spin.add_argument("--sensitivity-release", choices=list(H0_SENSITIVITY_RELEASES), default=None,
                        help=f"Injections and catalogs (default: {DEFAULT_H0_RELEASE}).")
    p_spin.add_argument("--sensitivity-file", default=None, help="Local sensitivity file instead of the release.")
    p_spin.add_argument("--far-threshold", type=float, default=0.25, help="Events and found injections: FAR below this.")
    p_spin.add_argument("--snr-threshold", type=float, default=10.0, help="Found semi-analytic O1+O2 injections.")
    p_spin.add_argument("--min-mass", type=float, default=3.0, help="Both source-frame masses above it.")
    p_spin.add_argument("--exclude", nargs="*", default=list(H0_DEFAULT_EXCLUDE), help="Events left out.")
    p_spin.add_argument("--pe-cache", default=None, help="PE cache (default: that of hubble_constant).")
    p_spin.add_argument("--pe-samples", type=int, default=5000, help="PE samples per event.")
    p_spin.add_argument("--data-repo", choices=["zenodo", "s3", "galaxy"], default="zenodo",
                        help="Where the PE files are downloaded from: zenodo, s3 (the MinIO mirror, faster) or galaxy (the "
                             "public usegalaxy.org history). The files are the same, those of the latest Zenodo "
                             "versions: a file the mirror does not have comes from Zenodo.")
    p_spin.add_argument("--max-injections", type=int, default=250000,
                        help="Random subset of the found injections (0: all).")
    p_spin.add_argument("--walkers", type=int, default=20, help="emcee walkers.")
    p_spin.add_argument("--steps", type=int, default=1200, help="emcee steps (the first third is burn-in).")
    p_spin.add_argument("--out-report", default="spin_population.html", help="Output HTML report path.")
    p_spin.add_argument("--out-summary", default="spin_population.tsv",
                        help="Output TSV of the posterior quantiles (the samples go to <name>.posterior.tsv).")
    p_spin.add_argument("--plots-dir", default="spin_population_plots", help="Directory for the plots.")

    # ---------------------------------------------------------------------
    # lens_pairs
    # ---------------------------------------------------------------------
    p_lens = sub.add_parser(
        "lens_pairs",
        help="Screen every pair of BBH events for strong lensing (posterior overlap and time delay).",
        description=(
            "A strongly lensed signal arrives as repeated events with the same detector-frame masses, spins and\n"
            "sky position. Every pair of the selected BBH events is ranked by the posterior-overlap Bayes factor\n"
            "(Haris et al. 2018) times the ratio of the time-delay densities of galaxy-lensed and unrelated pairs,\n"
            "the tier-1 screen of the LVK lensing searches (GWTC-4.0: arXiv:2512.16347). The false-positive\n"
            "probability of a pair is its rank among all the pairs of the selection. A flagged pair is a\n"
            "candidate for joint parameter estimation, not a detection.\n"
        ),
        formatter_class=argparse.RawTextHelpFormatter,
    )
    p_lens.add_argument("--catalogs", nargs="+", default=list(LENS_DEFAULT_CATALOGS),
                        help="Catalogs whose events are paired: " + catalog_help() + ", or ALL (" + update_help()
                             + "). Default: GWTC-4, the O4a events of the LVK GWTC-4.0 lensing search.")
    p_lens.add_argument("--far-threshold", type=float, default=1.0, help="Events with a FAR at most this (per year).")
    p_lens.add_argument("--min-mass", type=float, default=3.0, help="Both source-frame masses above it (BBH).")
    p_lens.add_argument("--exclude", nargs="*", default=[], help="Events left out (full or common names).")
    p_lens.add_argument("--pe-cache", default=None, help="PE cache (default: that of hubble_constant).")
    p_lens.add_argument("--pe-samples", type=int, default=2000, help="PE samples per event.")
    p_lens.add_argument("--data-repo", choices=["zenodo", "s3", "galaxy"], default="zenodo",
                        help="Where the PE files are downloaded from: zenodo, s3 (the MinIO mirror, faster) or galaxy (the "
                             "public usegalaxy.org history). The files are the same, those of the latest Zenodo "
                             "versions: a file the mirror does not have comes from Zenodo.")
    p_lens.add_argument("--workers", type=int, default=4, help="Parallel PE downloads.")
    p_lens.add_argument("--keep-pe-files", action="store_true",
                        help="Keep the downloaded PE files (only the extracted samples are kept by default).")
    p_lens.add_argument("--fpp-threshold", type=float, default=0.01, help="Flag the pairs with an FPP at most this.")
    p_lens.add_argument("--seed", type=int, default=1, help="Random seed (sample subsets, lens population).")
    p_lens.add_argument("--out-report", default="lens_pairs.html", help="Output HTML report path.")
    p_lens.add_argument("--out-summary", default="lens_pairs.tsv",
                        help="Output TSV of all the pairs, ranked (the events go to <name>.events.tsv).")
    p_lens.add_argument("--plots-dir", default="lens_pairs_plots", help="Directory for the plots.")

    # ---------------------------------------------------------------------
    # event_selection
    # ---------------------------------------------------------------------
    p_sel = sub.add_parser(
        "event_selection",
        help="Select GW events based on physical criteria (mass, distance, spin, source class) and write a TSV.",
        description=(
            "Select events by simple cuts on source-frame masses, luminosity distance and chi_eff (GWOSC medians),\n"
            "the 90%% sky area (--area-max, from the skymaps) and/or a --preset class of sources. Cuts are optional; if a cut is not provided, it is not applied.\n"
        ),
        formatter_class=argparse.RawTextHelpFormatter,
    )
    p_sel.add_argument("--catalogs", required=True, nargs="+", help=f"Catalog keys, space-separated (e.g. {catalog_help()}). ALL takes them all except the updates "
             f"({update_help()}), which are used only when named.")
    p_sel.add_argument("--out-selection", default="event_selection.tsv", help="Output TSV path for the selected events.")
    p_sel.add_argument("--m1-min", type=float, default=None, help="Minimum primary mass (source frame).")
    p_sel.add_argument("--m1-max", type=float, default=None, help="Maximum primary mass (source frame).")
    p_sel.add_argument("--m2-min", type=float, default=None, help="Minimum secondary mass (source frame).")
    p_sel.add_argument("--m2-max", type=float, default=None, help="Maximum secondary mass (source frame).")
    p_sel.add_argument("--dl-min", type=float, default=None, help="Minimum luminosity distance (Mpc).")
    p_sel.add_argument("--dl-max", type=float, default=None, help="Maximum luminosity distance (Mpc).")
    p_sel.add_argument("--chi-eff-min", type=float, default=None, help="Minimum effective spin chi_eff.")
    p_sel.add_argument("--chi-eff-max", type=float, default=None, help="Maximum effective spin chi_eff.")
    p_sel.add_argument("--q-min", type=float, default=None,
                       help="Minimum mass ratio q = m2/m1 (GWOSC medians, source frame; q <= 1).")
    p_sel.add_argument("--q-max", type=float, default=None,
                       help="Maximum mass ratio q = m2/m1 (e.g. 0.35 for unequal masses).")
    p_sel.add_argument("--snr-min", type=float, default=None, help="Minimum network matched-filter SNR.")
    p_sel.add_argument("--p-astro-min", type=float, default=None,
                       help="Minimum probability of astrophysical origin p_astro (GWOSC: the pipeline ranking the "
                            "event best).")
    p_sel.add_argument("--far-max", type=float, default=None,
                       help="Maximum false-alarm rate, per year (GWOSC: the pipeline ranking the event best).")
    p_sel.add_argument("--runs", nargs="+", choices=list(EVENT_RUNS), default=None, metavar="RUN",
                       help=f"Observing runs of the events, from their GPS time: {' '.join(EVENT_RUNS)}.")
    p_sel.add_argument("--preset", choices=list(SOURCE_PRESETS), default=None,
                       help="Class of sources (the cuts apply on top): neutron-stars (a component below "
                            "--ns-max-mass), mass-gap (a component in --mass-gap), hierarchical (primary above "
                            "--pisn-gap-min, or chi_eff < 0 at 90%%: earlier-generation black holes).")
    p_sel.add_argument("--ns-max-mass", type=float, default=SC_NS_MAX, help="Maximum neutron-star mass (M_sun).")
    p_sel.add_argument("--mass-gap", nargs=2, type=float, metavar=("LO", "HI"), default=list(SC_MASS_GAP),
                       help="Lower mass gap between neutron stars and black holes (M_sun).")
    p_sel.add_argument("--pisn-gap-min", type=float, default=SC_PISN_MIN,
                       help="Lower edge of the pair-instability mass gap (M_sun; ~45-65 in the literature).")
    p_sel.add_argument("--out-plot", default=None,
                       help="Optional PNG of the selected events among all the events of the catalogs (m2 and D_L "
                            "against m1).")
    p_sel.add_argument("--detectors", nargs="+", default=None, metavar="DET",
                       help="Detectors of the event's network, among H L V (also K G; H1, HLV and H,L are read "
                            "too): keeps the events by the network GWOSC lists for them (one query per event "
                            "passing the other cuts; added to the TSV).")
    p_sel.add_argument("--detectors-match", choices=["all", "exact", "any"], default="all",
                       help="How --detectors is applied: all (the network holds all of them, others allowed), "
                            "exact (these detectors and no other), any (at least one of them).")
    p_sel.add_argument("--area-max", type=float, default=None,
                       help="Maximum sky area (deg²) of the --area-cred credible region, from the skymaps (read only "
                            "for the events passing the other cuts; events without a skymap are dropped).")
    p_sel.add_argument("--area-cred", type=_probability, default=0.9,
                       help="Credible level of --area-max: 0.9→A90, 0.5→A50.")
    p_sel.add_argument("--data-repo", choices=["galaxy", "zenodo", "s3"], default="zenodo",
                       help="Where the skymaps of --area-max are read from (as catalog_statistics).")
    _add_zenodo_version_arg(p_sel)

    # ---------------------------------------------------------------------
    # search_skymaps
    # ---------------------------------------------------------------------
    p_sky = sub.add_parser(
        "search_skymaps",
        help="Search GW sky localizations for a given sky position (RA/Dec), or for GRB and neutrino coincidences.",
        description=(
            "Given a sky position (RA/Dec in degrees) and catalogs,\n"
            "report which events contain that position above the requested credible level.\n"
            "Plotting: Hit skymaps are produced.\n"
            "With --counterparts grb neutrino: the multi-messenger coincidences of each GW map instead (an offline\n"
            "RAVEN): Fermi-GBM and Swift bursts within -1/+5 s, IceCube alert tracks (from June 2019) and point-source\n"
            "events (O1, O2) within +-500 s, scored by their overlap with the GW map and their chance probability.\n"
            "--skymap FILE searches given maps (e.g. a GraceDB alert) instead of, or besides, the catalogs.\n"
        ),
        formatter_class=argparse.RawTextHelpFormatter,
    )
    p_sky.add_argument("--catalogs", nargs="+", default=[], help=f"Catalog keys, space-separated (e.g. {catalog_help()}). ALL takes them all except the updates "
             f"({update_help()}), which are used only when named.")
    p_sky.add_argument("--ra-deg", type=float, default=None, help="Right ascension (deg); not with --counterparts.")
    p_sky.add_argument("--dec-deg", type=float, default=None, help="Declination (deg); not with --counterparts.")
    p_sky.add_argument("--counterparts", nargs="+", choices=["grb", "neutrino"], default=None,
                       help="Search the GRB and/or neutrino coincidences of each GW map instead of a position.")
    p_sky.add_argument("--sources", nargs="+", choices=["gbm", "swift", "icecube-alerts", "icecube-events"],
                       default=None, help="With --counterparts: the external catalogs (default: all those of the "
                                          "messengers).")
    p_sky.add_argument("--grb-window", nargs=2, type=float, default=None, metavar=("START", "END"),
                       help="With --counterparts: GRB time window around the merger, s (default -1 5, as RAVEN).")
    p_sky.add_argument("--neutrino-window", nargs=2, type=float, default=None, metavar=("START", "END"),
                       help="With --counterparts: neutrino time window around the merger, s (default -500 500).")
    p_sky.add_argument("--skymap", nargs="+", default=[], metavar="FILE",
                       help="With --counterparts: GW sky map files (FITS) to search, e.g. a GraceDB alert map.")
    p_sky.add_argument("--refresh-catalogs", action="store_true",
                       help="With --counterparts: download the external catalogs again (otherwise weekly).")
    p_sky.add_argument("--prob", type=_probability, default=0.9, help="Credible-level threshold (above 0, at most 1). Common values: 0.9, 0.5, 0.95.")
    p_sky.add_argument("--skymap-label", default="Mixed", help="Analysis whose skymap is used, one per event (default: Mixed; without one, Mixed, then "
                       "IMRPhenomXPHM_SpinTaylor, the GWTC-5.0 and GWTC-6.0 case, then the other waveforms in a fixed order). "
                       "'any': every map of every event; with --counterparts, one map per event, as Mixed.")
    p_sky.add_argument("--out-events", default="search_skymaps.tsv", help="Output TSV file (default: search_skymaps.tsv).")
    p_sky.add_argument("--out-report", default="search_skymaps.html", help="Optional output HTML report path for hits.")
    p_sky.add_argument("--plots-dir", default="sky_plots", help="Directory for hit plots (default: sky_plots).")
    p_sky.add_argument("--data-repo", choices=["galaxy", "zenodo", "s3"], default="zenodo", help="Where the skymaps are read from: zenodo (the release tarballs); s3 (the MinIO mirror, faster) or galaxy (staged collections, else the public usegalaxy.org history), when they hold the maps of the selected release version, else Zenodo (a staged collection must hold them).")
    _add_zenodo_version_arg(p_sky)

    # ---------------------------------------------------------------------
    # parameters_estimation
    # ---------------------------------------------------------------------
    p_pe = sub.add_parser(
        "parameters_estimation",
        help="Generate parameter-estimation plots (posteriors, strain, waveforms) for one event.",
        description=(
            "Generate PE plots (posteriors, skymap, strain overlays, PSD) for a single event.\n"
        ),
        formatter_class=argparse.RawTextHelpFormatter,
    )
    p_pe.add_argument("--out-report", default="parameters_estimation.html", help="Output HTML report path.")
    p_pe.add_argument("--src-name", dest="src_name", required=True, help="Source event name (e.g. GW231223_032836).")
    p_pe.add_argument("--data-repo", choices=["galaxy", "zenodo", "s3"], default="zenodo",
                      help="Where to download the PE file from: zenodo, s3 (the MinIO mirror) or galaxy (staged "
                           "collections, else the public usegalaxy.org history). The file itself is chosen in the "
                           "Zenodo listing: s3 and galaxy serve it when they have it, else it comes from Zenodo.")
    _add_zenodo_version_arg(p_pe, help=(
        "Read an older Zenodo release version of a catalog instead of the latest (e.g. --zenodo-version GWTC-3=v2 "
        "GWTC-4=v1), with any --data-repo. Versions are numbered from the oldest (v1); list them with the "
        "zenodo_releases mode."))
    p_pe.add_argument("--pe-vars", nargs="+", default=None, help=("Extra posterior sample variables to plot (space-separated). Example: --pe-vars chi_eff chi_p luminosity_distance."))
    p_pe.add_argument("--pe-pairs", nargs="+", default=None, help=("Extra 2D posterior pairs to plot as 'x:y' tokens. Example: --pe-pairs mass_1_source:mass_2_source chi_eff:chi_p."))
    p_pe.add_argument("--plots-dir", default="pe_plots", help="Directory for output PE plots (default: pe_plots).")
    p_pe.add_argument("--start", type=float, default=None, help="Seconds before GPS time for the overlay and q-transform windows (default 0.2; a BNS-like event without it gets the BNS profile).")
    p_pe.add_argument("--stop", type=float, default=None, help="Seconds after GPS time for the overlay and q-transform windows (default 0.1; a BNS-like event without it gets the BNS profile).")
    p_pe.add_argument("--fmin", type=float, default=None, help="Low frequency bound (Hz) of the overlay filtering and q-transform range (default 20; a BNS-like event without it gets the BNS profile).")
    p_pe.add_argument("--fmax", type=float, default=None, help="High frequency bound (Hz) of the overlay filtering and q-transform range (default 300; a BNS-like event without it gets the BNS profile).")
    p_pe.add_argument("--fs-low", dest="fmin", type=float, help=argparse.SUPPRESS)
    p_pe.add_argument("--fs-high", dest="fmax", type=float, help=argparse.SUPPRESS)
    p_pe.add_argument("--overlay-start", type=float, default=None, help="Override seconds before GPS time for the whitened overlay window.")
    p_pe.add_argument("--overlay-stop", type=float, default=None, help="Override seconds after GPS time for the whitened overlay window.")
    p_pe.add_argument("--overlay-fmin", type=float, default=None, help="Override low frequency bound (Hz) for overlay whitening/bandpass.")
    p_pe.add_argument("--overlay-fmax", type=float, default=None, help="Override high frequency bound (Hz) for overlay whitening/bandpass.")
    p_pe.add_argument("--q-start", type=float, default=None, help="Override seconds before GPS time for the q-transform window.")
    p_pe.add_argument("--q-stop", type=float, default=None, help="Override seconds after GPS time for the q-transform window.")
    p_pe.add_argument("--q-fmin", type=float, default=None, help="Override low frequency bound (Hz) for the q-transform.")
    p_pe.add_argument("--q-fmax", type=float, default=None, help="Override high frequency bound (Hz) for the q-transform.")
    p_pe.add_argument("--q-fscale", choices=["linear", "log"], default="log", help="Frequency axis scaling for q-transform plots (default: log).")

    # Renamed options (no legacy names)
    p_pe.add_argument(
        "--pe-label",
        default=None,
        help=(
            "PE label used to select posterior samples and metadata. "
            "If omitted and --waveform-engine is provided, the tool selects the closest PE label "
            "by substring match in the PE label. If both are omitted: the Mixed label for the posteriors, and for "
            "the strain overlay the IMRPhenomXPHM label when the Mixed one has no PSD."
        ),
    )
    p_pe.add_argument(
        "--waveform-engine",
        default=None,
        help="Waveform engine used to generate a time-domain waveform for strain overlay. If omitted, a sensible default engine is used for overlays.",
    )
    p_pe.add_argument("--no-skymap-3d", dest="skymap_3d", action="store_false",
                      help="Skip the 3D sky map (FITS map of the Zenodo skymap archive: credible volume, distance "
                           "by direction, host-galaxy candidates).")
    p_pe.add_argument("--galaxies", default="glade",
                      help="Galaxy catalog cross-matched with the 3D sky map: 'glade' (GLADE+ via VizieR, default), "
                           "a CSV/TSV file with ra, dec and dist [Mpc] or z columns, or 'none'.")
    p_pe.add_argument("--galaxy-max-area", type=float, default=100.0,
                      help="Largest 90 percent credible area (deg2) for which GLADE+ is queried (default: 100).")

    # ---------------------------------------------------------------------
    # build_unofficial_pe
    # ---------------------------------------------------------------------
    supported_unofficial = ", ".join(list_unofficial_pe_specs()) or "(none)"
    p_unoff = sub.add_parser(
        "build_unofficial_pe",
        help="Build an unofficial PESummary-compatible PE bundle from locally cached source files.",
        description=(
            "Build an unofficial PEDataRelease-style HDF5 bundle for a supported special-case event.\n\n"
            f"Supported events: {supported_unofficial}\n"
        ),
        formatter_class=argparse.RawTextHelpFormatter,
    )
    p_unoff.add_argument("--src-name", dest="src_name", required=True, help="Source event name (e.g. GW170817).")
    p_unoff.add_argument("--cache-dir", default=".cache_gwosc", help="Cache root where unofficial_pe/<bundle>.h5 will be written.")
    p_unoff.add_argument("--force", action="store_true", help="Force rebuilding the unofficial bundle even if a cached copy already exists and is up to date.")

    # ---------------------------------------------------------------------
    # zenodo_releases
    # ---------------------------------------------------------------------
    p_chk = sub.add_parser(
        "check_catalogs",
        help="Compare the catalogs published by GWOSC and Zenodo with the catalog registry.",
        description=(
            "Reports the GWOSC event lists and observing runs that gwtc_analysis/catalog_registry.py does not\n"
            "describe, and proposes for each new list a draft registry entry (its runs, and its Zenodo\n"
            "records found from the PE links of its events, with concept IDs, latest versions and skymap\n"
            "tarballs). Also reports registry records with a newer Zenodo version (used at run time anyway).\n"
        ),
        formatter_class=argparse.RawTextHelpFormatter,
    )
    p_chk.add_argument("--out-json", default=None, help="Optional JSON file with the full report.")
    p_chk.add_argument("--sample-events", type=int, default=3,
                       help="Events of each new list whose PE links are used to find its Zenodo records.")

    p_zen = sub.add_parser(
        "zenodo_releases",
        help="List the Zenodo release versions of each catalog (for --zenodo-version).",
        description=(
            "List the versions of the Zenodo PE/skymap releases, numbered from the oldest (v1).\n"
            "With --data-repo zenodo the latest version is used, unless --zenodo-version selects another.\n"
        ),
        formatter_class=argparse.RawTextHelpFormatter,
    )
    p_zen.add_argument("--catalogs", nargs="+", default=["ALL"], help="Catalog keys, space-separated (e.g. GWTC-3 GWTC-4). ALL key takes them all.")

    # where the public files of the modes without a --data-repo of their own are downloaded from
    for mode, files in (("rates", "the search-sensitivity injections"),
                        ("hubble_constant", "the PE files and the search-sensitivity injections"),
                        ("counterpart", "the PE file"), ("continuous_waves", "the LVK upper-limit files"),
                        ("primordial_black_holes", "the search-sensitivity injections and the sub-solar data release"),
                        ("area_law", "the GW250114 data release"), ("scalar_cloud", "the PE file"),
                        ("echoes", "the PE file"),
                        ("neutron_star_eos", "the PE files and the GWTC-1 products of GW170817"),
                        ("build_unofficial_pe", "the GWTC-1 products of GW170817")):
        p._mode_parsers[mode].add_argument(
            "--data-repo", choices=["zenodo", "s3", "galaxy"], default="zenodo",
            help=f"Where {files} are downloaded from: zenodo, their public sources (Zenodo, LIGO DCC); s3, the "
                 "MinIO mirror (faster); or galaxy, the public usegalaxy.org history. The files are the same: a "
                 "file the mirror does not have comes from its public source.")
    return p


def _print_zenodo_releases(catalogs: list[str]) -> None:
    from .data_repo import zenodo_release_parts, zenodo_release_versions

    if "ALL" in catalogs:
        catalogs = zenodo_catalogs()
    for cat in catalogs:
        parts = zenodo_release_parts(cat)
        for n, part in enumerate(parts, 1):
            title = cat if len(parts) == 1 else f"{cat} (part {n} of {len(parts)})"
            print(title)
            versions = zenodo_release_versions(part)
            for i, v in enumerate(versions, 1):
                latest = "  (latest, default)" if i == len(versions) else ""
                print(f"  v{i}  record {v['record_id']:>9}  {v['publication_date']}{latest}")


SETTINGS_MODES = ("galaxy_catalog", "hubble_constant")


def load_settings_file(path: str | Path) -> dict:
    """Option values from a JSON file, or a YAML one (.yaml/.yml, needs PyYAML)."""
    path = Path(path).expanduser()
    text = path.read_text()
    if path.suffix.lower() in (".yaml", ".yml"):
        try:
            import yaml
        except ImportError as e:
            raise ValueError(f"{path}: reading YAML needs PyYAML (pip install pyyaml), or use JSON") from e
        data = yaml.safe_load(text) or {}
    else:
        data = json.loads(text)
    if not isinstance(data, dict):
        raise ValueError(f"{path}: expected a mapping of option names to values")
    return data


def _apply_settings_file(p: argparse.ArgumentParser, argv) -> argparse.Namespace:
    """Parse, then, for a mode with --settings FILE, use the file's values as defaults and parse again, so that the
    command line still overrides them. Keys are long option names, with - or _; values are checked like the
    command line's (type and choices)."""
    args = p.parse_args(argv)
    if args.mode not in SETTINGS_MODES or not getattr(args, "settings", None):
        return args
    sp = p._mode_parsers[args.mode]
    actions = {a.dest: a for a in sp._actions if a.option_strings}
    data = load_settings_file(args.settings)
    defaults = {}
    for key, val in data.items():
        dest = str(key).lstrip("-").replace("-", "_")
        a = actions.get(dest)
        if a is None or dest in ("help", "settings"):
            raise ValueError(f"{args.settings}: unknown option {key!r} for {args.mode}")
        vals = val if isinstance(val, list) else [val]
        if a.type is not None and val is not None:
            vals = [a.type(v) for v in vals]
        if a.choices is not None and any(v not in a.choices for v in vals):
            raise ValueError(f"{args.settings}: {key} = {val!r} not among {list(a.choices)}")
        listy = isinstance(val, list) or a.nargs in ("+", "*") or isinstance(a, argparse._AppendAction)
        defaults[dest] = vals if listy else vals[0]
    sp._true_defaults = {d: sp.get_default(d) for d in actions}    # before the file's values replace them
    sp.set_defaults(**defaults)
    return p.parse_args(argv)


H0_ALL_METHODS_OPTS = ("workdir", "out_report", "out_summary", "settings")
H0_BRIGHT_OPTS = ("event", "pe_label", "pe_file", "cache_dir", "v_recession", "v_peculiar", "redshift", "sky_radius",
                  "viewing_angle", "pe_distance_prior", "selection", "population", "h0_range", "ra", "dec", "host",
                  "counterpart_class")
H0_BRIGHT_SHARED_OPTS = ("sensitivity_release", "sensitivity_file", "far_threshold", "snr_threshold", "pe_cache",
                         "data_repo")


def _true_default(sp: argparse.ArgumentParser, dest: str):
    """The parser's default of an option, not the value a --settings file put in its place."""
    return getattr(sp, "_true_defaults", {}).get(dest, sp.get_default(dest))


def _h0_method_dests(m: str, sp: argparse.ArgumentParser) -> set[str]:
    """The options (dests) of hubble_constant --method m."""
    if m == "bright":
        return set(H0_ALL_METHODS_OPTS + H0_BRIGHT_OPTS + H0_BRIGHT_SHARED_OPTS)
    if m == "joint":
        return set(H0_ALL_METHODS_OPTS + ("inputs",))
    return {a.dest for a in sp._actions} - set(H0_BRIGHT_OPTS) - {"inputs"}


def _set_report_options(args: argparse.Namespace, p: argparse.ArgumentParser, given: dict) -> None:
    """Every option of the run's mode (for hubble_constant, of its method), with its value, its default and whether
    it was set (`given`: the options as parsed, before the defaults resolved from the method), for the reports."""
    from .report import set_run_options

    sp = p._mode_parsers[args.mode]
    keep = _h0_method_dests(args.method, sp) | {"method"} if args.mode == "hubble_constant" else None
    rows = []
    for a in sp._actions:
        if not a.option_strings or a.dest == "help" or a.help == argparse.SUPPRESS or (keep and a.dest not in keep):
            continue
        v, d = getattr(args, a.dest, None), _true_default(sp, a.dest)
        set_ = given.get(a.dest) != d
        if isinstance(a, argparse._StoreFalseAction):       # --no-x: whether the flag was given
            v, d = not v, not d
        rows.append((a.option_strings[-1], v, d, set_))
    set_run_options(args.mode + (f" --method {args.method}" if args.mode == "hubble_constant" else ""), rows)


def _resolve_h0_method(args: argparse.Namespace, sp: argparse.ArgumentParser) -> None:
    """Refuse the options of another hubble_constant method (set away from their default), check what the method
    needs, and name the default work directory and outputs after the method."""
    m = args.method
    allowed = _h0_method_dests(m, sp)
    bad = [a.option_strings[-1] for a in sp._actions if a.option_strings and a.dest not in allowed | {"help", "method"}
           and getattr(args, a.dest) != _true_default(sp, a.dest)]
    if bad:
        raise ValueError(f"{', '.join(bad)}: not an option of hubble_constant --method {m}")
    if m == "joint" and not args.inputs:
        raise ValueError("--method joint needs --inputs DIR DIR ...")
    args.workdir = args.workdir or f"hubble_constant_{m}"
    if m in ("spectral", "dark"):
        if m == "spectral" and args.galaxy_catalog:
            raise ValueError("--galaxy-catalog makes the dark siren: use --method dark")
        sel = Path(args.workdir).expanduser() / "selection.json"
        recorded = None
        if sel.exists():
            recorded = "dark" if json.loads(sel.read_text()).get("galaxy_catalog") else "spectral"
        if "prepare" in args.stages:
            if m == "dark" and not args.galaxy_catalog:
                raise ValueError("--method dark needs --galaxy-catalog for the prepare stage "
                                 "(made by the galaxy_catalog mode)")
        elif recorded and recorded != m:
            raise ValueError(f"{args.workdir} is a {recorded}-siren work directory: use --method {recorded}")
        elif m == "dark" and not recorded and not args.galaxy_catalog:
            raise ValueError(f"{args.workdir} has not been prepared as a dark siren: run the prepare stage with "
                             "--galaxy-catalog")
    args.out_report = args.out_report or f"hubble_constant_{m}.html"
    args.out_summary = args.out_summary or f"hubble_constant_{m}.tsv"


def _record_options(args: argparse.Namespace, workdir: str | Path) -> None:
    """The resolved options of the run (command line and --settings file), in <workdir>/options_<mode>.json."""
    d = Path(workdir).expanduser()
    d.mkdir(parents=True, exist_ok=True)
    (d / f"options_{args.mode}.json").write_text(json.dumps(vars(args), indent=1, default=str))


def main(argv=None) -> int:
    try:
        p = build_parser()
        args = _apply_settings_file(p, argv)
        given = dict(vars(args))
        if args.mode == "hubble_constant":
            _resolve_h0_method(args, p._mode_parsers["hubble_constant"])
        if args.mode in SETTINGS_MODES:
            _record_options(args, args.workdir)
        _set_report_options(args, p, given)
        from . import mirror

        mirror.set_data_repo(getattr(args, "data_repo", None))      # public files: also from the S3 mirror with s3

        if args.mode == "catalog_statistics":
            from .catalogs import run_catalog_statistics
            catalogs = _parse_catalogs(args.catalogs)
            _validate_catalogs(catalogs)
            run_catalog_statistics(
                catalogs=catalogs,
                out_events_tsv=args.out_events,
                out_report_html=args.out_report,
                include_detectors=args.include_detectors,
                include_area=args.include_area,
                area_cred=args.area_cred,
                data_repo=args.data_repo,
                plots_dir=args.plots_dir,
                zenodo_versions=_parse_zenodo_versions(args.zenodo_version, args.data_repo),
            )
            return 0

        if args.mode == "rates":
            from .catalogs import run_merger_rates
            if args.far_threshold <= 0 or args.ns_max_mass <= 1:
                raise ValueError("--far-threshold must be > 0 and --ns-max-mass > 1")
            if args.n_draws < 1:
                raise ValueError("--n-draws must be >= 1")
            run_merger_rates(
                out_rates_tsv=args.out_rates,
                out_events_tsv=args.out_events,
                out_report_html=args.out_report,
                plots_dir=args.plots_dir,
                sensitivity_file=args.sensitivity_file,
                sensitivity_release=args.sensitivity_release,
                far_threshold=args.far_threshold,
                ns_max_mass=args.ns_max_mass,
                bbh_kappa=args.bbh_kappa,
                bbh_z_ref=args.bbh_z_ref,
                catalogs=_parse_catalogs(args.catalogs) if args.catalogs else None,
                snr_threshold=args.snr_threshold,
                bbh_mass_model=args.mass_model,
                population_posterior=args.population_posterior,
                n_draws=args.n_draws,
            )
            return 0

        if args.mode == "hubble_constant" and args.method == "bright":
            from .h0_bright import run_h0_bright
            run_h0_bright(
                event=args.event, workdir=args.workdir, out_report_html=args.out_report,
                out_summary_tsv=args.out_summary, pe_labels=args.pe_label, pe_file=args.pe_file,
                cache_dir=args.cache_dir, pe_cache=args.pe_cache,
                v_recession=tuple(args.v_recession) if args.v_recession else None,
                v_peculiar=tuple(args.v_peculiar) if args.v_peculiar else None,
                redshift=tuple(args.redshift) if args.redshift else None, sky_radius_deg=args.sky_radius,
                viewing_angle_constraint=tuple(args.viewing_angle) if args.viewing_angle else None,
                selection=args.selection, sensitivity_release=args.sensitivity_release,
                sensitivity_file=args.sensitivity_file, far_threshold=args.far_threshold,
                snr_threshold=args.snr_threshold, h0_range=tuple(args.h0_range), population=args.population,
                pe_distance_prior=args.pe_distance_prior, ra_deg=args.ra, dec_deg=args.dec, host=args.host,
                counterpart_class=args.counterpart_class,
            )
            return 0

        if args.mode == "hubble_constant" and args.method == "joint":
            from .h0_joint import run_h0_joint
            run_h0_joint(args.inputs, workdir=args.workdir, out_report_html=args.out_report,
                         out_summary_tsv=args.out_summary)
            return 0

        if args.mode == "hubble_constant":
            from .hubble_constant import run_hubble_constant
            if args.far_threshold <= 0 or args.pe_samples < 10 or args.parallel < 1 or not 0 < args.min_ess_fraction <= 1:
                raise ValueError("--far-threshold must be > 0, --pe-samples >= 10, --parallel >= 1 and "
                                 "--min-ess-fraction in (0, 1]")
            run_hubble_constant(
                method=args.method,
                stages=args.stages,
                workdir=args.workdir,
                out_report_html=args.out_report,
                out_summary_tsv=args.out_summary,
                sensitivity_release=args.sensitivity_release,
                sensitivity_file=args.sensitivity_file,
                catalogs=_parse_catalogs(args.catalogs) if args.catalogs else None,
                far_threshold=args.far_threshold,
                snr_threshold=args.snr_threshold,
                min_mass=args.min_mass,
                exclude=args.exclude,
                pe_cache=args.pe_cache,
                keep_pe_files=args.keep_pe_files,
                seeds=args.seeds,
                parallel=args.parallel,
                mass_model=args.mass_model,
                nlive=args.nlive,
                npool=args.npool,
                naccept=args.naccept,
                pe_samples=args.pe_samples,
                inj_fraction=args.inj_fraction,
                min_ess_fraction=args.min_ess_fraction,
                probe_points=args.probe_points,
                reweight_pe_samples=args.reweight_pe_samples,
                icarogw_python=args.icarogw_python,
                galaxy_catalog=args.galaxy_catalog,
                executor=args.executor,
                slurm_options=args.slurm_option,
                slurm_env_setup=args.slurm_env_setup,
                submit=args.submit,
                reweight_jobs=args.reweight_jobs,
                neff_pe=args.neff_pe,
                neff_inj=args.neff_inj,
            )
            return 0

        if args.mode == "galaxy_catalog":
            from .galaxy_catalog import run_galaxy_catalog

            cols = None
            if args.columns:
                bad = [c for c in args.columns if "=" not in c]
                if bad:
                    raise ValueError(f"--columns expects NAME=COLUMN, got {bad}")
                cols = dict(c.split("=", 1) for c in args.columns)
            nint = args.nintegration if str(args.nintegration).startswith("logspace:") else int(args.nintegration)
            run_galaxy_catalog(
                stages=args.stages, workdir=args.workdir, source=args.source, galaxies=args.galaxies,
                input_catalog=args.input_catalog, columns=cols, band=args.band, angle_unit=args.angle_unit,
                sigmaz=args.sigmaz, sigmaz_relative=args.sigmaz_relative, where=args.where,
                glade_types=args.glade_types, glade_redshift=args.glade_redshift, glade_sigmaz=args.glade_sigmaz,
                input_format=args.input_format, nside=args.nside, nside_mthr=args.nside_mthr,
                mthr_percentile=args.mthr_percentile, epsilon=args.epsilon, nintegration=nint,
                numsigma=args.numsigma, zmin=args.zmin, zcut=args.zcut, ptype=args.ptype, nshards=args.nshards, jobs=args.jobs,
                executor=args.executor, slurm_options=args.slurm_option, slurm_env_setup=args.slurm_env_setup,
                slurm_assembly_options=args.slurm_assembly_option,
                submit=args.submit, icarogw_python=args.icarogw_python, out_report_html=args.out_report,
            )
            return 0

        if args.mode == "scalar_cloud":
            from .scalar_cloud_mode import run_scalar_cloud

            if args.npool < 1:
                raise ValueError("--npool >= 1 is needed")
            run_scalar_cloud(
                event=args.event, workdir=args.workdir, stages=args.stages, pe_file=args.pe_file,
                pe_label=args.pe_label, sampling_frequency=args.sampling_frequency, n_background=args.n_background,
                jobs=args.jobs, executor=args.executor, python=args.python, slurm_options=args.slurm_option,
                slurm_env_setup=args.slurm_env_setup, submit=args.submit, sample_models=args.sample_models,
                tau_d=args.tau_d, npool=args.npool, out_report_html=args.out_report, out_summary_tsv=args.out_summary,
            )
            return 0

        if args.mode == "echoes":
            from .echoes_mode import run_echoes

            if args.n_background < 1 or args.jobs < 1:
                raise ValueError("--n-background and --jobs must be >= 1")
            run_echoes(
                events=args.event, workdir=args.workdir, stages=args.stages, pe_file=args.pe_file,
                pe_label=args.pe_label, duration=args.duration, sampling_frequency=args.sampling_frequency,
                n_background=args.n_background, delay_credible=args.delay_credible, jobs=args.jobs,
                out_report_html=args.out_report, out_summary_tsv=args.out_summary,
            )
            return 0

        if args.mode == "counterpart":
            from .counterpart import run_counterpart
            if args.pe_distance_prior:
                raise ValueError("--pe-distance-prior is not used by counterpart (its distances are the PE posterior "
                                 "as released); it is an option of hubble_constant --method bright")
            run_counterpart(
                event=args.event, ra_deg=args.ra, dec_deg=args.dec, pe_labels=args.pe_label, pe_file=args.pe_file,
                cache_dir=args.cache_dir, pe_cache=args.pe_cache,
                v_recession=tuple(args.v_recession) if args.v_recession else None,
                v_peculiar=tuple(args.v_peculiar) if args.v_peculiar else None,
                redshift=tuple(args.redshift) if args.redshift else None, sky_radius_deg=args.sky_radius,
                viewing_angle_constraint=tuple(args.viewing_angle) if args.viewing_angle else None,
                sky_map=args.sky_map, host=args.host, counterpart_class=args.counterpart_class,
                out_report_html=args.out_report, out_summary_tsv=args.out_summary, plots_dir=args.plots_dir,
            )
            return 0

        if args.mode == "continuous_waves":
            from .continuous_waves import GW190728_BOSON_MASS_EV, run_continuous_waves

            custom = args.boson_mass is not None
            if custom and not 0 < args.boson_mass[0] <= args.boson_mass[1] <= args.boson_mass[2]:
                raise ValueError("--boson-mass LOW MID HIGH: positive and in increasing order")
            run_continuous_waves(boson_mass_ev=tuple(args.boson_mass) if custom else GW190728_BOSON_MASS_EV,
                                 boson_label=args.boson_label or ("given band" if custom else "GW190728 (scalar_cloud)"),
                                 out_report_html=args.out_report, out_summary_tsv=args.out_summary,
                                 plots_dir=args.plots_dir, refresh=args.refresh)
            return 0

        if args.mode == "area_law":
            from .area_law import run_area_law
            run_area_law(src_name=args.src_name, cache_dir=args.cache_dir, with_imr=args.with_imr,
                         out_report_html=args.out_report, out_summary_tsv=args.out_summary, plots_dir=args.plots_dir)
            return 0

        if args.mode == "stochastic":
            from .stochastic import run_stochastic
            if args.n_draws < 10:
                raise ValueError("--n-draws must be >= 10")
            run_stochastic(args.spectral_posterior, args.rates, n_draws=args.n_draws, high_z=args.high_z,
                           z_horizon=args.z_horizon, out_report_html=args.out_report, out_summary_tsv=args.out_summary,
                           plots_dir=args.plots_dir)
            return 0

        if args.mode == "primordial_black_holes":
            from .primordial_black_holes import run_primordial_black_holes
            if args.far_threshold <= 0:
                raise ValueError("--far-threshold must be > 0")
            run_primordial_black_holes(masses=args.masses, mass_window=args.mass_window, attribute=args.attribute,
                                       suppression=args.suppression, far_threshold=args.far_threshold,
                                       sensitivity_file=args.sensitivity_file,
                                       sensitivity_release=args.sensitivity_release, sub_solar=args.sub_solar,
                                       out_limits_tsv=args.out_limits, out_report_html=args.out_report,
                                       plots_dir=args.plots_dir, extended=args.extended,
                                       lognormal_widths=args.lognormal_widths, lognormal_masses=args.lognormal_masses)
            return 0

        if args.mode == "neutron_star_eos":
            from .ns_eos import run_ns_eos
            run_ns_eos(events=args.events, spin_prior=args.spin_prior, lambda_max=args.lambda_max,
                       cache_dir=args.cache_dir, pe_cache=args.pe_cache, out_report_html=args.out_report,
                       out_summary_tsv=args.out_summary, plots_dir=args.plots_dir)
            return 0

        if args.mode == "spin_population":
            from .spin_population import run_spin_population
            if args.pe_samples < 100 or args.walkers < 6 or args.steps < 100 or args.max_injections < 0:
                raise ValueError("--pe-samples >= 100, --walkers >= 6, --steps >= 100 and --max-injections >= 0 "
                                 "are needed")
            run_spin_population(sensitivity_release=args.sensitivity_release, sensitivity_file=args.sensitivity_file,
                                far_threshold=args.far_threshold, snr_threshold=args.snr_threshold,
                                min_mass=args.min_mass, exclude=args.exclude, pe_cache=args.pe_cache,
                                pe_samples=args.pe_samples, max_injections=args.max_injections or None,
                                correlated=not args.no_correlation, n_walkers=args.walkers, n_steps=args.steps,
                                data_repo=args.data_repo, out_report_html=args.out_report,
                                out_summary_tsv=args.out_summary, plots_dir=args.plots_dir)
            return 0

        if args.mode == "lens_pairs":
            from .lens_pairs import run_lens_pairs
            catalogs = _parse_catalogs(args.catalogs)
            _validate_catalogs(catalogs)
            if args.pe_samples < 200:
                raise ValueError("--pe-samples >= 200 is needed for the kernel densities")
            if args.workers < 1 or not 0 < args.fpp_threshold <= 1:
                raise ValueError("--workers >= 1 and --fpp-threshold in (0, 1] are needed")
            run_lens_pairs(catalogs=catalogs, far_threshold=args.far_threshold, min_mass=args.min_mass,
                           exclude=args.exclude, pe_cache=args.pe_cache, pe_samples=args.pe_samples,
                           data_repo=args.data_repo, workers=args.workers, keep_pe_files=args.keep_pe_files,
                           fpp_threshold=args.fpp_threshold, seed=args.seed, out_report_html=args.out_report,
                           out_summary_tsv=args.out_summary, plots_dir=args.plots_dir)
            return 0

        if args.mode == "event_selection":
            from .event_selection import parse_detectors, run_event_selection
            catalogs = _parse_catalogs(args.catalogs)
            _validate_catalogs(catalogs)
            try:
                detectors = parse_detectors(args.detectors) if args.detectors else None
            except ValueError as e:
                p._mode_parsers["event_selection"].error(f"--detectors: {e}")
            run_event_selection(
                catalogs=catalogs,
                out_tsv=args.out_selection,
                m1_min=args.m1_min,
                m1_max=args.m1_max,
                m2_min=args.m2_min,
                m2_max=args.m2_max,
                dl_min=args.dl_min,
                dl_max=args.dl_max,
                chi_eff_min=args.chi_eff_min,
                chi_eff_max=args.chi_eff_max,
                preset=args.preset,
                ns_max_mass=args.ns_max_mass,
                mass_gap=tuple(args.mass_gap),
                pisn_gap_min=args.pisn_gap_min,
                out_plot=args.out_plot,
                area_max=args.area_max,
                area_cred=args.area_cred,
                data_repo=args.data_repo,
                zenodo_versions=_parse_zenodo_versions(args.zenodo_version, args.data_repo),
                detectors=detectors,
                detectors_match=args.detectors_match,
                q_min=args.q_min, q_max=args.q_max, snr_min=args.snr_min, p_astro_min=args.p_astro_min,
                far_max=args.far_max, runs=args.runs,
            )
            return 0

        if args.mode == "search_skymaps":
            from .search_skymaps import run_search_skymaps
            catalogs = _parse_catalogs(args.catalogs) if args.catalogs else []
            if catalogs:
                _validate_catalogs(catalogs)
            if args.counterparts:
                from .coincidence import run_coincidences

                if args.ra_deg is not None or args.dec_deg is not None:
                    raise ValueError("--counterparts searches the GW maps for counterparts: no --ra-deg/--dec-deg")
                if not catalogs and not args.skymap:
                    raise ValueError("--counterparts needs --catalogs and/or --skymap")
                if args.data_repo != "zenodo" and catalogs:
                    raise ValueError("--counterparts reads the catalog skymaps from Zenodo (--data-repo zenodo)")
                windows = {k: tuple(v) for k, v in (("grb", args.grb_window), ("neutrino", args.neutrino_window)) if v}
                out_tsv = "coincidences.tsv" if args.out_events == "search_skymaps.tsv" else args.out_events
                out_html = "coincidences.html" if args.out_report == "search_skymaps.html" else args.out_report
                run_coincidences(catalogs=catalogs, skymaps=args.skymap, messengers=args.counterparts,
                                 sources=args.sources, windows=windows, prob=args.prob, skymap_label=args.skymap_label,
                                 zenodo_versions=_parse_zenodo_versions(args.zenodo_version, args.data_repo),
                                 out_tsv=out_tsv, out_report=out_html,
                                 plots_dir="coincidence_plots" if args.plots_dir == "sky_plots" else args.plots_dir,
                                 refresh=args.refresh_catalogs)
                return 0
            if args.ra_deg is None or args.dec_deg is None or not catalogs:
                raise ValueError("search_skymaps needs --catalogs, --ra-deg and --dec-deg (or --counterparts)")
            run_search_skymaps(
                catalogs=catalogs,
                out_events_tsv=args.out_events,
                out_report_html=args.out_report,
                ra_deg=args.ra_deg,
                dec_deg=args.dec_deg,
                prob=args.prob,
                plots_dir=args.plots_dir,
                data_repo=args.data_repo,
                skymap_label=args.skymap_label,
                zenodo_versions=_parse_zenodo_versions(args.zenodo_version, args.data_repo),
            )
            return 0

        if args.mode == "parameters_estimation":
            from .parameters_estimation import run_parameters_estimation
            out = run_parameters_estimation(
                src_name=args.src_name,
                plots_dir=args.plots_dir,
                start=args.start,
                stop=args.stop,
                fmin=args.fmin,
                fmax=args.fmax,
                overlay_start=args.overlay_start,
                overlay_stop=args.overlay_stop,
                overlay_fmin=args.overlay_fmin,
                overlay_fmax=args.overlay_fmax,
                q_start=args.q_start,
                q_stop=args.q_stop,
                q_fmin=args.q_fmin,
                q_fmax=args.q_fmax,
                q_fscale=args.q_fscale,
                pe_label=_none_if_empty(args.pe_label),
                waveform_engine=_none_if_empty(args.waveform_engine),
                out_report_html=args.out_report,
                data_repo=args.data_repo,
                pe_vars=args.pe_vars,
                pe_pairs=args.pe_pairs,
                zenodo_versions=_parse_zenodo_versions(args.zenodo_version, args.data_repo, any_repo=True),
                skymap_3d=args.skymap_3d,
                galaxies=args.galaxies,
                galaxy_max_area=args.galaxy_max_area,
            )
            # Small manifest (like your previous behavior)
            for k, v in out.items():
                if isinstance(v, list):
                    print(f"[pe] {k}: {len(v)} file(s)")
                else:
                    print(f"[pe] {k}: {v}")
            return 0

        if args.mode == "build_unofficial_pe":
            out = build_unofficial_pe_bundle(
                args.src_name,
                cache_dir=args.cache_dir,
                log_cb=print,
                force_rebuild=bool(args.force),
            )
            if out is None:
                supported = ", ".join(list_unofficial_pe_specs()) or "(none)"
                if get_unofficial_pe_spec(args.src_name) is None:
                    raise ValueError(
                        f"No unofficial PE bundle recipe is registered for {args.src_name}. Supported events: {supported}"
                    )
                raise ValueError(
                    f"Unofficial PE bundle recipe for {args.src_name} exists, but required source files are missing. "
                    "See warnings above for the expected paths."
                )
            print(out)
            return 0

        if args.mode == "check_catalogs":
            from .catalog_check import run_check_catalogs

            run_check_catalogs(out_json=args.out_json, sample_events=args.sample_events)
            return 0

        if args.mode == "zenodo_releases":
            catalogs = _parse_catalogs(args.catalogs)
            bad = [c for c in catalogs if c != "ALL" and c not in zenodo_catalogs()]
            if bad:
                raise ValueError(
                    f"No Zenodo release for: {', '.join(bad)}. "
                    f"Catalogs with Zenodo releases: {', '.join(zenodo_catalogs())}"
                )
            _print_zenodo_releases(catalogs)
            return 0

        raise SystemExit(f"Unsupported mode {args.mode}")

    except ValueError as e:
        # User error → clean message, no traceback
        print(f"Error: {e}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
