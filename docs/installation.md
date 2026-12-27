# Installation

`gwtc_analysis` runs on Linux and macOS with Python 3.10 or later. It is distributed as a **Python
package on conda-forge and on PyPI**, as a **Docker image** and as a **Galaxy tool**; each release is archived on **Zenodo**:

| Distribution | Where | Install |
|---|---|---|
| Conda package `gwtc_analysis` | [conda-forge/gwtc_analysis](https://anaconda.org/conda-forge/gwtc_analysis){ target="_blank" rel="noopener" } | `conda install -c conda-forge gwtc_analysis` |
| PyPI package `gwtc_analysis` | [pypi.org/project/gwtc_analysis](https://pypi.org/project/gwtc_analysis/){ target="_blank" rel="noopener" } | `pip install gwtc_analysis` |
| Docker image `gwtc-tool` | [Docker Hub](https://hub.docker.com/r/danielsentenac/gwtc-tool/){ target="_blank" rel="noopener" } | `docker pull danielsentenac/gwtc-tool` |
| Galaxy tool `gwtc_analysis` | [usegalaxy.eu](https://usegalaxy.eu/root?tool_id=toolshed.g2.bx.psu.edu/repos/iuc/gwtc_analysis/gwtc_analysis){ target="_blank" rel="noopener" } | nothing to install: the tool runs from the browser on the Galaxy server |
| Source | [GitHub](https://github.com/danielsentenac/gwtc_analysis){ target="_blank" rel="noopener" } | `pip install -e .` |
| Archived release (citable) | [Zenodo, DOI 10.5281/zenodo.23077807](https://doi.org/10.5281/zenodo.23077807){ target="_blank" rel="noopener" } (all versions; the latest is opened) | download the zip of a version, unpack it, then `pip install .` in its folder |

The Docker image is the recommended choice for reproducibility and for workflow systems (CI
pipelines, computing clusters).

## From Docker

```bash
docker pull danielsentenac/gwtc-tool
docker run --rm -u $(id -u):$(id -g) -v "$PWD":/work -w /work danielsentenac/gwtc-tool gwtc_analysis -h
```

`-u $(id -u):$(id -g)` runs the tool as you, so the files it writes in the current directory belong to you
rather than to root. The image works under any uid.

## From conda-forge

```bash
conda install -c conda-forge gwtc_analysis
gwtc_analysis -h
```

## From PyPI

```bash
pip install gwtc_analysis
gwtc_analysis -h
```

PyPI displays the project as `gwtc-analysis`, the spelling of its first registration; package names are
normalized, so `gwtc_analysis` and `gwtc-analysis` are the same project, and the package, its files, the
import name and the command are all `gwtc_analysis`.

The PyPI package declares only the light dependencies (numpy, pandas, matplotlib, minio, requests). The
modes that read PE files, strain and skymaps also need the gravitational-wave software stack (GWpy,
PESummary, PyCBC, ligo.skymap, LALSuite, h5py, astropy): install it first, for instance in an IGWN conda
environment, or use the conda-forge package or the Docker image.

## From Galaxy

The [Galaxy tool](https://usegalaxy.eu/root?tool_id=toolshed.g2.bx.psu.edu/repos/iuc/gwtc_analysis/gwtc_analysis){ target="_blank" rel="noopener" }
is a web interface to `gwtc_analysis`, an alternative to the command line: there is nothing to install,
the tool runs on the Galaxy server (usegalaxy.eu) and is driven from the browser. The analysis (the mode)
is chosen in a menu and its options are filled in a form; the help text of each field names the
command-line option it sets (for instance `--catalogs`), so this documentation applies to both. **Run
Tool** submits the job, and its outputs (reports, tables, plots) arrive in the Galaxy history, in the right
panel, where they can be viewed, downloaded or passed to other Galaxy tools.

!!! note "Version of the Galaxy tool"
    On 27 December 2026 the tool on usegalaxy.eu is version 0.10.0: it has the catalogs up to GWTC-5.0, not GWTC-6.0.
    The update to 0.11.0 is [under review](https://github.com/galaxyproject/tools-iuc/pull/9327). Until it is
    installed, use the conda-forge or PyPI package or the Docker image for GWTC-6.0.

![The gwtc_analysis tool form on usegalaxy.eu](img/galaxy_tool.png)

## From source

The PE and strain modes need the gravitational-wave software stack (GWpy, PESummary, PyCBC,
ligo.skymap, LALSuite), which is easiest to get from the IGWN conda environments:

```bash
git clone https://github.com/danielsentenac/gwtc_analysis
cd gwtc_analysis
conda activate igwn          # or any environment with the GW stack
pip install -e .
gwtc_analysis -h
```

Installing the package (from conda-forge, PyPI or Docker) provides the `gwtc_analysis` command used
throughout this documentation. From a source checkout that is not installed, `python -m gwtc_analysis.cli`
is equivalent.

## icarogw, for the `hubble_constant` mode

The `sample`, `combine` and `reweight` stages of [`hubble_constant`](modes/hubble-constant.md) need
[icarogw](https://github.com/icarogw-developers/icarogw) [\[57\]](references.md#ref-57) and bilby [\[58\]](references.md#ref-58). icarogw requires Python ≥ 3.12
and is not on PyPI, so it usually lives in an environment of its own:

```bash
conda create -n icarogw python=3.12
conda activate icarogw
export TMPDIR=~/tmp                                                  # the torch wheels are large
pip install torch --index-url https://download.pytorch.org/whl/cpu   # CPU torch first, not the CUDA build
pip install git+https://github.com/icarogw-developers/icarogw.git
```

The mode is then pointed to that interpreter with `--icarogw-python ~/.conda/envs/icarogw/bin/python`.
It runs icarogw in CPU mode and puts the environment's `lib/` on `LD_LIBRARY_PATH` itself.

!!! tip "numpy version"
    If other packages in the icarogw environment need an older numpy (for instance ligo.skymap), pin
    it: `pip install numpy==2.1.1 scipy==1.14.1` worked.

## Caches

Downloads are cached so that each file is fetched once:

| Directory | Content |
|---|---|
| `~/.cache_gwtc_analysis/zenodo` | Zenodo version listings (one day) and sensitivity-injection files |
| `~/.cache_gwtc_analysis/pe_catalog` | PE files and samples of `hubble_constant` (all methods), `spin_population`, `lens_pairs`, `neutron_star_eos`, `counterpart`, `scalar_cloud` and `echoes` (`$GWTC_PE_CACHE` or `--pe-cache` to move it) |
| `~/.cache_gwtc_analysis/galaxies` | Galaxy catalogs downloaded for `galaxy_catalog` (GLADE+; `$GWTC_GALAXY_CACHE`) |
| `~/.cache_gwtc_analysis/skymaps` | 3D sky maps of `parameters_estimation` and `counterpart` (`$GWTC_SKYMAP_CACHE`) |
| `~/.cache_gwtc_analysis/coincidence` | GRB and neutrino catalogs of `search_skymaps --counterparts` (`$GWTC_COINCIDENCE_CACHE`) |
| `~/.cache_gwtc_analysis/continuous_waves` | LVK continuous-wave upper-limit tables (`$GWTC_CW_CACHE`) |
| `.cache_gwosc/` | Skymap tarballs and the PE index, per Zenodo record; the unofficial GW170817 bundle (`unofficial_pe/`) |
| `~/.gwcache` | Public GWTC-1 products for GW170817, supplementary PSDs |
