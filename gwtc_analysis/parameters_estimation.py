from __future__ import annotations

"""
GW event parameter-estimation (PE) plotting pipeline.

This module provides a Galaxy/MMODA-friendly entry point:

    run_parameters_estimation(...) -> dict

Supported data repositories (data_repo):
  - "s3"     : MinIO bucket "gwtc"
  - "zenodo" : public Zenodo PEDataRelease records
  - "galaxy" : PE files staged by Galaxy collections under ./galaxy_inputs
              (expected collection directories: GWTC-2.1-PE, GWTC-3-PE, GWTC-4-PE, GWTC-5-PE, GWTC-6-PE).
              If no staged file is found, falls back to downloading from the public
              usegalaxy.org published history over HTTP (anonymous, no API key).
  - "local"  : look for PEDataRelease file in plots_dir (kept for dev/debug)

Notes
-----
- The control-flow uses a notebook-like `go_next_cell` flag to preserve behaviour/logs.
- The last run outputs are stored in the module global `LAST_RESULT`.
"""

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional

import html
import os
import json
import re
import threading
import warnings

import requests

from . import net
from .data_repo import resolve_zenodo_records, zenodo_catalogs
from .pe_supplements import fill_missing_psds, fill_missing_skymaps
from .report import note_pe_source, options_html, record_pe_file
from .unofficial_pe import build_unofficial_pe_bundle


# ---------------------------------------------------------------------
# Result container
# ---------------------------------------------------------------------


@dataclass
class PEResult:
    """Collected outputs from a PE run."""
    fig_distribution: List[Any] = field(default_factory=list)
    fig_strain: List[Any] = field(default_factory=list)
    fig_psd: List[Any] = field(default_factory=list)
    fig_skymap: List[Any] = field(default_factory=list)
    tool_log: List[str] = field(default_factory=list)

    # raw filenames (always populated, even if ODA is unavailable)
    files_distribution: List[str] = field(default_factory=list)
    files_strain: List[str] = field(default_factory=list)
    files_psd: List[str] = field(default_factory=list)
    files_skymap: List[str] = field(default_factory=list)


LAST_RESULT: Optional[PEResult] = None


# ---------------------------------------------------------------------
# Zenodo PE helpers
# ---------------------------------------------------------------------

USER_AGENT = "gwtc_analysis (https://github.com/danielsentenac/gwtc_analysis)"

def _tqdm_or_none():
    try:
        from tqdm.auto import tqdm  # type: ignore
        return tqdm
    except Exception:
        return None


def _download_http_with_progress(
    url: str,
    out_path: Path,
    *,
    desc: str = "download",
    chunk_size: int = 1024 * 1024,
) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)

    headers = {"User-Agent": USER_AGENT, "Accept": "*/*"}
    tqdm = _tqdm_or_none()

    with requests.get(url, stream=True, headers=headers, allow_redirects=True, timeout=(10, 300)) as r:
        r.raise_for_status()
        total = r.headers.get("Content-Length")
        total_size = int(total) if total and total.isdigit() else None

        pbar = tqdm(total=total_size, unit="B", unit_scale=True, desc=desc) if tqdm else None
        # written to a .part file, renamed only when complete: an interrupted download must not stay in the cache
        # as a truncated file that every later run takes for a finished one
        tmp = out_path.with_name(out_path.name + ".dl")
        got = 0
        try:
            with tmp.open("wb") as f:
                for chunk in r.iter_content(chunk_size=chunk_size):
                    if not chunk:
                        continue
                    f.write(chunk)
                    got += len(chunk)
                    if pbar is not None:
                        pbar.update(len(chunk))
        finally:
            if pbar is not None:
                pbar.close()
        encoded = r.headers.get("Content-Encoding", "identity").lower() not in ("", "identity")
        if total_size is not None and not encoded and got != total_size:    # decoded sizes differ from the header
            tmp.unlink(missing_ok=True)
            raise OSError(f"{url}: received {got} of {total_size} bytes")
        tmp.replace(out_path)


MAX_SKYMAP_NSIDE = 1024           # finer PE skymaps are summed down before reading (memory)


def lighten_skymaps(path: str | Path, max_nside: int = MAX_SKYMAP_NSIDE,
                    log_cb: Callable[[str], None] | None = None) -> Path:
    """`path`, or a copy of it whose skymaps are summed down to `max_nside`.

    pesummary loads every skymap of a PE file in memory. Some GWTC-5.0 releases store one HEALPix map per
    label at nside 4096 (201 million pixels, 1.6 GB each), more than a laptop holds. Nested maps are summed
    by blocks of (nside / max_nside)^2 consecutive pixels, in chunks; ring maps are regraded with healpy.
    The copy, `<file>.nside<max_nside>.h5` next to the original, is reused while newer than the original.
    """
    import h5py

    path = Path(path)
    npix_max = 12 * max_nside ** 2
    with h5py.File(path, "r") as f:
        big = [lab for lab in f if isinstance(f[lab], h5py.Group) and "skymap" in f[lab]
               and "data" in f[lab]["skymap"] and f[lab]["skymap"]["data"].shape[0] > npix_max]
    if not big:
        return path
    lite = path.with_name(path.name.rsplit(".", 1)[0] + f".nside{max_nside}.h5")
    if lite.exists() and lite.stat().st_mtime >= path.stat().st_mtime:
        if log_cb:
            log_cb(f"ℹ️ [CACHE] Using the PE file with skymaps at nside {max_nside}: {lite}")
        return lite
    if log_cb:
        log_cb(f"ℹ️ [INFO] {len(big)} skymap(s) finer than nside {max_nside} in {path.name}: writing a copy with "
               f"skymaps at nside {max_nside} ({lite.name}), to keep the memory low")
    part = lite.with_suffix(f".{os.getpid()}.part")        # one per process: runs sharing a cache
    with h5py.File(path, "r") as src, h5py.File(part, "w") as dst:
        for k, v in src.attrs.items():
            dst.attrs[k] = v
        for name in src:
            obj = src[name]
            if name not in big:
                src.copy(obj, dst, name=name)
                continue
            g = dst.create_group(name)
            for k, v in obj.attrs.items():
                g.attrs[k] = v
            for child in obj:
                if child != "skymap":
                    src.copy(obj[child], g, name=child)
            sm, out = obj["skymap"], g.create_group("skymap")
            for k, v in sm.attrs.items():
                out.attrs[k] = v
            for child in sm:
                if child != "data":
                    src.copy(sm[child], out, name=child)
            out.create_dataset("data", data=_regrade_skymap(sm, max_nside))
    part.replace(lite)
    return lite


def _regrade_skymap(sm, max_nside: int):
    """Probability map of an h5py skymap group summed down to max_nside (keeps its ordering)."""
    import numpy as np

    ds = sm["data"]
    npix = ds.shape[0]
    factor = npix // (12 * max_nside ** 2)
    nest = True
    try:
        v = sm["meta_data"]["nest"][()]
        v = v[0] if hasattr(v, "__len__") and not isinstance(v, (bytes, str)) else v
        nest = str(v.decode() if isinstance(v, bytes) else v).strip().lower() in ("true", "1")
    except (KeyError, TypeError, ValueError):
        pass
    if nest:
        out = np.empty(npix // factor, dtype=ds.dtype)
        step = factor * (1 << 20)
        for i in range(0, npix, step):
            block = np.asarray(ds[i:i + step], dtype=float)
            out[i // factor:(i + len(block)) // factor] = block.reshape(-1, factor).sum(axis=1)
        return out
    import healpy as hp

    return hp.ud_grade(np.asarray(ds[()], dtype=np.float32), max_nside, order_in="RING", order_out="RING",
                       power=-2).astype(ds.dtype)


def _shared_pe_file(fname: str) -> Path | None:
    """The same PE file in a PE cache of the population modes (GWTC_PE_CACHE, their default, ~/.gwcache)."""
    import os

    roots = [os.environ.get("GWTC_PE_CACHE"), Path.home() / ".cache_gwtc_analysis" / "pe_catalog",
             Path.home() / ".gwcache" / "pe_catalog"]
    for root in filter(None, roots):
        cand = Path(root) / "files" / fname
        if cand.exists() and cand.stat().st_size > 0:
            return cand
    return None


def download_zenodo_pe_file(
    chosen: dict[str, Any],
    *,
    outdir: Path,
    progress_cb: Callable[[str, int, str], None] | None = None,
    log_cb: Callable[[str], None] | None = None,
) -> Path:
    """
    Download a PE file from Zenodo using the public web URL:

      https://zenodo.org/records/<rid>/files/<filename>?download=1

    `chosen` must contain: {'filename', 'url'}.
    """
    fname = str(chosen["filename"])
    url = str(chosen["url"])

    outdir.mkdir(parents=True, exist_ok=True)
    out_path = outdir / fname

    if out_path.exists() and out_path.stat().st_size > 0:
        if log_cb:
            log_cb(f"ℹ️ [CACHE] Using existing Zenodo PE file: {out_path}")
        note_pe_source(fname, "output directory (downloaded earlier)")
        return out_path
    shared = _shared_pe_file(fname)
    if shared is not None:                     # already downloaded by another mode: no second copy
        if log_cb:
            log_cb(f"ℹ️ [CACHE] Using the PE file of the shared PE cache: {shared}")
        note_pe_source(fname, "PE cache of another mode")
        return shared
    note_pe_source(fname, "Zenodo")

    if log_cb:
        log_cb(f"ℹ️ [DOWNLOAD] Zenodo PE: {fname}")
    if progress_cb:
        progress_cb("Download data", 15, f"Zenodo download: {fname}")

    with net.file_lock(out_path):
        if not (out_path.exists() and out_path.stat().st_size > 0):     # else another run fetched it meanwhile
            net.retry(lambda: _download_http_with_progress(url, out_path, desc=f"Zenodo: {fname}"), url)
    return out_path


def _extract_event_id_from_filename(name: str) -> str | None:
    m = re.search(r"(GW\d{6}_\d{6})", name)
    return m.group(1) if m else None


def _zenodo_record_files(record_id: int) -> list[dict[str, Any]]:
    url = f"https://zenodo.org/api/records/{record_id}"
    r = net.get(url, timeout=(10, 120), headers={"User-Agent": USER_AGENT})
    r.raise_for_status()
    j = r.json()
    return j.get("files", []) or []


def zenodo_pe_record_ids(zenodo_versions: dict[str, str] | None = None) -> list[str]:
    """Zenodo PE record ids of every catalog: latest versions, unless a catalog
    has a version in `zenodo_versions` (e.g. {"GWTC-3": "v2"})."""
    from .catalog_registry import is_update

    versions = zenodo_versions or {}
    rids: list[str] = []
    for cat in zenodo_catalogs():
        if is_update(cat) and cat not in versions:
            continue          # an update (GWTC-4.1) is read only when requested, e.g. --zenodo-version GWTC-4.1=latest
        for rec in resolve_zenodo_records(cat, versions.get(cat)):
            print(f"[pe][zenodo] {cat}: {rec.label}")
            rids.append(rec.record_id)
    return rids


def build_zenodo_pe_index(
    *,
    cache_dir: str | Path = ".cache_gwosc",
    record_ids: list[int | str] | None = None,
    force_refresh: bool = False,
    zenodo_versions: dict[str, str] | None = None,
) -> dict[str, list[dict[str, Any]]]:
    """
    Build/return an index:
        index[event_id] = [{'record_id','filename','url'}, ...]

    The records are `record_ids` if given, else the per-catalog records resolved
    from `zenodo_versions` (latest release versions by default).

    Cached in: <cache_dir>/zenodo_pe_index.json, together with the record ids it
    was built from; a cache built from other records is rebuilt.
    """
    rids = [str(r) for r in record_ids] if record_ids else zenodo_pe_record_ids(zenodo_versions)
    cache_dir = Path(cache_dir)
    cache_dir.mkdir(parents=True, exist_ok=True)
    cache_path = cache_dir / "zenodo_pe_index.json"

    cached = None
    if cache_path.exists() and cache_path.stat().st_size > 0:
        try:
            cached = json.loads(cache_path.read_text(encoding="utf-8"))
        except ValueError:
            cached = None
    # Older caches are a bare index without the record ids: treat them as stale.
    cached_ok = isinstance(cached, dict) and "record_ids" in cached and "index" in cached
    if cached_ok and not force_refresh and cached["record_ids"] == rids:
        return cached["index"]

    index: dict[str, list[dict[str, Any]]] = {}
    fetched = 0

    for rid in rids:
        try:
            files = _zenodo_record_files(rid)
        except Exception as e:
            # Zenodo can transiently fail (503, etc.). Do not fail the whole run.
            print(f"[pe][zenodo] WARN: could not fetch record {rid}: {type(e).__name__}: {e}")
            continue
        fetched += 1

        for f in files:
            fname = f.get("key") or f.get("filename") or ""
            ev = _extract_event_id_from_filename(fname)
            if not ev:
                continue

            url = f"https://zenodo.org/records/{rid}/files/{fname}?download=1"
            index.setdefault(ev, []).append({"record_id": rid, "filename": fname, "url": url})

    if fetched < len(rids):
        # Partial index (Zenodo unreachable): use it, but do not cache it.
        if not index and cached_ok:
            print("[pe][zenodo] WARN: using the previously cached PE index")
            return cached["index"]
        return index

    tmp = cache_path.with_name(f"{cache_path.name}.{os.getpid()}.{threading.get_ident()}.part")     # atomic: readers never see half a file
    tmp.write_text(json.dumps({"record_ids": rids, "index": index}, indent=2), encoding="utf-8")
    tmp.replace(cache_path)
    return index


def choose_best_pe_file(candidates: list[dict[str, Any]]) -> dict[str, Any] | None:
    """The file parameters_estimation reads among an event's candidates (pe_files.CATALOG): mixed_cosmo, the
    posteriors quoted in the catalogs, up to GWTC-3; the combined file from GWTC-4.0."""
    from .pe_files import CATALOG, pick

    return pick(candidates, CATALOG)


def _maybe_use_unofficial_bundle(
    src_name: str,
    *,
    log_cb: Callable[[str], None] | None = None,
    cache_dir: str | Path = ".cache_gwosc",
) -> str | None:
    path = build_unofficial_pe_bundle(
        src_name,
        cache_dir=cache_dir,
        log_cb=log_cb,
    )
    if path is None:
        return None
    if log_cb:
        log_cb(f"ℹ️ [INFO] Using unofficial local PE bundle for {src_name}: {path}")
    note_pe_source(Path(path).name, "build_unofficial_pe")
    return str(path)


# ---------------------------------------------------------------------
# Public Galaxy history PE helpers (usegalaxy.org)
# ---------------------------------------------------------------------


def _galaxy_history_datasets(history_id: str | None = None) -> list[dict[str, Any]]:
    """Return the live (non-deleted) datasets of a public Galaxy history."""
    from .data_repo import galaxy_contents_url

    r = net.get(
        galaxy_contents_url(history_id),
        params={"keys": "id,name,extension,deleted,history_content_type"},
        timeout=(10, 120),
        headers={"User-Agent": USER_AGENT},
    )
    r.raise_for_status()
    return [
        it for it in r.json()
        if it.get("history_content_type") == "dataset" and not it.get("deleted")
    ]


def build_galaxy_pe_index(
    *,
    cache_dir: str | Path = ".cache_gwosc",
    history_id: str | None = None,
    force_refresh: bool = False,
) -> dict[str, list[dict[str, Any]]]:
    """
    Build/return an index of the PEDataRelease files published in a public
    Galaxy history:

        index[event_id] = [{'name','filename','hda_id','extension','url'}, ...]

    The download URLs are anonymous (no API key); they keep working as long as
    the history stays published. Cached in: <cache_dir>/galaxy_pe_index.json
    """
    from .data_repo import galaxy_dataset_download_url

    cache_dir = Path(cache_dir)
    cache_dir.mkdir(parents=True, exist_ok=True)
    cache_path = cache_dir / "galaxy_pe_index.json"

    if (not force_refresh) and cache_path.exists() and cache_path.stat().st_size > 0:
        return json.loads(cache_path.read_text(encoding="utf-8"))

    index: dict[str, list[dict[str, Any]]] = {}
    for it in _galaxy_history_datasets(history_id):
        name = it.get("name") or ""
        if "PEDataRelease" not in name:
            continue
        if not (name.endswith(".h5") or name.endswith(".hdf5")):
            continue
        ev = _extract_event_id_from_filename(name)
        if not ev:
            continue
        ext = it.get("extension") or "data"
        index.setdefault(ev, []).append({
            "name": name,
            "filename": name,            # so choose_best_pe_file() can be reused
            "hda_id": it["id"],
            "extension": ext,
            "url": galaxy_dataset_download_url(it["id"], ext),
        })

    cache_path.write_text(json.dumps(index, indent=2), encoding="utf-8")
    return index


def download_galaxy_pe_file(
    chosen: dict[str, Any],
    *,
    outdir: Path,
    progress_cb: Callable[[str, int, str], None] | None = None,
    log_cb: Callable[[str], None] | None = None,
) -> Path:
    """
    Download a PE file from a public Galaxy history (anonymous), preserving the
    original PEDataRelease filename. `chosen` must contain {'name', 'url'}.
    """
    fname = str(chosen["name"])
    url = str(chosen["url"])

    outdir.mkdir(parents=True, exist_ok=True)
    out_path = outdir / fname

    if out_path.exists() and out_path.stat().st_size > 0:
        if log_cb:
            log_cb(f"ℹ️ [CACHE] Using existing Galaxy PE file: {out_path}")
        return out_path

    if log_cb:
        log_cb(f"ℹ️ [DOWNLOAD] Galaxy PE: {fname}")
    if progress_cb:
        progress_cb("Download data", 15, f"Galaxy download: {fname}")

    with net.file_lock(out_path):
        if not (out_path.exists() and out_path.stat().st_size > 0):     # else another run fetched it meanwhile
            net.retry(lambda: _download_http_with_progress(url, out_path, desc=f"Galaxy: {fname}"), url)
    return out_path


# ---------------------------------------------------------------------
# S3 helpers
# ---------------------------------------------------------------------


def _download_pe_from_s3(
    chosen: dict[str, Any],
    *,
    outdir: Path,
    log_cb: Callable[[str], None] | None = None,
) -> Path | None:
    """The Zenodo file `chosen` downloaded from the S3 mirror into outdir; None when the mirror does not have it
    (it is then downloaded from Zenodo)."""
    from .gw_stat import _s3_client_from_env
    from .pe_files import S3_BUCKET, s3_objects

    fname = str(chosen["filename"])
    out_path = outdir / fname
    if out_path.exists() and out_path.stat().st_size > 0:
        if log_cb:
            log_cb(f"ℹ️ [CACHE] Using existing PE file: {out_path}")
        note_pe_source(fname, "output directory (downloaded earlier)")
        return out_path
    shared = _shared_pe_file(fname)
    if shared is not None:
        if log_cb:
            log_cb(f"ℹ️ [CACHE] Using the PE file of the shared PE cache: {shared}")
        note_pe_source(fname, "PE cache of another mode")
        return shared
    try:
        obj = s3_objects(".cache_gwosc").get(fname)
        if obj is None:
            if log_cb:
                log_cb(f"ℹ️ [INFO] {fname} is not on the S3 mirror: downloading it from Zenodo")
            return None
        if log_cb:
            log_cb(f"ℹ️ [DOWNLOAD] Fetching from S3: {obj}")
        outdir.mkdir(parents=True, exist_ok=True)
        with net.file_lock(out_path):
            if not (out_path.exists() and out_path.stat().st_size > 0):     # else another run fetched it meanwhile
                _download_s3_with_progress(_s3_client_from_env(), bucket=S3_BUCKET, object_name=obj,
                                           out_path=out_path, desc=f"S3: {fname}")
    except Exception as e:                     # the mirror unreachable or a failed transfer: Zenodo
        if log_cb:
            log_cb(f"⚠️ [WARN] S3 mirror failed for {fname} ({type(e).__name__}: {e}): downloading it from Zenodo")
        return None
    note_pe_source(fname, "S3 mirror")
    return out_path



def _download_s3_with_progress(
    client,
    *,
    bucket: str,
    object_name: str,
    out_path: Path,
    desc: str = "s3 download",
    chunk_size: int = 1024 * 1024,
) -> None:
    """Download from MinIO/S3 with a tqdm byte progress bar."""
    out_path.parent.mkdir(parents=True, exist_ok=True)

    tqdm = _tqdm_or_none()

    total_size: int | None = None
    try:
        st = client.stat_object(bucket, object_name)
        total_size = int(getattr(st, "size", 0)) or None
    except Exception:
        total_size = None

    pbar = tqdm(total=total_size, unit="B", unit_scale=True, desc=desc) if tqdm else None
    resp = client.get_object(bucket, object_name)
    tmp = out_path.with_name(out_path.name + ".dl")      # renamed when complete (see _download_http_with_progress)
    got = 0
    try:
        with tmp.open("wb") as f:
            while True:
                chunk = resp.read(chunk_size)
                if not chunk:
                    break
                f.write(chunk)
                got += len(chunk)
                if pbar is not None:
                    pbar.update(len(chunk))
        if total_size is not None and got != total_size:
            tmp.unlink(missing_ok=True)
            raise OSError(f"s3://{bucket}/{object_name}: received {got} of {total_size} bytes")
        tmp.replace(out_path)
    finally:
        try:
            resp.close()
            resp.release_conn()
        except Exception:
            pass
        if pbar is not None:
            pbar.close()


# ---------------------------------------------------------------------
# Plot ordering + report helpers
# ---------------------------------------------------------------------


def _is_skymap_plot(p: Path) -> bool:
    name = p.name.lower()
    return any(k in name for k in ("skymap", "localization", "allsky", "radec", "ra_dec", "sky"))


def _pe_plot_sort_key(p: Path) -> tuple[int, int, str]:
    """Sort plots in the HTML report into a stable, readable order."""
    name = p.name.lower()

    # 0) Posteriors / corners
    if any(k in name for k in ("corner", "posterior", "posteriors", "credible", "ci", "marginal")):
        group = 0
    # 1) PSD
    elif any(k in name for k in ("psd", "noise", "spectrum", "asd")):
        group = 1
    # 2) Strain / waveform / time-frequency
    elif any(k in name for k in ("strain", "waveform", "qtransform", "q-transform", "spectrogram", "timefreq", "tf")):
        group = 2
    # 3) Skymaps / localization (last)
    elif any(k in name for k in ("skymap", "localization", "allsky", "sky", "radec", "ra_dec")):
        group = 3
    else:
        group = 9

    det_order = 9
    for i, det in enumerate(("h1", "l1", "v1", "k1")):
        if det in name:
            det_order = i
            break

    return (group, det_order, name)


def _write_parameters_estimation_report(
    *,
    out_path: Path,
    title: str,
    plots: list[Path],
    files: list[Path],
    params: dict[str, Any],
    posterior_keys_by_label: dict[str, list[str]] | None = None,
    missing_pe_vars_by_label: dict[str, list[str]] | None = None,
    requested_pe_vars: list[str] | None = None,
    posterior_pairs_missing_by_label: dict[str, list[str]] | None = None,
    requested_pe_pairs: list[str] | None = None,
    event_logs: list[str] | None = None,
    extra_html: str = "",
) -> None:
    """Write a simple (non-embedded) HTML report referencing local PNGs; `extra_html` goes before the plots."""
    out_path.parent.mkdir(parents=True, exist_ok=True)

    def rel(p: Path) -> str:
        try:
            return str(p.relative_to(out_path.parent))
        except Exception:
            return str(p)

    def _norm_key_for_pairing(stem: str) -> str:
        s = stem.lower()
        for tok in ("_ra", "_dec", "ra_", "dec_", "-ra", "-dec", "ra-", "dec-"):
            s = s.replace(tok, "_")
        parts = [p for p in s.replace("-", "_").split("_") if p and p not in ("ra", "dec")]
        return "_".join(parts) if parts else s

    def _is_ra_plot(p: Path) -> bool:
        n = p.name.lower()
        return ("_ra" in n) or n.startswith("ra_") or n.endswith("_ra.png") or (n == "ra.png")

    def _is_dec_plot(p: Path) -> bool:
        n = p.name.lower()
        return ("_dec" in n) or n.startswith("dec_") or n.endswith("_dec.png") or (n == "dec.png")

    # Optional: extract only the "Label report" section (fallback to full log)
    import re

    def _extract_label_report(log_text: str) -> str:
        m = re.search(
            r"(Label report:\n.*?Available labels in PE file.*?\n(?:\s+- .*?\n)+)",
            log_text,
            flags=re.S,
        )
        return m.group(1).strip() if m else ""

    lines: list[str] = []

    # --- HTML header ---
    lines.append("<!doctype html>")
    lines.append("<html>")
    lines.append("<head>")
    lines.append("""
        <meta charset="utf-8">
        <title>Parameters estimation</title>

        <style>
            .pe-label-report {
                font-size: 12px;
                line-height: 1.25;
                padding: 10px;
                background: #f6f8fa;
                border: 1px solid #d0d7de;
                border-radius: 6px;
                overflow-x: auto;
                white-space: pre;
                font-family: monospace;
            }
        </style>
    """)
    lines.append("</head>")
    lines.append("<body>")

    lines.append(f"<h1>{html.escape(title)}</h1>")

    # Parameters block
    lines.append("<h2>Run parameters</h2>")
    lines.append("<table border='1' cellspacing='0' cellpadding='6'>")
    lines.append("<tr><th>Parameter</th><th>Value</th></tr>")
    for k, v in params.items():
        lines.append(
            f"<tr><td><code>{html.escape(str(k))}</code></td><td>{html.escape(str(v))}</td></tr>"
        )
    lines.append("</table>")

    # Logs report
    if event_logs:
        full_log = "\n".join(event_logs)
        label_block = _extract_label_report(full_log)
        text_to_show = label_block if label_block else full_log

        lines.append("<h2>Log report</h2>")
        lines.append("<pre class='pe-label-report'>")
        lines.append(html.escape(text_to_show))
        lines.append("</pre>")

    # Output summary
    lines.append("<h2>Outputs</h2>")
    lines.append("<ul>")
    lines.append(f"<li>Plots: {len(plots)}</li>")
    lines.append(f"<li>Other files: {len(files)}</li>")
    lines.append("</ul>")

    if files:
        lines.append("<h3>Files</h3><ul>")
        for p in files:
            rp = html.escape(rel(p))
            lines.append(f"<li><a href='{rp}'><code>{rp}</code></a></li>")
        lines.append("</ul>")

    # Posterior keys section
    posterior_keys_by_label = posterior_keys_by_label or {}
    missing_pe_vars_by_label = missing_pe_vars_by_label or {}
    requested_pe_vars = requested_pe_vars or []
    posterior_pairs_missing_by_label = posterior_pairs_missing_by_label or {}
    requested_pe_pairs = requested_pe_pairs or []

    if posterior_keys_by_label:
        lines.append("<h2>Posterior samples</h2>")

        if requested_pe_vars:
            lines.append(
                "<p><b>Requested extra posterior variables:</b> "
                + html.escape(", ".join(requested_pe_vars))
                + "</p>"
            )
        if requested_pe_pairs:
            lines.append(
                "<p><b>Requested 2D posterior pairs:</b> "
                + html.escape(", ".join(requested_pe_pairs))
                + "</p>"
            )

        for label, keys in sorted(posterior_keys_by_label.items(), key=lambda kv: kv[0]):
            missing = missing_pe_vars_by_label.get(label, [])
            missing_pairs = posterior_pairs_missing_by_label.get(label, [])

            lines.append(f"<h3>{html.escape(label)}</h3>")
            lines.append(f"<p>Available posterior keys: <b>{len(keys)}</b></p>")

            if missing:
                lines.append(
                    "<p style='color:#b00020;'><b>Requested keys not found:</b> "
                    + html.escape(", ".join(missing))
                    + "</p>"
                )
            if missing_pairs:
                lines.append(
                    "<p style='color:#b00020;'><b>Requested pairs not plotted:</b> "
                    + html.escape(", ".join(missing_pairs))
                    + "</p>"
                )

            lines.append("<details>")
            lines.append("<summary>Show/hide full list</summary>")
            lines.append(
                "<pre style='white-space: pre-wrap; background:#f6f8fa; padding:10px; "
                "border-radius:8px; border:1px solid #ddd;'>"
                + html.escape("\n".join(keys))
                + "</pre>"
            )
            lines.append("</details>")

    if extra_html:
        lines.append(extra_html)

    if not plots:
        lines.append("<p><b>No plots found</b> in the plots directory.</p>")
        lines.append(options_html() + "</body></html>\n")
        out_path.write_text("\n".join(lines), encoding="utf-8")
        return

    # -----------------------
    # Plots
    # -----------------------
    lines.append("<h2>Plots</h2>")

    # 1) Pair RA/DEC plots on the same row
    ra_plots = [p for p in plots if _is_ra_plot(p)]
    dec_plots = [p for p in plots if _is_dec_plot(p)]
    ra_by_key: dict[str, Path] = {_norm_key_for_pairing(p.stem): p for p in ra_plots}
    dec_by_key: dict[str, Path] = {_norm_key_for_pairing(p.stem): p for p in dec_plots}
    paired_keys = sorted(set(ra_by_key) | set(dec_by_key))
    used: set[Path] = set()

    if paired_keys:
        lines.append("<h3>RA / DEC</h3>")
        lines.append("<table><tr><th>RA</th><th>DEC</th></tr>")
        for k in paired_keys:
            ra_p = ra_by_key.get(k)
            dec_p = dec_by_key.get(k)
            lines.append("<tr>")

            if ra_p is not None:
                used.add(ra_p)
                rp = html.escape(rel(ra_p))
                lines.append(
                    "<td style='padding:10px; vertical-align:top;'>"
                    f"<a href='{rp}'><img src='{rp}' style='max-width:450px; height:auto;'/></a>"
                    f"<br/><code>{rp}</code></td>"
                )
            else:
                lines.append("<td style='padding:10px;'><i>missing RA plot</i></td>")

            if dec_p is not None:
                used.add(dec_p)
                dp = html.escape(rel(dec_p))
                lines.append(
                    "<td style='padding:10px; vertical-align:top;'>"
                    f"<a href='{dp}'><img src='{dp}' style='max-width:450px; height:auto;'/></a>"
                    f"<br/><code>{dp}</code></td>"
                )
            else:
                lines.append("<td style='padding:10px;'><i>missing DEC plot</i></td>")

            lines.append("</tr>")
        lines.append("</table>")

    remaining = [p for p in plots if p not in used]

    # Skymaps (other than RA/DEC) — render full-width
    skymaps = [p for p in remaining if _is_skymap_plot(p)]
    others = [p for p in remaining if p not in skymaps]

    for p in others:
        rp = html.escape(rel(p))
        lines.append(f"<p><a href='{rp}'><code>{rp}</code></a></p>")
        lines.append(f"<p><a href='{rp}'><img src='{rp}' style='max-width:900px; height:auto;'/></a></p>")

    if skymaps:
        lines.append("<h3>Sky localization</h3>")
        for p in skymaps:
            rp = html.escape(rel(p))
            lines.append(f"<p><a href='{rp}'><code>{rp}</code></a></p>")
            lines.append(f"<p><a href='{rp}'><img src='{rp}' style='max-width:900px; height:auto;'/></a></p>")

    lines.append(options_html() + "</body></html>\n")
    out_path.write_text("\n".join(lines), encoding="utf-8")


# ---------------------------------------------------------------------
# Galaxy PE discovery
# ---------------------------------------------------------------------


def _guess_galaxy_pe_dirs(catalog: str | None) -> list[Path]:
    """
    Galaxy stages input collections under ./galaxy_inputs/<collection_name>/...
    Your convention:
      - GWTC-2.1-PE
      - GWTC-3-PE
      - GWTC-4-PE
      - GWTC-5-PE
      - GWTC-6-PE
    """
    base = Path("galaxy_inputs")
    if not base.exists():
        return []
    if catalog:
        cand = base / f"{catalog}-PE"
        return [cand] if cand.exists() else []
    # any catalog: all *-PE dirs
    return sorted([p for p in base.iterdir() if p.is_dir() and p.name.endswith("-PE")])


def _find_local_pe_file(src_name: str, search_dirs: list[Path]) -> Path | None:
    """
    The PEDataRelease file of src_name under search_dirs that the parameters_estimation rule reads
    (pe_files.CATALOG), else the first file whose name matches.
    """
    for d in search_dirs:
        if not d.exists():
            continue
        hits = sorted(set(d.rglob(f"*{src_name}*PEDataRelease*.h5")) | set(d.rglob(f"*{src_name}*PEDataRelease*.hdf5")))
        if hits:
            return Path(choose_best_pe_file([{"filename": p.name, "path": p} for p in hits])["path"])
        for pat in (f"*{src_name}*.h5", f"*{src_name}*.hdf5"):
            hits = sorted(d.rglob(pat))
            if hits:
                return hits[0]
    return None


# ---------------------------------------------------------------------
# Overlay defaults
# ---------------------------------------------------------------------

_BNS_OVERLAY_DEFAULTS = dict(start=0.2, stop=0.2, fmin=20.0, fmax=300.0)
_BNS_QTRANSFORM_DEFAULTS = dict(start=2.0, stop=1.0, fmin=50.0, fmax=1000.0)


def _maybe_apply_bns_defaults(
    *,
    profile: dict[str, float],
    chirp_mass_med: float | None,
    user_specified: dict[str, bool],
    current: dict[str, float],
    label: str,
    log_cb: Callable[[str], None] | None,
) -> dict[str, float]:
    """If the posterior is BNS-like (chirp_mass_med < 5 M_sun), swap in the
    BNS profile for any parameter the user did NOT override on the CLI."""
    if chirp_mass_med is None or chirp_mass_med >= 5.0:
        return current
    new = dict(current)
    for key in ("start", "stop", "fmin", "fmax"):
        if not user_specified.get(key, False) and key in profile:
            new[key] = profile[key]
    if log_cb is not None and new != current:
        log_cb(
            f"ℹ️ [INFO] BNS-like chirp mass detected ({chirp_mass_med:.2f} M_sun); "
            f"switching {label} defaults to BNS profile "
            f"(start={new['start']:g}s, stop={new['stop']:g}s, "
            f"fmin={new['fmin']:g} Hz, fmax={new['fmax']:g} Hz)."
        )
    return new


# ---------------------------------------------------------------------
# Main entry point
# ---------------------------------------------------------------------


def run_parameters_estimation(
    *,
    src_name: str,
    plots_dir: str | None = None,
    start: float | None = None,           # 0.2 s, as the CLI
    stop: float | None = None,            # 0.1 s
    fmin: float | None = None,
    fmax: float | None = None,
    fs_low: float | None = None,
    fs_high: float | None = None,
    overlay_start: float | None = None,
    overlay_stop: float | None = None,
    overlay_fmin: float | None = None,
    overlay_fmax: float | None = None,
    q_start: float | None = None,
    q_stop: float | None = None,
    q_fmin: float | None = None,
    q_fmax: float | None = None,
    q_fscale: str = "log",
    pe_label: str = "Mixed",
    waveform_engine: str = "IMRPhenomXPHM",
    out_report_html: str | None = None,
    data_repo: str = "zenodo",            # as the CLI
    catalog: str | None = None,
    pe_vars: list[str] | None = None,
    pe_pairs: list[str] | None = None,
    zenodo_versions: dict[str, str] | None = None,
    skymap_3d: bool = True,
    galaxies: str | None = "glade",
    galaxy_max_area: float = 100.0,
) -> dict[str, Any]:
    """
    Run the PE plotting pipeline and optionally write an HTML report.

    With data_repo="zenodo", `zenodo_versions` maps catalog keys to the release
    version to read (e.g. {"GWTC-3": "v2"}); other catalogs use the latest.

    With `skymap_3d`, the FITS sky map of the event in the Zenodo skymap archive of its catalog gives the
    credible volume, the distance by direction and, with `galaxies` ("glade", a catalog file or "none"),
    the host-galaxy candidates (see `skymap3d`).

    Returns a dict of produced filenames (always relative/absolute paths as written).
    """
    global LAST_RESULT
    from . import gwpe_utils as _gu

    _gu._LAST_REQUESTED_WAVEFORM_ENGINE = None     # the engine of an earlier event must not choose this one's labels
    
    import os

    def _resolve_shared(value: float | None, legacy: float | None, default: float) -> float:
        if value is not None:
            return float(value)
        if legacy is not None:
            return float(legacy)
        return float(default)

    def _resolve_override(value: float | None, default: float) -> float:
        if value is None:
            return float(default)
        return float(value)

    def _validate_duration(name: str, value: float) -> None:
        if value < 0:
            raise ValueError(f"{name} must be non-negative, got {value}")

    def _validate_frequency_range(name: str, lo: float, hi: float) -> None:
        if lo <= 0 or hi <= 0:
            raise ValueError(f"{name} must be strictly positive, got ({lo}, {hi})")
        if lo >= hi:
            raise ValueError(f"{name} must satisfy min < max, got ({lo}, {hi})")

    # Track which overlay / q-transform parameters the user explicitly
    # provided, so that _maybe_apply_bns_defaults can skip overriding them.
    # The shared --start/--stop/--fmin/--fmax count as explicit for both products.
    _shared_given = dict(start=start is not None, stop=stop is not None,
                         fmin=fmin is not None or fs_low is not None, fmax=fmax is not None or fs_high is not None)
    _overlay_user_specified = dict(
        start=overlay_start is not None or _shared_given["start"],
        stop=overlay_stop is not None or _shared_given["stop"],
        fmin=overlay_fmin is not None or _shared_given["fmin"],
        fmax=overlay_fmax is not None or _shared_given["fmax"],
    )
    _q_user_specified = dict(
        start=q_start is not None or _shared_given["start"],
        stop=q_stop is not None or _shared_given["stop"],
        fmin=q_fmin is not None or _shared_given["fmin"],
        fmax=q_fmax is not None or _shared_given["fmax"],
    )
    start = 0.2 if start is None else float(start)
    stop = 0.1 if stop is None else float(stop)

    shared_fmin = _resolve_shared(fmin, fs_low, 20.0)
    shared_fmax = _resolve_shared(fmax, fs_high, 300.0)
    overlay_start = _resolve_override(overlay_start, start)
    overlay_stop = _resolve_override(overlay_stop, stop)
    overlay_fmin = _resolve_override(overlay_fmin, shared_fmin)
    overlay_fmax = _resolve_override(overlay_fmax, shared_fmax)
    q_start = _resolve_override(q_start, start)
    q_stop = _resolve_override(q_stop, stop)
    q_fmin = _resolve_override(q_fmin, shared_fmin)
    q_fmax = _resolve_override(q_fmax, shared_fmax)
    q_fscale = str(q_fscale).strip().lower()

    for name, value in (
        ("start", float(start)),
        ("stop", float(stop)),
        ("overlay-start", overlay_start),
        ("overlay-stop", overlay_stop),
        ("q-start", q_start),
        ("q-stop", q_stop),
    ):
        _validate_duration(name, value)

    for name, lo, hi in (
        ("shared frequency range", shared_fmin, shared_fmax),
        ("overlay frequency range", overlay_fmin, overlay_fmax),
        ("q-transform frequency range", q_fmin, q_fmax),
    ):
        _validate_frequency_range(name, lo, hi)

    if q_fscale not in {"linear", "log"}:
        raise ValueError(f"q-fscale must be 'linear' or 'log', got {q_fscale!r}")

    # ---------------------------------------------------------------------
    # Normalize output dir
    # ---------------------------------------------------------------------
    if plots_dir is None:
        if out_report_html:
            plots_dir = str(Path(out_report_html).parent / "pe_plots")
        else:
            plots_dir = "pe_plots"

    outdir = Path(plots_dir) if plots_dir else Path(".")
    outdir.mkdir(parents=True, exist_ok=True)

    # --- imports kept inside to make module import cheap and Galaxy-friendly ---
    warnings.filterwarnings("ignore", category=UserWarning, append=True)
    try:
        from astropy.wcs import FITSFixedWarning  # type: ignore
        warnings.simplefilter("ignore", category=FITSFixedWarning)
    except Exception:
        pass

    warnings.filterwarnings("ignore", "Wswiglal-redir-stdio")

    import lal  # type: ignore
    lal.swig_redirect_standard_output_error(False)

    import matplotlib  # type: ignore
    matplotlib.use("Agg", force=True)
    import matplotlib.pyplot as plt  # type: ignore
    from matplotlib.colorbar import Colorbar  # type: ignore

    from .pe_lean import read_lean

    from .gwpe_utils import (
        load_strain,
        generate_projected_waveform,
        approximant_from_label_rhs,
        plot_whitened_overlay,
        plot_time_frequency,
        compute_matched_filter_snr,
        matched_filter_alignment,
        plot_matched_filter_snr,
        plot_basic_posteriors,
        plot_posterior_pairs,
        select_label,
        label_report,
        pe_log,
    )

    # ODA/MMODA objects are optional
    try:
        from oda_api.data_products import PictureProduct  # type: ignore
        from oda_api.api import ProgressReporter  # type: ignore
        oda_available = True
    except Exception:
        PictureProduct = None  # type: ignore
        ProgressReporter = None  # type: ignore
        oda_available = False

    pr = ProgressReporter() if oda_available else None

    # --- outputs ---
    result = PEResult()
    event_logs: List[str] = [""]

    fig_distributionList: List[Any] = []
    fig_strainList: List[Any] = []
    fig_psdList: List[Any] = []
    fig_skymapList: List[Any] = []

    posterior_keys_by_label: dict[str, list[str]] = {}
    multipoles_html: str = ""
    missing_by_label: dict[str, list[str]] = {}
    posterior_pairs_missing_by_label: dict[str, list[str]] = {}

    go_next_cell = True
    strain_ok = True        # the strain products only: their failure keeps the PSD and skymap plots

    pe_log(
        "ℹ️ [INFO] Shared PE plotting defaults: "
        f"window=(-{float(start):g}, +{float(stop):g}) s, "
        f"frange=({shared_fmin:g}, {shared_fmax:g}) Hz",
        event_logs,
    )
    pe_log(
        "ℹ️ [INFO] Overlay overrides: "
        f"window=(-{overlay_start:g}, +{overlay_stop:g}) s, "
        f"frange=({overlay_fmin:g}, {overlay_fmax:g}) Hz",
        event_logs,
    )
    pe_log(
        "ℹ️ [INFO] Q-transform overrides: "
        f"window=(-{q_start:g}, +{q_stop:g}) s, "
        f"frange=({q_fmin:g}, {q_fmax:g}) Hz, fscale={q_fscale}",
        event_logs,
    )

    def _progress(stage: str, progress: int, substage: str) -> None:
        if pr is not None:
            try:
                pr.report_progress(stage=stage, progress=progress, substage=substage)
            except Exception:
                pass

    # ---------------------------------------------------------------------
    # Resolve PE file (s3 / zenodo / galaxy / local)
    # ---------------------------------------------------------------------
    _progress("Download data", 10, "step 1")

    data = None
    label_waveform: Optional[str] = None
    label_samples: Optional[str] = None
    local_pe_path: Optional[str] = None
    pe_file_name = ""                      # name of the release file, before lighten_skymaps

    try:
        if data_repo in ("zenodo", "s3"):
            # the file is chosen in the Zenodo listing (pe_files.CATALOG); s3 only downloads that same file, from the
            # mirror when it has it
            from difflib import get_close_matches

            index = build_zenodo_pe_index(
                cache_dir=".cache_gwosc", force_refresh=False, zenodo_versions=zenodo_versions
            )
            if src_name not in index:
                local_pe_path = _maybe_use_unofficial_bundle(
                    src_name,
                    log_cb=lambda msg: pe_log(msg, event_logs),
                )
                if local_pe_path is None:
                    pe_log(f"⚠️ [WARN] Event {src_name} not found in cached Zenodo index. Refreshing index…", event_logs)
                    index = build_zenodo_pe_index(
                        cache_dir=".cache_gwosc", force_refresh=True, zenodo_versions=zenodo_versions
                    )

            cands = index.get(src_name, [])
            chosen = choose_best_pe_file(cands)
            if local_pe_path is None and chosen is None:
                local_pe_path = _maybe_use_unofficial_bundle(
                    src_name,
                    log_cb=lambda msg: pe_log(msg, event_logs),
                )
                if local_pe_path is None:
                    keys = list(index.keys())
                    sugg = get_close_matches(src_name, keys, n=5, cutoff=0.6)
                    msg = (
                        f"No Zenodo PE file found for event {src_name}. "
                        f"Closest matches: {', '.join(sugg) if sugg else '(none)'}"
                    )
                    pe_log(f"❌ [ERROR] {msg}", event_logs)
                    raise ValueError(msg)
            elif local_pe_path is None and chosen is not None:
                local_path = None
                if data_repo == "s3":
                    local_path = _download_pe_from_s3(chosen, outdir=outdir, log_cb=lambda m: pe_log(m, event_logs))
                if local_path is None:
                    local_path = download_zenodo_pe_file(
                        chosen, outdir=outdir, progress_cb=_progress if pr is not None else None,
                        log_cb=lambda m: pe_log(m, event_logs),
                    )
                    if data_repo == "s3":
                        from .report import _PE_SOURCES

                        if _PE_SOURCES.get(chosen["filename"]) == "Zenodo":
                            note_pe_source(chosen["filename"], "Zenodo (not on the S3 mirror)")
                local_pe_path = str(local_path)

        elif data_repo == "galaxy":
            from difflib import get_close_matches
            from .data_repo import galaxy_server_url

            # 1) Prefer locally staged Galaxy collections (./galaxy_inputs/<CATALOG>-PE).
            pe_dirs = _guess_galaxy_pe_dirs(catalog)
            found = _find_local_pe_file(src_name, pe_dirs) if pe_dirs else None

            if found is not None:
                local_pe_path = str(found)
                note_pe_source(found.name, "staged Galaxy collection")
                pe_log(f"ℹ️ [INFO] Galaxy mode: using staged PE file {local_pe_path}", event_logs)
            else:
                # 2) The file of the Zenodo listing (pe_files.CATALOG), from the public usegalaxy.org history over
                #    HTTP when it has it, else from Zenodo; the history's own choice only if Zenodo cannot be listed.
                index: dict[str, Any] = {}
                chosen = None
                zchosen = None
                try:
                    zindex = build_zenodo_pe_index(cache_dir=".cache_gwosc", force_refresh=False,
                                                   zenodo_versions=zenodo_versions)
                    zchosen = choose_best_pe_file(zindex.get(src_name, []))
                except Exception as e:
                    pe_log(f"⚠️ [WARN] Zenodo listing unavailable: {type(e).__name__}: {e}", event_logs)
                try:
                    index = build_galaxy_pe_index(cache_dir=".cache_gwosc", force_refresh=False)
                    if src_name not in index:
                        pe_log(
                            f"⚠️ [WARN] Event {src_name} not in cached Galaxy index. Refreshing…",
                            event_logs,
                        )
                        index = build_galaxy_pe_index(cache_dir=".cache_gwosc", force_refresh=True)
                    cands = index.get(src_name, [])
                    chosen = (next((c for c in cands if c["filename"] == zchosen["filename"]), None)
                              if zchosen is not None else choose_best_pe_file(cands))
                except Exception as e:
                    pe_log(
                        f"⚠️ [WARN] Galaxy history lookup failed ({galaxy_server_url()}): "
                        f"{type(e).__name__}: {e}",
                        event_logs,
                    )
                if chosen is None and zchosen is not None:
                    pe_log(f"ℹ️ [INFO] {zchosen['filename']} is not in the Galaxy history: downloading it "
                           "from Zenodo", event_logs)
                    local_pe_path = str(download_zenodo_pe_file(
                        zchosen, outdir=outdir, progress_cb=_progress if pr is not None else None,
                        log_cb=lambda m: pe_log(m, event_logs)))
                    note_pe_source(zchosen["filename"], "Zenodo (not in the Galaxy history)")

                if local_pe_path is not None:
                    pass
                elif chosen is not None:
                    pe_log(
                        f"ℹ️ [INFO] Galaxy mode: fetching {chosen['name']} from {galaxy_server_url()}",
                        event_logs,
                    )
                    local_path = download_galaxy_pe_file(
                        chosen,
                        outdir=outdir,
                        progress_cb=_progress if pr is not None else None,
                        log_cb=lambda m: pe_log(m, event_logs),
                    )
                    note_pe_source(local_path.name, "Galaxy history (usegalaxy.org)")
                    local_pe_path = str(local_path)
                else:
                    # 3) Last resort: unofficial local bundle.
                    local_pe_path = _maybe_use_unofficial_bundle(
                        src_name,
                        log_cb=lambda msg: pe_log(msg, event_logs),
                    )
                    if local_pe_path is None:
                        sugg = get_close_matches(src_name, list(index.keys()), n=5, cutoff=0.6)
                        pe_log(
                            "❌ [ERROR] Galaxy mode: no PE file found for "
                            f"{src_name} (staged collections or public history). "
                            f"Closest matches: {', '.join(sugg) if sugg else '(none)'}",
                            event_logs,
                        )
                        go_next_cell = False

        else:
            # local/dev fallback
            candidates = sorted(outdir.glob(f"*{src_name}*PEDataRelease*.h5")) + sorted(
                outdir.glob(f"*{src_name}*PEDataRelease*.hdf5")
            )
            if not candidates:
                local_pe_path = _maybe_use_unofficial_bundle(
                    src_name,
                    log_cb=lambda msg: pe_log(msg, event_logs),
                )
                if local_pe_path is None:
                    pe_log(
                        "❌ [ERROR] local mode: no PE file found in output directory. "
                        "Provide a PEDataRelease .h5/.hdf5 file or use --data-repo s3/zenodo/galaxy.", event_logs
                    )
                    go_next_cell = False
            else:
                local_pe_path = str(candidates[0])
                note_pe_source(candidates[0].name, "output directory")
                pe_log(f"ℹ️ [INFO] local mode: using PE file {local_pe_path}", event_logs)

        if go_next_cell and local_pe_path is not None:
            pe_log(f"ℹ️ [INFO] Reading PE data from: {local_pe_path}", event_logs)
            _progress("Read data", 25, "step 2")
            try:
                pe_file_name = Path(local_pe_path).name
                record_pe_file(src_name, pe_file_name)
                local_pe_path = str(lighten_skymaps(local_pe_path, log_cb=lambda m: pe_log(m, event_logs)))
                # one analysis at a time: pesummary's own read holds every label, at several times its size
                data = read_lean(local_pe_path, log=lambda m: pe_log(m, event_logs))
                # Some official releases ship without PSDs: take them from a
                # registered public release of the same event (pe_supplements).
                fill_missing_psds(data, src_name, log_cb=lambda m: pe_log(m, event_logs))
                fill_missing_skymaps(data, src_name, log_cb=lambda m: pe_log(m, event_logs))
                label_report(data, pe_label=pe_label, waveform_engine=waveform_engine)
            except Exception as e:
                pe_log(f"❌ [ERROR] Failed reading PE data: {e}", event_logs)
                go_next_cell = False

    except Exception as e:
        pe_log(f"❌ [ERROR] Failed resolving PE input ({data_repo}): {e}", event_logs)
        go_next_cell = False

    # ---------------------------------------------------------------------
    # Posterior distributions
    # ---------------------------------------------------------------------
    if go_next_cell and data is not None:
        _progress("Posterior distributions", 50, "step 3")
        try:
            samples_dict = data.samples_dict
            labels = list(data.labels)

            label_samples = select_label(
                data,
                pe_label=(label_samples or pe_label),
                pe_label_waveform=label_waveform,
                waveform_engine=waveform_engine,
                require_psd=False,
                show_labels=True,
                context="samples",
                event_logs=event_logs,
            )

            if label_samples is None:
                pe_log(f"❌ [ERROR] PE samples: no suitable label found; labels present: {labels}", event_logs)
                go_next_cell = False
            else:
                pe_log(f"ℹ️ [INFO] PE samples: final label = {label_samples}", event_logs)

                posterior_samples = samples_dict[label_samples]
                approximant_for_title = label_samples.split(":", 1)[1] if ":" in label_samples else label_samples

                # Auto-switch to BNS overlay defaults when the posterior is BNS-like.
                import numpy as _np
                _chirp_mass_med = None
                try:
                    if "chirp_mass" in posterior_samples:
                        _chirp_mass_med = float(_np.nanmedian(posterior_samples["chirp_mass"]))
                except Exception:
                    _chirp_mass_med = None

                _overlay_cfg = _maybe_apply_bns_defaults(
                    profile=_BNS_OVERLAY_DEFAULTS,
                    chirp_mass_med=_chirp_mass_med,
                    user_specified=_overlay_user_specified,
                    current=dict(
                        start=overlay_start, stop=overlay_stop,
                        fmin=overlay_fmin, fmax=overlay_fmax,
                    ),
                    label="overlay",
                    log_cb=lambda m: pe_log(m, event_logs),
                )
                overlay_start = _overlay_cfg["start"]
                overlay_stop = _overlay_cfg["stop"]
                overlay_fmin = _overlay_cfg["fmin"]
                overlay_fmax = _overlay_cfg["fmax"]

                _q_cfg = _maybe_apply_bns_defaults(
                    profile=_BNS_QTRANSFORM_DEFAULTS,
                    chirp_mass_med=_chirp_mass_med,
                    user_specified=_q_user_specified,
                    current=dict(
                        start=q_start, stop=q_stop,
                        fmin=q_fmin, fmax=q_fmax,
                    ),
                    label="q-transform",
                    log_cb=lambda m: pe_log(m, event_logs),
                )
                q_start = _q_cfg["start"]
                q_stop = _q_cfg["stop"]
                q_fmin = _q_cfg["fmin"]
                q_fmax = _q_cfg["fmax"]

                posterior_info = plot_basic_posteriors(
                    posterior_samples,
                    src_name,
                    outdir,
                    approximant=approximant_for_title,
                    extra_params=pe_vars,
                )
                posterior_files: dict[str, str] = posterior_info.get("plots", {})
                posterior_keys_by_label[label_samples] = posterior_info.get("available_keys", [])
                missing_by_label[label_samples] = posterior_info.get("missing_requested", [])

                # Optional 2D pairs
                pair_info = plot_posterior_pairs(
                    posterior_samples,
                    src_name,
                    outdir,
                    pairs=pe_pairs,
                    approximant=approximant_for_title,
                )
                pair_files: dict[str, str] = pair_info.get("plots", {})
                posterior_pairs_missing_by_label[label_samples] = pair_info.get("missing_pairs", [])

                for _tok, fname in {**pair_files, **posterior_files}.items():
                    result.files_distribution.append(fname)
                    if oda_available and PictureProduct is not None:
                        fig_distributionList.append(PictureProduct.from_file(fname))

                # Higher multipoles and precession: SNRs stored in the PE samples (GWTC-4.0 on)
                try:
                    from . import multipoles as _mp

                    _mp_table, _mp_files, multipoles_html = _mp.analyse(samples_dict, label_samples, src_name, outdir)
                    _main = _mp_table[_mp_table["label"] == label_samples]
                    if _main.empty:
                        pe_log("ℹ️ [INFO] No multipole/precession SNRs in this PE file (stored from GWTC-4.0 on)",
                               event_logs)
                    else:
                        pe_log("ℹ️ [INFO] Multipole/precession SNR medians (" + label_samples + "): "
                               + ", ".join(f"{q} {m:.1f} ({e})" for q, m, e in
                                           _main[["quantity", "median", "evidence"]].itertuples(index=False)),
                               event_logs)
                    for fname in _mp_files:
                        if str(fname).endswith(".png"):
                            result.files_distribution.append(str(fname))
                            if oda_available and PictureProduct is not None:
                                fig_distributionList.append(PictureProduct.from_file(str(fname)))
                except Exception as e:  # never fail the run for this section
                    pe_log(f"⚠️ [WARN] Could not summarize the multipole/precession SNRs: {e}", event_logs)

                # Remnant and energetics: final mass and spin, radiated energy, peak luminosity
                try:
                    from . import remnants as _rem

                    _rem_table, _rem_files, _rem_html = _rem.analyse(samples_dict, label_samples, src_name, outdir)
                    multipoles_html = (multipoles_html + "\n" + _rem_html) if multipoles_html else _rem_html
                    _rm = _rem_table[_rem_table["label"] == label_samples]
                    if not _rm.empty:
                        pe_log("ℹ️ [INFO] Remnant (" + label_samples + "): "
                               + ", ".join(f"{q} {m:.3g}{(' ' + u) if u else ''}" for q, u, m in
                                           _rm[["quantity", "unit", "median"]].itertuples(index=False)), event_logs)
                    for fname in _rem_files:
                        if str(fname).endswith(".png"):
                            result.files_distribution.append(str(fname))
                            if oda_available and PictureProduct is not None:
                                fig_distributionList.append(PictureProduct.from_file(str(fname)))
                except Exception as e:  # never fail the run for this section
                    pe_log(f"⚠️ [WARN] Could not summarize the remnant: {e}", event_logs)

        except Exception as e:
            pe_log(f"❌ [ERROR] Failed creating posterior plots: {e}", event_logs)
            go_next_cell = False

    # ---------------------------------------------------------------------
    # Detector strains + waveform overlay
    # ---------------------------------------------------------------------
    strain_data: Dict[str, Any] = {}
    merger_times: Dict[str, float] = {}
    if go_next_cell and data is not None:
        _progress("Download detector strains", 55, "step 4")
        try:
            samples_dict = data.samples_dict

            label_waveform = select_label(
                data,
                pe_label=None,
                waveform_engine=waveform_engine,
                require_psd=True,
                show_labels=False,
                context="strain",
                event_logs=event_logs,
            )

            if label_waveform is None:
                pe_log(
                    "❌ [ERROR] Waveform model: no suitable label found in the PE file; "
                    "unable to load strain / build waveform.", event_logs
                )
                go_next_cell = False
            else:
                pe_log(f"ℹ️ [INFO] Waveform model: using label_waveform = {label_waveform}", event_logs)

            if go_next_cell:
                posterior_samples_wave = samples_dict[label_waveform]

                try:
                    dets_available = list(data.psd[label_waveform].keys())
                except Exception:
                    dets_available = []
                if not dets_available:      # no PSD in the file (an empty group reads as an empty dict)
                    cols = set(getattr(posterior_samples_wave, "parameters", []) or [])
                    dets_available = [d for d in ("H1", "L1", "V1", "K1") if f"{d}_time" in cols
                                      or f"{d}_optimal_snr" in cols] or ["H1", "L1", "V1"]

                pe_log(f"ℹ️ [INFO] Detectors in PE file (label {label_waveform}): {dets_available}", event_logs)

                for det in dets_available:
                    det_time_key = f"{det}_time"
                    t0_det: Optional[float] = None
                    try:
                        t0_det = float(posterior_samples_wave.maxL[det_time_key][0])
                        pe_log(f"ℹ️ [INFO] Using maxL {det_time_key} = {t0_det} for {det}", event_logs)
                    except Exception:
                        try:
                            t0_det = float(posterior_samples_wave.maxL["geocent_time"][0])
                            pe_log(f"ℹ️ [INFO] Using geocent_time = {t0_det} for {det}", event_logs)
                        except Exception:
                            pe_log(f"⚠️ [WARN] No time information for {det} in maxL table", event_logs)
                            continue

                    try:
                        strain_data[det] = load_strain(src_name, t0_det, det)
                        merger_times[det] = t0_det
                    except Exception as e:
                        pe_log(f"⚠️ [WARN] Could not load strain for {det}: {e}", event_logs)

                if not strain_data:
                    pe_log("⚠️ [WARN] No strain data could be loaded for any detector.", event_logs)
                    strain_ok = False

        except Exception as e:
            pe_log(f"❌ [ERROR] Failed loading strain data: {e}", event_logs)
            strain_ok = False

    # Generate projected waveforms / q-transforms
    if go_next_cell and strain_ok and data is not None and label_waveform is not None:
        _progress("Generate projected waveforms", 90, "step 5")
        try:
            overlay_start_before = float(overlay_start)
            overlay_stop_after = float(overlay_stop)
            q_start_before = float(q_start)
            q_stop_after = float(q_stop)

            def _sanitize_for_engine(aprx: str | None) -> str | None:
                """Convert PE-style labels (e.g. IMRPhenomXPHM-SpinTaylor) into LAL-friendly names."""
                if not aprx:
                    return None
                a = str(aprx).strip().rstrip(",;")
                if ":" in a and a.lstrip().startswith("C"):
                    # If user passed a full PE label like 'C00:SEOBNRv5PHM', take RHS
                    a = a.split(":", 1)[1].strip()
                # Drop PE-specific suffixes (':HighSpin', '-SpinTaylor') that LAL/GWSignal don't understand
                return approximant_from_label_rhs(a) or None


            for det, strain in strain_data.items():
                t0 = merger_times[det]

                # Keep the PE label for reading PSD/samples/skymap
                pe_label_waveform = label_waveform

                # Derive the "RHS" of the PE label (e.g. "IMRPhenomXPHM-SpinTaylor")
                pe_rhs = pe_label_waveform.split(":", 1)[1] if (isinstance(pe_label_waveform, str) and ":" in pe_label_waveform) else pe_label_waveform

                # Engine approximant to pass to maxL_td_waveform (LAL/GWSignal-friendly)
                requested_engine_aprx = (
                    _sanitize_for_engine(waveform_engine)
                    or _sanitize_for_engine(pe_rhs)
                )

                pe_log(
                    f"ℹ️ [INFO] Overlay config for {det}: "
                    f"PE label={pe_label_waveform}, PE rhs={pe_rhs}, engine requested={requested_engine_aprx}", event_logs
                )

                # Matched filter first: its peak time and phase align the overlay template.
                snr_times = snr_complex = snr_aprx = None
                align = None
                try:
                    snr_times, snr_complex, snr_aprx = compute_matched_filter_snr(
                        strain=strain,
                        pedata=data,
                        det=det,
                        label=pe_label_waveform,
                        t0=t0,
                        fmin=overlay_fmin,
                        fmax=None,          # the full band (to 1024 Hz), not the overlay's display band
                        requested_approximant=requested_engine_aprx,
                        allow_fallback=True,
                        event_logs=event_logs,
                        event=src_name,
                    )
                    align_info = matched_filter_alignment(snr_times, snr_complex, t0)
                    if align_info is not None:
                        align = align_info[:2]
                    elif snr_times is not None:
                        pe_log(
                            f"ℹ️ [INFO] Matched-filter peak for {det} below |ρ|=8: overlay template "
                            "left at the PE sample's time and phase.",
                            event_logs,
                        )
                except Exception as e_mf:
                    pe_log(f"⚠️ [WARN] Could not compute matched-filter SNR for {det}: {e_mf}", event_logs)

                # one detector's failure (whitening, cropping, plotting) must not skip the other detectors, the
                # q-transforms, the PSD and the skymaps
                bp_cropped = crop_temp = None
                used_aprx = requested_engine_aprx
                try:
                    bp_cropped, crop_temp, used_aprx = generate_projected_waveform(
                        strain=strain,
                        event=src_name,
                        det=det,
                        t0=t0,
                        pedata=data,
                        label=pe_label_waveform,                      # PE label for PSD/maxL context
                        requested_approximant=requested_engine_aprx,  # engine approximant
                        allow_fallback=True,
                        freqrange=(overlay_fmin, overlay_fmax),
                        time_window=(overlay_start_before, overlay_stop_after),
                        event_logs=event_logs,
                        align=align,
                    )
                except Exception as e_ov:
                    pe_log(f"⚠️ [WARN] Could not build the projected waveform for {det}: "
                           f"{type(e_ov).__name__}: {e_ov}", event_logs)

                if bp_cropped is not None and crop_temp is not None:
                
                    if requested_engine_aprx == "SEOBNRv5PHM":
                        pe_log(
                            "ℹ️ [INFO] SEOBNRv5PHM exists in PE but may not be regenerable "
                            "for strain overlays with GWSignal; fallback may occur.", event_logs
                        )
                    try:
                        fname_overlay = plot_whitened_overlay(
                            bp_cropped,
                            crop_temp,
                            src_name,
                            det,
                            outdir,
                            approximant=used_aprx,
                            t0=t0,
                            pe_label=pe_rhs,
                            engine_requested=requested_engine_aprx,   # what you tried first
                            engine_used=used_aprx,                    # what succeeded (may be fallback)
                        )
                        result.files_strain.append(fname_overlay)
                        if oda_available and PictureProduct is not None:
                            fig_strainList.append(PictureProduct.from_file(fname_overlay))
                    except Exception as e_pl:
                        pe_log(f"⚠️ [WARN] Could not plot the overlay for {det}: {type(e_pl).__name__}: {e_pl}",
                               event_logs)
                else:
                    pe_log(f"⚠️ [WARN] Skipping overlay for {det} (no waveform).", event_logs)

                try:
                    fname_q = plot_time_frequency(
                        strain=strain,
                        t0=t0,
                        event=src_name,
                        det=det,
                        outdir=outdir,
                        outseg=(-q_start_before, q_stop_after),
                        frange=(q_fmin, q_fmax),
                        fscale=q_fscale,
                        approximant=used_aprx,
                    )
                    result.files_strain.append(fname_q)
                    if oda_available and PictureProduct is not None:
                        fig_strainList.append(PictureProduct.from_file(fname_q))
                except Exception as e_q:
                    pe_log(f"⚠️ [WARN] Could not create q-transform for {det}: {e_q}", event_logs)

                try:
                    if snr_times is not None and snr_complex is not None:
                        fname_snr = plot_matched_filter_snr(
                            snr_times,
                            snr_complex,
                            event=src_name,
                            det=det,
                            outdir=outdir,
                            t0=t0,
                            pe_label=pe_rhs,
                            engine_used=snr_aprx,
                        )
                        result.files_strain.append(fname_snr)
                        if oda_available and PictureProduct is not None:
                            fig_strainList.append(PictureProduct.from_file(fname_snr))
                except Exception as e_mf:
                    pe_log(f"⚠️ [WARN] Could not create matched-filter SNR plot for {det}: {e_mf}", event_logs)


        except Exception as e:
            pe_log(f"❌ [ERROR] Failed creating projected waveforms / q-transforms: {e}", event_logs)

    # ---------------------------------------------------------------------
    # PSD plot
    # ---------------------------------------------------------------------
    if go_next_cell and data is not None and label_waveform is not None:
        try:
            psd = data.psd[label_waveform]
            fig = psd.plot(fmin=20)
            ax = fig.gca()
            ax.set_ylim(1e-48, 1e-40)
            ax.set_title(f"PSD model (waveform: {label_waveform})", fontsize=10)
            plt.tight_layout()

            waveform = label_waveform.split(":", 1)[1] if ":" in label_waveform else label_waveform
            fname_psd = os.path.join(outdir, f"{src_name}_{waveform}_psd.png")
            fig.savefig(fname_psd, dpi=150)
            plt.close(fig)

            result.files_psd.append(fname_psd)
            if oda_available and PictureProduct is not None:
                fig_psdList.append(PictureProduct.from_file(fname_psd))

        except Exception as e:
            # a missing PSD (no label has one and no supplement is registered) loses this plot only, not the skymaps
            pe_log(f"⚠️ [WARN] Could not create the PSD plot: {type(e).__name__}: {e}", event_logs)

    # ---------------------------------------------------------------------
    # Skymap plot
    # ---------------------------------------------------------------------
    if go_next_cell and data is not None and label_waveform is not None:
        try:
            fig, ax = data.skymap[label_waveform].plot(contour=[50, 90])
            
            # shrink the "50% area / 90% area" annotation
            for t in ax.texts + fig.texts:
                s = t.get_text()
                if "area" in s and "deg" in s:
                    t.set_fontsize(6)
            ax.set_title(f"Skymap (waveform: {label_waveform})", fontsize=8)
            ax.tick_params(axis="both", labelsize=7)
            ax.set_xlabel(ax.get_xlabel(), fontsize=7)
            ax.set_ylabel(ax.get_ylabel(), fontsize=7)

            try:
                from matplotlib.colorbar import Colorbar  # type: ignore
                for obj in fig.get_children():
                    if isinstance(obj, Colorbar):
                        obj.ax.tick_params(labelsize=6)
                        if obj.ax.yaxis.label is not None:
                            obj.ax.yaxis.label.set_fontsize(7)
            except Exception:
                pass

            waveform = label_waveform.split(":", 1)[1] if ":" in label_waveform else label_waveform
            fname_sky = os.path.join(outdir, f"{src_name}_{waveform}_skymap.png")
            fig.savefig(fname_sky, dpi=150)
            plt.close(fig)

            result.files_skymap.append(fname_sky)
            if oda_available and PictureProduct is not None:
                fig_skymapList.append(PictureProduct.from_file(fname_sky))

        except Exception as e:
            # Last step: the other outputs are already written, so do not fail the run.
            pe_log(f"⚠️ [WARN] Could not create skymap plot: {e}", event_logs)

    # ---------------------------------------------------------------------
    # 3D sky map (FITS map of the release: volume, distance by direction, galaxies)
    # ---------------------------------------------------------------------
    skymap3d_html = ""
    if skymap_3d and go_next_cell and data is not None:
        try:
            import numpy as np

            from .skymap3d import catalog_of_pe_file, run_skymap3d

            _cat = catalog_of_pe_file(pe_file_name) if pe_file_name else None
            try:
                dist_samples = np.asarray(data.samples_dict[label_waveform]["luminosity_distance"], float)
            except Exception:
                dist_samples = None
            out3d = run_skymap3d(
                src_name, label_waveform, outdir, pe_file_name=pe_file_name, catalog=catalog,
                version=(zenodo_versions or {}).get(_cat or catalog or ""), galaxies=galaxies,
                galaxy_max_area=galaxy_max_area, dist_samples=dist_samples,
                log_cb=lambda m: pe_log(m, event_logs),
            )
            if out3d is not None:
                skymap3d_html = out3d["html"]
                for f in out3d["files"]:
                    result.files_skymap.append(f)
                    if f.endswith(".png") and oda_available and PictureProduct is not None:
                        fig_skymapList.append(PictureProduct.from_file(f))
        except Exception as e:
            pe_log(f"⚠️ [WARN] Could not build the 3D sky map: {e}", event_logs)

    _progress("Finish", 100, "step 6")

    # ---------------------------------------------------------------------
    # HTML report
    # ---------------------------------------------------------------------
    if out_report_html:
        out_path = Path(out_report_html)
        out_path.parent.mkdir(parents=True, exist_ok=True)

        plot_files = sorted(outdir.glob("*.png"), key=_pe_plot_sort_key)
        other_files = sorted([p for p in outdir.iterdir() if p.is_file() and p.suffix.lower() != ".png"])

        _write_parameters_estimation_report(
            out_path=out_path,
            title=f"Parameter estimation: {src_name}",
            plots=plot_files,
            files=other_files,
            params=dict(
                src_name=src_name,
                start=start,
                stop=stop,
                fmin=shared_fmin,
                fmax=shared_fmax,
                overlay_start=overlay_start,
                overlay_stop=overlay_stop,
                overlay_fmin=overlay_fmin,
                overlay_fmax=overlay_fmax,
                q_start=q_start,
                q_stop=q_stop,
                q_fmin=q_fmin,
                q_fmax=q_fmax,
                q_fscale=q_fscale,
                pe_label=pe_label,
                waveform_engine=waveform_engine,
                data_repo=data_repo,
                catalog=catalog,
            ),
            posterior_keys_by_label=posterior_keys_by_label,
            missing_pe_vars_by_label=missing_by_label,
            requested_pe_vars=pe_vars or [],
            posterior_pairs_missing_by_label=posterior_pairs_missing_by_label,
            requested_pe_pairs=pe_pairs or [],
            event_logs=event_logs,
            extra_html=multipoles_html + skymap3d_html,
        )

    # ---------------------------------------------------------------------
    # Finalize outputs
    # ---------------------------------------------------------------------
    result.tool_log = event_logs
    result.fig_distribution = fig_distributionList
    result.fig_strain = fig_strainList
    result.fig_psd = fig_psdList
    result.fig_skymap = fig_skymapList
    LAST_RESULT = result

    if not go_next_cell or data is None:
        last_msg = event_logs[-1].strip()
        raise ValueError(last_msg or "Parameter estimation failed before producing outputs.")

    return {
        "fig_distribution": result.files_distribution,
        "fig_strain": result.files_strain,
        "fig_psd": result.files_psd,
        "fig_skymap": result.files_skymap,
        "tool_log": event_logs,
    }
