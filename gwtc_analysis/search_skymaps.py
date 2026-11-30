# gwtc_analysis/search_skymaps.py
from __future__ import annotations

import csv
import json
import re
import warnings
from pathlib import Path
from typing import Any, Iterable, Optional

import numpy as np

from .read_skymap import plot_skymap_with_ra_dec
from .catalog_registry import products_catalog as _products_catalog
from .report import options_html, record_skymaps


def _tqdm_or_none():
    try:
        from tqdm.auto import tqdm  # type: ignore
        return tqdm
    except Exception:
        return None

def _expand_catalogs_for_skymaps(catalogs: list[str]) -> list[str]:
    """
    Expand ALL selector for search_skymaps.

    ALL means the catalogs with skymap releases (catalog_registry); GWTC-1 has none, GWTC-2.1 covers it.
    """
    cats = [c for c in (catalogs or []) if c]

    if "ALL" in cats:
        from .catalog_registry import skymap_catalogs

        cats = skymap_catalogs()

    # de-dup preserve order
    out: list[str] = []
    seen: set[str] = set()
    for c in cats:
        if c not in seen:
            seen.add(c)
            out.append(c)
    return out

def _skymap_sources(catalogs: list[str]) -> tuple[list[str], dict[str, set[str]]]:
    """The catalogs whose releases hold the skymaps, and the events to keep in each.

    A catalog without a skymap release of its own (GWTC-1) is read from the release that holds its
    products (GWTC-2.1), restricted to the events of its GWOSC list; named with that release, the whole
    release is read.
    """
    from .catalog_registry import gwosc_list, products_catalog
    from .gw_stat import fetch_gwtc_events

    sources: list[str] = []
    only: dict[str, set[str]] = {}
    whole: set[str] = set()
    for c in catalogs:
        p = products_catalog(c)
        if p not in sources:
            sources.append(p)
        if p == c:
            whole.add(p)
        else:
            only.setdefault(p, set()).update((fetch_gwtc_events(gwosc_list(c)) or {}).get("events", {}))
    return sources, {p: ids for p, ids in only.items() if p not in whole}


def _one_map_per_event(names: list, label: str) -> list:
    """The maps to search among `names` (paths or keys): all of them for label 'any', else one per event, the
    `label` map or the fallback of `gw_stat.choose_skymap`. A substring filter on the label would keep several
    maps per event for 'Mixed' in GWTC-3 ('Mixed', 'Mixed:NSBH:HighSpin', ...) and none in GWTC-5.0."""
    from .gw_stat import choose_skymap, skymap_waveform

    if not label or label.lower() == "any":
        return list(names)
    by_event: dict[str, dict[str, Any]] = {}
    for n in names:
        m = re.search(r"GW\d{6}_\d{6}", str(n))
        if m:
            by_event.setdefault(m.group(0), {}).setdefault(skymap_waveform(str(n)), n)
    keep = {id(choose_skymap(maps, label)[1]) for maps in by_event.values()}
    return [n for n in names if id(n) in keep]


def _event_selected(event_id: str, selected: set[str]) -> bool:
    """Whether a skymap event (GWYYMMDD_HHMMSS...) is one of the selected GWOSC events (full or short names)."""
    m = re.search(r"GW(\d{6})(_\d{6})?", event_id or "")
    if not m:
        return event_id in selected
    for ev in selected:
        n = re.search(r"GW(\d{6})(_\d{6})?", ev)
        if n and n.group(1) == m.group(1) and (not n.group(2) or not m.group(2) or n.group(2) == m.group(2)):
            return True
    return False


def run_search_skymaps(
    *,
    catalogs: list[str],
    out_events_tsv: str | None,
    out_report_html: Optional[str],
    events_json: dict | str | None = None,
    ra_deg: float,
    dec_deg: float,
    prob: float,
    plots_dir: Optional[str] = None,
    data_repo: str = "zenodo",            # as the CLI
    skymap_label: str = "Mixed",
    zenodo_versions: Optional[dict[str, str]] = None,
) -> None:
    """
    Search GWTC sky localizations for whether a given (RA, Dec) lies inside a requested credible region.

    data_repo:
      - "zenodo": use the official Zenodo skymap tarballs (latest release version,
                  or the one given per catalog in `zenodo_versions`, e.g. {"GWTC-3": "v2"})
      - "s3":     scan the gwtc bucket (minio)
      - "galaxy": use Galaxy-staged collections under galaxy_inputs/<CATALOG>-SKYMAPS
    """
    catalogs = _expand_catalogs_for_skymaps(list(catalogs))
    selected_event_ids = _extract_event_ids(events_json)
    # GWTC-1 is read from the GWTC-2.1 skymaps, keeping its own events
    catalogs, catalog_events = _skymap_sources(catalogs)
    requested_percent = 100.0 * prob

    def selection(catalog: str) -> Optional[set[str]]:
        """The events to search in a catalog's maps: the catalog's own events (GWTC-1 inside GWTC-2.1) intersected
        with the user's selection; an empty set means all, None that the selection has none of them."""
        own = catalog_events.get(catalog)
        if own is None:
            return selected_event_ids
        if not selected_event_ids:
            return own
        both = {e for e in own if _event_selected(e, selected_event_ids)}
        return both or None

    rows: list[dict[str, Any]] = []

    if out_events_tsv is None:
        out_events_tsv = "search_skymaps.tsv"

    if plots_dir is None:
        plots_dir = "sky_plots"

    plots_path = Path(plots_dir)
    plots_path.mkdir(parents=True, exist_ok=True)

    wf = (skymap_label or "").strip()

    # -------------------------
    # S3 repo
    # -------------------------
    zenodo_catalogs = list(catalogs) if data_repo == "zenodo" else []
    # a mirror: the S3 bucket, or the Galaxy history when no collection is staged (the Galaxy tool stages them)
    mirror = data_repo if data_repo == "s3" or (data_repo == "galaxy" and not Path("galaxy_inputs").exists()) else None
    if mirror:
        # the maps of the selected Zenodo version, from the mirror when it holds them, else from Zenodo
        from .data_repo import skymap_release_tag
        from .galaxy_store import repo_label, store_client
        from .gw_stat import _catalog_to_s3_prefix

        bucket = "gwtc"

        tqdm = _tqdm_or_none()
        matched = 0
        errors = 0

        pbar = tqdm(total=None, unit=" skymap", desc="S3 skymaps") if tqdm is not None else None

        try:
            for catalog in catalogs:
                if selection(catalog) is None:
                    continue
                prefix = _catalog_to_s3_prefix(catalog)

                # never scan the whole bucket: a catalog without a folder there (GWTC-4.1) is read from Zenodo
                if not prefix or prefix == "/":
                    zenodo_catalogs.append(catalog)
                    continue

                try:
                    tag = skymap_release_tag(catalog, (zenodo_versions or {}).get(_products_catalog(catalog))) + "-"
                    client = store_client(mirror)
                    keys = [o.object_name for o in client.list_objects(bucket_name=bucket, prefix=prefix, recursive=True)
                            if o.object_name.endswith((".fits", ".fits.gz"))
                            and o.object_name.rsplit("/", 1)[-1].startswith(tag)]
                except Exception as e:             # the mirror unreachable: Zenodo
                    print(f"[search_skymaps] {repo_label(mirror)} failed for {catalog} ({type(e).__name__}: {e}): "
                          "using Zenodo")
                    keys = []
                if not keys:
                    print(f"[search_skymaps] no skymap of the selected {catalog} release on the {repo_label(mirror)}: "
                          "using Zenodo")
                    zenodo_catalogs.append(catalog)
                    continue
                for key in _one_map_per_event(keys, wf):

                    try:
                        resp = client.get_object(bucket_name=bucket, object_name=key)
                        try:
                            data = resp.read()
                        finally:
                            resp.close()
                            resp.release_conn()
                        record_skymaps(catalog, repo_label(mirror))

                        before_len = len(rows)
                        _process_one_skymap_s3_object(
                            rows=rows,
                            catalog=catalog,
                            s3_key=key,
                            s3_bytes=data,
                            selected_event_ids=selection(catalog),
                            ra_deg=ra_deg,
                            dec_deg=dec_deg,
                            prob=prob,
                            requested_percent=requested_percent,
                            plots_path=plots_path,
                        )

                        if len(rows) > before_len:
                            last = rows[-1]
                            if last.get("status") == "ok" and last.get("inside_requested_credible") is True:
                                matched += 1
                            if last.get("status") == "error":
                                errors += 1

                    except Exception:
                        errors += 1
                        rows.append(
                            dict(
                                catalog=catalog,
                                event_id="",
                                skymap_path=key,
                                status="error",
                                error="download_or_process_failed",
                            )
                        )

                    if pbar is not None:
                        pbar.update(1)
                        try:
                            pbar.set_postfix(matched=matched, errors=errors)
                        except Exception:
                            pass
                        try:
                            pbar.set_description(f"S3 skymaps ({catalog})")
                        except Exception:
                            pass

        finally:
            if pbar is not None:
                pbar.close()

    # -------------------------
    # Zenodo repo
    # -------------------------
    if zenodo_catalogs:
        from .gw_stat import (
            build_skymap_index_from_tar,
            download_zenodo_skymaps_tarball,
            select_skymap_member,
            skymap_event_key,
        )

        import tarfile

        prefer = "Mixed" if skymap_label.lower() == "any" else skymap_label
        zenodo_label = "Zenodo" + (f" (not on the {repo_label(mirror)})" if mirror else "")

        tqdm = _tqdm_or_none()
        matched = 0
        errors = 0
        miss = 0

        # We iterate by event ids (fast) rather than by tar members (slow).
        pbar = tqdm(total=None, unit=" event", desc="Zenodo skymaps") if tqdm else None

        for catalog in zenodo_catalogs:
            sel = selection(catalog)
            if sel is None:
                continue
            event_ids = sorted(sel) if sel else []
            tar_path = download_zenodo_skymaps_tarball(
                catalog, progress=True, verbose=False, version=(zenodo_versions or {}).get(_products_catalog(catalog))
            )
            index = build_skymap_index_from_tar(tar_path, verbose=False)

            # If no filtering is provided, fall back to scanning all events in index (heavier)
            if not event_ids:
                event_keys = sorted({ev for (ev, _approx) in index.keys()})
            else:
                known_events = {ev for (ev, _approx) in index.keys()}
                event_keys = []
                for ev in event_ids:
                    key = skymap_event_key(ev, known_events)
                    if key:
                        event_keys.append(key)

            with tarfile.open(tar_path, mode="r:gz") as tf:
                def members(ev_key):
                    """The maps of an event to search: all of them for 'any', else the preferred one ([None]: none)."""
                    if str(wf).lower() == "any":
                        return sorted(index[k] for k in index if k[0] == ev_key) or [None]
                    return [select_skymap_member(index, ev_key, prefer=prefer)]

                for ev_key, member_name in ((e, m) for e in event_keys for m in members(e)):
                    if member_name is None:
                        miss += 1
                        if pbar is not None:
                            pbar.update(1)
                            try:
                                pbar.set_postfix(matched=matched, miss=miss, errors=errors)
                            except Exception:
                                pass
                        continue

                    try:
                        f = tf.extractfile(member_name)
                        if f is None:
                            raise OSError(f"could not extract {member_name}")
                        data = f.read()
                        record_skymaps(catalog, zenodo_label)

                        before_len = len(rows)
                        _process_one_skymap_zenodo_member(
                            rows=rows,
                            catalog=catalog,
                            member_name=member_name,
                            member_bytes=data,
                            selected_event_ids=set(),        # already selected by event key
                            ra_deg=ra_deg,
                            dec_deg=dec_deg,
                            prob=prob,
                            requested_percent=requested_percent,
                            plots_path=plots_path,
                        )

                        if len(rows) > before_len:
                            last = rows[-1]
                            if last.get("status") == "ok" and last.get("inside_requested_credible") is True:
                                matched += 1
                            if last.get("status") == "error":
                                errors += 1

                    except Exception:
                        errors += 1
                        rows.append(
                            dict(
                                catalog=catalog,
                                event_id=ev_key,
                                skymap_path=f"zenodo:{catalog}:{member_name}",
                                status="error",
                                error="extract_or_process_failed",
                            )
                        )

                    if pbar is not None:
                        pbar.update(1)
                        try:
                            pbar.set_postfix(matched=matched, miss=miss, errors=errors)
                        except Exception:
                            pass
                        try:
                            pbar.set_description(f"Zenodo skymaps ({catalog})")
                        except Exception:
                            pass

        if pbar is not None:
            pbar.close()

        out_tsv_path = Path(out_events_tsv)
        _write_tsv(out_tsv_path, rows)

        if out_report_html:
            _write_search_skymaps_report(out_path=Path(out_report_html), rows=rows, tsv_path=out_tsv_path)
        return

    if mirror:                                # every catalog found on the mirror
        out_tsv_path = Path(out_events_tsv)
        _write_tsv(out_tsv_path, rows)
        if out_report_html:
            _write_search_skymaps_report(out_path=Path(out_report_html), rows=rows, tsv_path=out_tsv_path)
        return

    # -------------------------
    # Galaxy repo
    # -------------------------
    if data_repo == "galaxy":
        from .gw_stat import resolve_galaxy_inputs_dir

        for catalog in catalogs:
            if selection(catalog) is None:
                continue
            try:
                base_path = Path(resolve_galaxy_inputs_dir(catalog=catalog, kind="SKYMAPS", base_dir="galaxy_inputs"))
            except Exception as e:
                rows.append(
                    dict(
                        catalog=catalog,
                        event_id="",
                        skymap_path=f"galaxy_inputs/{catalog}-SKYMAPS",
                        status="error",
                        error=str(e),
                    )
                )
                continue

            if not base_path.exists():
                rows.append(
                    dict(
                        catalog=catalog,
                        event_id="",
                        skymap_path=str(base_path),
                        status="error",
                        error="skymaps directory not found",
                    )
                )
                continue

            for skymap_path in _one_map_per_event(list(_iter_skymaps(base_path)), wf):
                record_skymaps(catalog, "Galaxy collection")
                _process_one_skymap(
                    rows=rows,
                    catalog=catalog,
                    skymap_path=skymap_path,
                    selected_event_ids=selection(catalog),
                    ra_deg=ra_deg,
                    dec_deg=dec_deg,
                    prob=prob,
                    requested_percent=requested_percent,
                    plots_path=plots_path,
                )

        out_tsv_path = Path(out_events_tsv)
        _write_tsv(out_tsv_path, rows)

        if out_report_html:
            _write_search_skymaps_report(out_path=Path(out_report_html), rows=rows, tsv_path=out_tsv_path)
        return

    raise ValueError(f"Unknown data_repo={data_repo!r}. Expected one of: zenodo, s3, galaxy.")


def _process_one_skymap(
    *,
    rows: list[dict[str, Any]],
    catalog: str,
    skymap_path: Path,
    selected_event_ids: set[str],
    ra_deg: float,
    dec_deg: float,
    prob: float,
    requested_percent: float,
    plots_path: Path,
) -> None:
    event_id = _event_id_from_filename(skymap_path)

    if selected_event_ids and not _event_selected(event_id, selected_event_ids):
        return

    plot_png = ""
    try:
        cls_at_point = credible_level_at_radec_percent(skymap_path, ra_deg, dec_deg)
        inside = cls_at_point <= requested_percent

        # Plot ONLY for hits (prevents lots of irrelevant plots for small prob). A failed plot (its sky backdrop is
        # downloaded on first use) must not turn a hit into an error: the credible level is the result.
        if inside:
            from .gw_stat import skymap_waveform

            wf = skymap_waveform(Path(skymap_path).name)     # several maps of one event with --skymap-label any
            safe_title = _safe_filename(event_id if wf == "Unknown" or wf in event_id else f"{event_id}_{wf}")
            try:
                produced = plot_skymap_with_ra_dec(
                    str(skymap_path),
                    safe_title,
                    ra_deg,
                    dec_deg,
                    "grey",
                    contour_levels=(50, 90, prob * 100.0),
                    out_dir=plots_path,
                )
                plot_png = _normalize_plot_output(produced, plots_path / f"{safe_title}.png")
            except Exception as e:
                print(f"[search_skymaps] WARN: no plot for {event_id}: {type(e).__name__}: {e}")

        rows.append(
            dict(
                catalog=catalog,
                event_id=event_id,
                skymap_path=str(skymap_path),
                requested_credible_percent=requested_percent,
                credible_at_point_percent=cls_at_point,
                inside_requested_credible=bool(inside),
                plot_png=str(plot_png) if plot_png else "",
                status="ok",
                error="",
            )
        )
    except Exception as e:
        rows.append(
            dict(
                catalog=catalog,
                event_id=event_id,
                skymap_path=str(skymap_path),
                plot_png=str(plot_png) if plot_png else "",
                status="error",
                error=str(e),
            )
        )


def _process_one_skymap_zenodo_member(
    *,
    rows: list[dict[str, Any]],
    catalog: str,
    member_name: str,
    member_bytes: bytes,
    selected_event_ids: set[str],
    ra_deg: float,
    dec_deg: float,
    prob: float,
    requested_percent: float,
    plots_path: Path,
) -> None:
    """
    Adapter for Zenodo skymaps:
      - write bytes to a temporary FITS/FITS.GZ file
      - suppress noisy warnings during batch runs
      - reuse _process_one_skymap()
      - patch output row so TSV contains Zenodo member path (not deleted temp path)
    """
    tmp_dir = plots_path / ".tmp_skymaps"
    tmp_dir.mkdir(parents=True, exist_ok=True)

    tmp_name = Path(member_name).name
    tmp_path = tmp_dir / tmp_name

    try:
        tmp_path.write_bytes(member_bytes)

        with warnings.catch_warnings():
            _suppress_skymap_warnings()

            before_len = len(rows)
            _process_one_skymap(
                rows=rows,
                catalog=catalog,
                skymap_path=tmp_path,
                selected_event_ids=selected_event_ids,
                ra_deg=ra_deg,
                dec_deg=dec_deg,
                prob=prob,
                requested_percent=requested_percent,
                plots_path=plots_path,
            )

            if len(rows) > before_len:
                rows[-1]["skymap_path"] = f"zenodo:{catalog}:{member_name}"
                rows[-1]["skymap_local_tmp"] = ""

    finally:
        try:
            tmp_path.unlink(missing_ok=True)
        except Exception:
            pass


def _process_one_skymap_s3_object(
    *,
    rows: list[dict[str, Any]],
    catalog: str,
    s3_key: str,
    s3_bytes: bytes,
    selected_event_ids: set[str],
    ra_deg: float,
    dec_deg: float,
    prob: float,
    requested_percent: float,
    plots_path: Path,
) -> None:
    """
    Adapter for S3 skymaps:
      - write bytes to a temporary FITS/FITS.GZ file
      - suppress noisy warnings during batch runs
      - reuse _process_one_skymap()
      - patch output row so TSV contains the S3 key (not deleted temp path)
    """
    tmp_dir = plots_path / ".tmp_skymaps"
    tmp_dir.mkdir(parents=True, exist_ok=True)

    tmp_name = Path(s3_key).name
    tmp_path = tmp_dir / tmp_name

    try:
        tmp_path.write_bytes(s3_bytes)

        with warnings.catch_warnings():
            _suppress_skymap_warnings()

            before_len = len(rows)
            _process_one_skymap(
                rows=rows,
                catalog=catalog,
                skymap_path=tmp_path,
                selected_event_ids=selected_event_ids,
                ra_deg=ra_deg,
                dec_deg=dec_deg,
                prob=prob,
                requested_percent=requested_percent,
                plots_path=plots_path,
            )

            if len(rows) > before_len:
                rows[-1]["skymap_path"] = s3_key
                rows[-1]["skymap_local_tmp"] = ""

    finally:
        try:
            tmp_path.unlink(missing_ok=True)
        except Exception:
            pass


def _suppress_skymap_warnings() -> None:
    # ligo.skymap / matplotlib noise
    warnings.filterwarnings("ignore", message=r".*Setting the 'color' property.*", category=UserWarning)
    warnings.filterwarnings(
        "ignore",
        message=r".*set_ticklabels\(\) should only be used.*FixedLocator.*",
        category=UserWarning,
    )
    # astropy WCS FITSFixedWarning: RADECSYS deprecated
    try:
        from astropy.wcs.wcs import FITSFixedWarning  # type: ignore

        warnings.filterwarnings("ignore", category=FITSFixedWarning, module=r"astropy\.wcs\.wcs")
    except Exception:
        pass


def _write_search_skymaps_report(*, out_path: Path, rows: list[dict[str, Any]], tsv_path: Path) -> None:
    import html

    n_total = len(rows)
    n_ok = sum(1 for r in rows if r.get("status") == "ok")
    n_err = sum(1 for r in rows if r.get("status") == "error")
    n_hit = sum(1 for r in rows if r.get("status") == "ok" and r.get("inside_requested_credible") is True)
    n_plots = sum(1 for r in rows if r.get("plot_png"))

    hit_rows = [
        r
        for r in rows
        if r.get("status") == "ok" and r.get("inside_requested_credible") is True and r.get("plot_png")
    ]

    lines: list[str] = []
    lines.append("<html><head><meta charset='utf-8'><title>search_skymaps report</title></head><body>")
    lines.append("<h1>search_skymaps report</h1>")
    lines.append("<ul>")
    lines.append(f"<li>Total processed: {n_total}</li>")
    lines.append(f"<li>OK: {n_ok} | Errors: {n_err}</li>")
    lines.append(f"<li>Hits (inside requested credible region): {n_hit}</li>")
    lines.append(f"<li>Plots produced: {n_plots}</li>")
    lines.append(f"<li>TSV: {html.escape(str(tsv_path))}</li>")
    lines.append("</ul>")

    if not hit_rows:
        lines.append(
            "<p><b>No hits</b> (no skymaps contained the requested position at the requested probability).</p>"
        )
    else:
        lines.append("<h2>Hits</h2>")
        lines.append("<table border='1' cellspacing='0' cellpadding='6'>")
        lines.append("<tr><th>Catalog</th><th>Event</th><th>Skymap</th><th>Credible @ point (%)</th><th>Plot</th></tr>")

        for r in hit_rows:
            catalog = html.escape(str(r.get("catalog", "")))
            event_id = html.escape(str(r.get("event_id", "")))
            skymap = html.escape(str(r.get("skymap_path", "")))
            cap = r.get("credible_at_point_percent", "")
            cap_s = html.escape(f"{cap:.3g}" if isinstance(cap, (int, float)) else str(cap))
            plot_png = str(r.get("plot_png", ""))

            try:
                rel_plot = str(Path(plot_png).relative_to(out_path.parent))
            except Exception:
                rel_plot = plot_png
            rel_plot_esc = html.escape(rel_plot)

            lines.append(
                "<tr>"
                f"<td>{catalog}</td>"
                f"<td>{event_id}</td>"
                f"<td><code>{skymap}</code></td>"
                f"<td>{cap_s}</td>"
                f"<td><a href='{rel_plot_esc}'><img src='{rel_plot_esc}' style='max-width:480px; height:auto;'/></a></td>"
                "</tr>"
            )

        lines.append("</table>")

    lines.append(options_html() + "</body></html>\n")
    out_path.write_text("\n".join(lines), encoding="utf-8")


def credible_level_at_radec_percent(skymap_path: Path, ra_deg: float, dec_deg: float) -> float:
    """Greedy credible level at the pixel containing (ra,dec), on the multi-order pixels of the map (a flattened
    GWTC-5 map takes several GB). Returns percent in [0,100]."""
    from .skymap_moc import credible_level_at, read_moc

    return 100.0 * credible_level_at(read_moc(skymap_path), ra_deg, dec_deg)


def _iter_skymaps(base: Path) -> Iterable[Path]:
    for p in base.rglob("*"):
        if not p.is_file():
            continue
        n = p.name.lower()
        if n.endswith(".fits") or n.endswith(".fits.gz"):
            yield p


def _event_id_from_filename(f: Path) -> str:
    m = re.search(r"(GW\d{6,}[A-Za-z0-9_-]*)", f.name)
    if m:
        return m.group(1)
    name = f.name
    if name.endswith(".fits.gz"):
        return name[:-8]
    if name.endswith(".fits"):
        return name[:-5]
    return f.stem


def _safe_filename(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", s).strip("_") or "event"


def _normalize_plot_output(produced: str, final_path: Path) -> str:
    produced_path = Path(produced)
    candidates = [produced_path, produced_path.with_suffix(".png")]
    found: Path | None = None
    for c in candidates:
        if c.exists() and c.is_file():
            found = c
            break
    if found is None:
        return ""

    final_path.parent.mkdir(parents=True, exist_ok=True)
    if final_path.exists():
        final_path.unlink()
    found.rename(final_path)
    return str(final_path)


def _extract_event_ids(events_json: dict | str | None) -> set[str]:
    data: Any = events_json
    if events_json is None:
        return set()

    if isinstance(events_json, str):
        p = Path(events_json)
        if not p.exists():
            raise FileNotFoundError(f"--events-json: no such file {events_json!r}")
        data = json.loads(p.read_text(encoding="utf-8"))

    ids: set[str] = set()

    def add_id(x: Any) -> None:
        if isinstance(x, str) and x.strip():
            ids.add(x.strip())

    if isinstance(data, dict):
        if "id" in data:
            add_id(data["id"])
        if "event_id" in data:
            add_id(data["event_id"])
        if "events" in data:
            ev = data["events"]
            if isinstance(ev, dict):          # the GWOSC API form: {"events": {id: {...}}}
                for k, item in ev.items():     # the full name of the key (a common name like GW190521 is ambiguous)
                    full = re.search(r"GW\d{6}_\d{6}", str(k))
                    add_id(full.group(0) if full else
                           (item.get("commonName") if isinstance(item, dict) else None) or k)
            if isinstance(ev, list):
                for item in ev:
                    if isinstance(item, str):
                        add_id(item)
                    elif isinstance(item, dict):
                        add_id(item.get("id") or item.get("event_id") or item.get("name"))
    elif isinstance(data, list):
        for item in data:
            if isinstance(item, str):
                add_id(item)
            elif isinstance(item, dict):
                add_id(item.get("id") or item.get("event_id") or item.get("name"))

    return ids


def _write_tsv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("", encoding="utf-8")
        return

    keys: list[str] = []
    seen: set[str] = set()
    for r in rows:
        for k in r.keys():
            if k not in seen:
                keys.append(k)
                seen.add(k)

    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=keys, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow(r)
