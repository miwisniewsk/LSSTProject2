#!/usr/bin/env python
"""
batch_photometry.py - run LSST_JWST_HST_psf_matched_photometry.ipynb on many galaxies.

The script executes the notebook's own code cells for every target, so the batch uses
exactly the same, validated code as the interactive notebook.

    python batch_photometry.py targets.csv --config batch_config.py

targets.csv   columns: name, ra, dec  (degrees). Any further column whose name is a notebook
              parameter (e.g. CUTOUT_ARCSEC, TARGET_EXTRA_SEGMENTS) overrides it for that
              target only.
batch_config  optional Python file with parameter assignments applied to every target
              (e.g. PSF_DIR = "psfs", NEI_MASK_MODE = "fixed"). Same names as the notebook's
              parameter cell.

Storage (see the notebook / description for the reasoning):
  * everything downloaded or intermediate goes to --scratch (default /deleted-sundays/$USER/...,
    which has no quota on the RSP but is cleared on Sundays) and is deleted after each galaxy;
  * kept in --out (your home directory) for each galaxy:
        <name>_photometry.ecsv        all bands and apertures
        <name>_segmentation.png       the QA plot to check by eye   (--figures qa / all)
        <name>_sed.png                the SED plot                  (--figures qa / all)
        <name>_psfmatched.fits.fz     PSF-matched images on the LSST grid, compressed
        <name>_detection_stack.fits.fz  the detection image, compressed   (--keep-cubes)
        <name>_log.txt                everything the notebook printed
  * and for the whole batch: all_photometry.ecsv (one table, column `name`) and failed.txt.

Re-running the same command skips finished galaxies (use --redo to force) and retries the
failed ones. Intermediate files still in --scratch are reused, so a retry does not download
again (unless the scratch area was cleared on Sunday).

Run it from a terminal on the RSP, in the folder that contains the notebook, dja_cutouts.py
and the PSF folder. For long runs:   nohup python batch_photometry.py ... > batch.log 2>&1 &
"""
import argparse
import contextlib
import gc
import io
import json
import os
import re
import shutil
import sys
import time
import traceback
from collections import OrderedDict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.table import Table, vstack

CORE_CELLS = ["imports", "lsst_fetch", "dja_fetch", "load_helpers", "load", "fill_holes",
              "kernels", "match", "detect", "aperture", "photometry"]
QA_CELLS = {"qa": ["detect_plot", "final_plots"],
            "all": ["quicklook", "kernel_plot", "detect_plot", "final_plots"],
            "none": []}
NOTEBOOK_ORDER = ["imports", "lsst_fetch", "dja_fetch", "quicklook", "load_helpers", "load",
                  "fill_holes", "kernels", "kernel_plot", "match", "detect", "aperture",
                  "detect_plot", "photometry", "final_plots"]


# ----------------------------------------------------------------------------------------
def load_cells(path):
    """{tag: source} for the notebook's code cells marked '# [cell:tag]'."""
    nb = json.load(open(path))
    cells = {}
    for c in nb["cells"]:
        if c["cell_type"] != "code":
            continue
        src = "".join(c["source"])
        m = re.match(r"#\s*\[cell:([\w-]+)\]", src.lstrip())
        if m:
            cells[m.group(1)] = src
    missing = [t for t in ["params"] + CORE_CELLS if t not in cells]
    if missing:
        raise RuntimeError(f"notebook {path} lacks cells {missing}")
    return cells


def safe_name(s):
    return re.sub(r"[^A-Za-z0-9._-]+", "_", str(s)).strip("_") or "target"


class CachingButler:
    """Wraps the Butler and keeps the last few deep coadds (whole patches) in memory, so
    that galaxies in the same patch do not load it again."""
    cache = OrderedDict()
    max_items = 7
    _real = None

    def __init__(self, *args, **kwargs):
        if CachingButler._real is None:
            from lsst.daf.butler import Butler
            CachingButler._real = Butler
        self._b = CachingButler._real(*args, **kwargs)

    def __getattr__(self, name):
        return getattr(self._b, name)

    def get(self, ref_or_type, data_id=None, **kwargs):
        if data_id is None and hasattr(ref_or_type, "dataId"):
            dtype, did = ref_or_type.datasetType.name, ref_or_type.dataId
        else:
            dtype, did = str(ref_or_type), (data_id or {})
        try:
            key = (dtype,) + tuple(str(did[k]) for k in ("tract", "patch", "band"))
        except Exception:
            key = None
        if key is not None and not kwargs and key in self.cache:
            self.cache.move_to_end(key)
            return self.cache[key]
        obj = (self._b.get(ref_or_type, **kwargs) if data_id is None
               else self._b.get(ref_or_type, data_id, **kwargs))
        if key is not None and not kwargs:
            self.cache[key] = obj
            while len(self.cache) > self.max_items:
                self.cache.popitem(last=False)
        return obj


_GROUP_BUTLER = []


def patch_of(ra, dec, params):
    """(tract, patch) of the deep coadd at a position, for grouping; None if unknown."""
    try:
        if not _GROUP_BUTLER:                       # one Butler for all queries
            _GROUP_BUTLER.append(CachingButler(params["BUTLER_REPO"],
                                               collections=params["BUTLER_COLLECTION"]))
        b = _GROUP_BUTLER[0]
        refs = b.query_datasets(params["LSST_COADD"],
                                where=f"patch.region OVERLAPS POINT({ra}, {dec})", explain=False)
        if refs:
            return (int(refs[0].dataId["tract"]), int(refs[0].dataId["patch"]))
    except Exception:
        pass
    return None


def compress_fits(src, dst, quantize_level=16.0):
    """Rewrite float images as RICE-compressed tiles. Quantisation keeps 1/quantize_level of
    the local noise: the loss is far below the noise."""
    with fits.open(src) as h:
        out = [fits.PrimaryHDU(header=h[0].header if h[0].data is None else None)]
        for i, x in enumerate(h):
            if x.data is None:
                continue
            if x.data.ndim == 2 and x.data.dtype.kind == "f":
                name = x.name if i > 0 else "IMAGE"
                hdr = x.header.copy()
                for kw in ("SIMPLE", "EXTEND", "XTENSION", "PCOUNT", "GCOUNT", "EXTNAME"):
                    hdr.pop(kw, None)
                out.append(fits.CompImageHDU(np.asarray(x.data, np.float32), header=hdr, name=name,
                                             compression_type="RICE_1",
                                             quantize_level=quantize_level))
            else:
                out.append(x.copy())
        fits.HDUList(out).writeto(dst, overwrite=True)


def coerce(value):
    """Per-target override from the table: numbers, lists/dicts written as Python literals."""
    if isinstance(value, (np.integer, np.floating)):
        return value.item()
    if isinstance(value, str):
        v = value.strip()
        if v and v[0] in "[{(\"'":
            import ast
            return ast.literal_eval(v)
        try:
            return float(v) if any(c in v for c in ".eE") else int(v)
        except ValueError:
            return v
    return value


# ----------------------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("targets", help="CSV/ECSV table with columns name, ra, dec")
    ap.add_argument("--notebook", default="LSST_JWST_HST_psf_matched_photometry.ipynb")
    ap.add_argument("--config", help="Python file with parameter assignments for all targets")
    ap.add_argument("--out", default=os.path.expanduser("~/lsst_jwst_phot_results"),
                    help="results kept here (home directory)")
    ap.add_argument("--scratch", default=os.path.join("/deleted-sundays", os.environ.get("USER", "user"),
                                                      "lsst_jwst_phot"),
                    help="temporary files (no quota on the RSP; cleared on Sundays)")
    ap.add_argument("--figures", choices=["qa", "all", "none"], default="qa",
                    help="qa: segmentation and SED plots (default); all: every notebook figure")
    ap.add_argument("--no-cubes", action="store_true",
                    help="do not keep the PSF-matched images and the detection stack")
    ap.add_argument("--keep-scratch", action="store_true", help="do not delete intermediate files")
    ap.add_argument("--dja-pause", type=float, default=1.0, help="pause before each DJA request [s]")
    ap.add_argument("--lsst-cache", type=int, default=7, help="deep coadds kept in memory")
    ap.add_argument("--no-sort", action="store_true", help="do not group the targets by LSST patch")
    ap.add_argument("--redo", action="store_true", help="re-measure finished galaxies")
    ap.add_argument("--limit", type=int, help="only the first N targets (for a test run)")
    args = ap.parse_args()

    workdir = os.path.dirname(os.path.abspath(args.notebook))
    os.chdir(workdir)                          # PSF_DIR and dja_cutouts.py are relative to it
    sys.path.insert(0, workdir)
    import dja_cutouts
    dja_cutouts.REQUEST_PAUSE_S = args.dja_pause
    CachingButler.max_items = args.lsst_cache

    cells = load_cells(args.notebook)
    config_src = open(args.config).read() if args.config else ""
    targets = Table.read(args.targets)
    cols = {c.lower(): c for c in targets.colnames}
    for need in ("name", "ra", "dec"):
        if need not in cols:
            raise SystemExit(f"targets table needs a '{need}' column (has {targets.colnames})")
    if args.limit:
        targets = targets[:args.limit]
    # unique, file-safe names (two targets with the same name would overwrite each other)
    names, seen = [], {}
    for t in targets:
        n = safe_name(t[cols["name"]])
        seen[n] = seen.get(n, 0) + 1
        if seen[n] > 1:
            print(f"[warning] duplicate target name '{n}': using '{n}_{seen[n]}'")
            n = f"{n}_{seen[n]}"
        names.append(n)
    os.makedirs(args.out, exist_ok=True)
    os.makedirs(args.scratch, exist_ok=True)

    # base parameters (notebook defaults + config), for the patch grouping
    base = {}
    exec(cells["params"], base)
    exec(config_src, base)
    order = list(range(len(targets)))
    if not args.no_sort:
        print("Grouping targets by LSST patch ...")
        keys = [patch_of(float(t[cols["ra"]]), float(t[cols["dec"]]), base) for t in targets]
        order.sort(key=lambda i: (keys[i] is None, keys[i] or (0, 0)))

    tags = [t for t in NOTEBOOK_ORDER if t in CORE_CELLS + QA_CELLS[args.figures] and t in cells]
    override_cols = [c for c in targets.colnames if c.lower() not in ("name", "ra", "dec")]
    failed, n_done, n_skip, t_start = [], 0, 0, time.time()

    for count, i in enumerate(order, 1):
        t = targets[i]
        name = names[i]
        ra, dec = float(t[cols["ra"]]), float(t[cols["dec"]])
        keep = os.path.join(args.out, name)
        result = os.path.join(keep, f"{name}_photometry.ecsv")
        if os.path.exists(result) and not args.redo:
            n_skip += 1
            continue
        tmp = os.path.join(args.scratch, name)
        os.makedirs(keep, exist_ok=True)
        log_path = os.path.join(keep, f"{name}_log.txt")
        t0 = time.time()

        ns = {"__name__": "__batch__", "display": print}
        status = "ok"
        with open(log_path, "w") as log, contextlib.redirect_stdout(log), contextlib.redirect_stderr(log):
            try:
                exec(cells["params"], ns)
                exec(config_src, ns)
                ns.update(TARGET_NAME=name, RA_DEG=ra, DEC_DEG=dec, OUTPUT_DIR=tmp)
                for c in override_cols:
                    if not np.ma.is_masked(t[c]):
                        ns[c] = coerce(t[c])
                ns["Butler"] = CachingButler
                plt.show = lambda *a, **k: plt.close("all")
                for tag in tags:
                    print(f"\n######## {tag}")
                    exec(cells[tag], ns)
            except Exception as err:
                status = f"{type(err).__name__}: {err}".splitlines()[0][:300]
                traceback.print_exc()
            finally:
                plt.close("all")

        if status == "ok":
            pref = os.path.join(tmp, name)
            shutil.copy(f"{pref}_photometry.ecsv", result)
            for png in sorted(f for f in os.listdir(tmp) if f.endswith(".png")):
                if args.figures == "qa" and not png.endswith(("_segmentation.png", "_sed.png")):
                    continue                                   # qa: segmentation + SED only
                shutil.copy(os.path.join(tmp, png), keep)
            if not args.no_cubes:
                for kind in ("psfmatched", "detection_stack"):
                    src = f"{pref}_{kind}.fits"
                    if os.path.exists(src):
                        compress_fits(src, os.path.join(keep, f"{name}_{kind}.fits.fz"))
            if not args.keep_scratch:
                shutil.rmtree(tmp, ignore_errors=True)
            n_done += 1
            phot = Table.read(result)
            nflag = int(np.sum(phot["flags"] != "")) if "flags" in phot.colnames else 0
            note = f"{len(set(phot['band']))} bands, {nflag} flagged rows"
        else:
            failed.append((name, ra, dec, status))
            note = status
        print(f"[{count}/{len(order)}] {name:20s} {'OK  ' if status == 'ok' else 'FAIL'} "
              f"{time.time() - t0:6.0f} s  {note}", flush=True)
        del ns
        gc.collect()

    # ---- combined table and failures ----
    tabs = []
    for d in sorted(os.listdir(args.out)):
        f = os.path.join(args.out, d, f"{d}_photometry.ecsv")
        if os.path.exists(f):
            tb = Table.read(f)
            meta = tb.meta
            tb.add_column(d, name="name", index=0)
            tb.add_column(meta.get("ra", np.nan), name="ra", index=1)
            tb.add_column(meta.get("dec", np.nan), name="dec", index=2)
            tb.meta = {}
            tabs.append(tb)
    if tabs:
        allt = vstack(tabs, metadata_conflicts="silent")
        allt.write(os.path.join(args.out, "all_photometry.ecsv"), overwrite=True)
    with open(os.path.join(args.out, "failed.txt"), "w") as fh:
        for name, ra, dec, why in failed:
            fh.write(f"{name}\t{ra:.6f}\t{dec:.6f}\t{why}\n")
    hrs = (time.time() - t_start) / 3600
    print(f"\nDone in {hrs:.2f} h: {n_done} measured, {n_skip} already done, {len(failed)} failed "
          f"(see failed.txt and the <name>_log.txt files). Combined table: "
          f"{os.path.join(args.out, 'all_photometry.ecsv')} ({len(tabs)} galaxies)")


if __name__ == "__main__":
    main()
