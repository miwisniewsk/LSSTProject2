"""
Download multi-band JWST and HST image cutouts from the DAWN JWST Archive (DJA).

Uses the public DJA API at https://grizli-cutout.herokuapp.com/
(documentation: https://dawn-cph.github.io/dja/general/api_summary/)

    exposures?ra=..&dec=..        -> which filters (JWST and HST) cover the position
    thumb?coords=..&filters=..&output=fits_weight -> FITS cutout (science + inverse variance)

Example
-------
>>> from dja_cutouts import get_dja_cutouts
>>> hdul = get_dja_cutouts(34.4048289, -5.22487, size_arcsec=8.0,   # 8" x 8" cutout
...                        bands="all", output_path="cutouts/target_dja.fits")
>>> hdul.info()
"""

import os
import re
import time
from io import BytesIO

import numpy as np
import requests
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS
from astropy.wcs.utils import proj_plane_pixel_scales

DJA_API = "https://grizli-cutout.herokuapp.com"
JWST_INSTRUMENTS = ("NIRCAM", "NIRISS", "MIRI", "NIRSPEC")
HST_INSTRUMENTS = ("ACS", "WFC3", "WFPC2", "NICMOS")
# Grism / prism elements (dispersed data, not imaging): G141, G102, G800L, GRISMR, GR150C, ...
_GRISM_RE = re.compile(r"(^|-)(g\d|grism|gr\d|prism)")
# The DJA `thumb` endpoint treats `size` as a half-width: size=4 returns an 8"x8" cutout.
DJA_SIZE_IS_HALF_WIDTH = True


# --------------------------------------------------------------------------
# Helpers
# --------------------------------------------------------------------------
# Retries for transient server problems, with increasing waits [s]. The DJA tools run on
# Heroku: a 503 means the app did not answer (restarting, busy, or a request over Heroku's
# 30 s limit). ~4 minutes in total before giving up.
RETRY_WAITS = (10, 20, 40, 60, 60, 60)
REQUEST_PAUSE_S = 0.0        # pause before every request (be gentle in large batches)


def _get(url, params, timeout, retries=None, verbose=True):
    """GET with retries for transient problems only (time-outs, connection errors,
    502/503/504). Other HTTP errors, such as the 500 returned for a filter the server
    cannot cut out, fail at once."""
    waits = RETRY_WAITS if retries is None else RETRY_WAITS[:retries]
    last_err = None
    for attempt in range(len(waits) + 1):
        if REQUEST_PAUSE_S > 0:
            time.sleep(REQUEST_PAUSE_S)
        try:
            r = requests.get(url, params=params, timeout=timeout)
        except (requests.ConnectionError, requests.Timeout) as err:
            last_err = err
            wait_hint = None
        else:
            if r.status_code in (502, 503, 504):
                last_err = requests.HTTPError(f"{r.status_code} (server unavailable) for {r.url}")
                wait_hint = r.headers.get("Retry-After")
            else:
                r.raise_for_status()
                return r
        if attempt == len(waits):
            break
        wait = waits[attempt]
        if wait_hint and str(wait_hint).isdigit():
            wait = max(wait, int(wait_hint))
        if verbose:
            print(f"  [retry {attempt + 1}/{len(waits)} in {wait} s] {last_err}")
        time.sleep(wait)
    raise RuntimeError(f"DJA request failed after {len(waits)} retries (the DJA server is "
                       f"probably down or overloaded; try again later): {url} {params}\n{last_err}")


def _telescope(instrument):
    inst = str(instrument).upper()
    if inst.startswith(JWST_INSTRUMENTS):
        return "JWST"
    if inst.startswith(HST_INSTRUMENTS):
        return "HST"
    return "UNKNOWN"


def _pivot_um(filt, telescope):
    """
    Approximate central wavelength [micron] from the filter name.
    JWST names are in units of 0.01 um (F090W = 0.90 um, F560W = 5.6 um).
    HST: WFC3/IR names (< 200) are in 0.01 um (F160W = 1.60 um);
    ACS and WFC3/UVIS names are in nm (F814W = 0.814 um).
    """
    m = re.match(r"f(\d+)", filt.lower())
    if not m:
        return np.nan
    n = int(m.group(1))
    if telescope == "HST" and n >= 200:
        return n / 1000.0
    return n / 100.0


def _norm_telescopes(telescopes):
    if isinstance(telescopes, str):
        telescopes = [telescopes]
    t = {x.upper() for x in telescopes}
    bad = t - {"JWST", "HST"}
    if bad:
        raise ValueError(f"telescopes must be 'JWST' and/or 'HST', got {sorted(bad)}")
    return t


def list_available_filters(ra, dec, telescopes=("JWST", "HST"), timeout=180, verbose=True):
    """
    Return a Table of filters with DJA exposures whose footprint contains (ra, dec),
    sorted by wavelength: columns filter, telescope, instrument, lambda_um, n_exp, exptime_s.
    """
    telescopes = _norm_telescopes(telescopes)
    empty = Table(names=("filter", "telescope", "instrument", "lambda_um", "n_exp", "exptime_s"),
                  dtype=(str, str, str, float, int, float))
    r = _get(f"{DJA_API}/exposures", {"ra": ra, "dec": dec, "output": "csv"},
             timeout, verbose=verbose)
    text = r.text.strip()
    if not text or "\n" not in text:
        return empty

    exp = Table.read(text, format="ascii.csv")
    rows = {}
    for e in exp:
        tel = _telescope(e["instrume"])
        if tel not in telescopes:
            continue
        filt = str(e["filter"]).lower()
        if _GRISM_RE.search(filt):
            continue          # spectroscopic element, no direct image
        d = rows.setdefault(filt, {"telescope": tel, "instrument": set(),
                                   "n_exp": 0, "exptime_s": 0.0})
        d["instrument"].add(str(e["instrume"]).upper())
        d["n_exp"] += 1
        try:
            d["exptime_s"] += float(e["exptime"])
        except (ValueError, TypeError):
            pass

    if not rows:
        return empty
    for f, d in rows.items():
        d["lambda_um"] = _pivot_um(f, d["telescope"])
    names = sorted(rows, key=lambda f: rows[f]["lambda_um"])
    return Table({"filter": names,
                  "telescope": [rows[f]["telescope"] for f in names],
                  "instrument": ["/".join(sorted(rows[f]["instrument"])) for f in names],
                  "lambda_um": [rows[f]["lambda_um"] for f in names],
                  "n_exp": [rows[f]["n_exp"] for f in names],
                  "exptime_s": [rows[f]["exptime_s"] for f in names]})


def _resolve_bands(bands, available):
    """Map user band names onto DJA filter names.
    `available` is the Table from list_available_filters.
    Accepts "all", "jwst", "hst", or filter names such as 'F444W', 'f444w-clear', 'F814W'."""
    names = list(available["filter"])
    if isinstance(bands, str) and bands.lower() == "all":
        return names, []
    if isinstance(bands, str) and bands.lower() in ("jwst", "hst"):
        sel = available["telescope"] == bands.upper()
        return list(available["filter"][sel]), []
    available = names
    if isinstance(bands, str):
        bands = [b.strip() for b in bands.split(",")]
    found, missing = [], []
    for b in bands:
        b = b.lower()
        match = [f for f in available if f == b or f.split("-")[0] == b]
        if match:
            found.extend(m for m in match if m not in found)
        else:
            missing.append(b)
    return found, missing


def _parse_cutout(content, filt, telescope="", instrument=""):
    """Return (sci_hdu, wht_hdu or None) from the FITS bytes returned by thumb."""
    if not content[:6] == b"SIMPLE":
        raise ValueError("response is not a FITS file (no coverage or server error)")
    hdul = fits.open(BytesIO(content))
    images = [h for h in hdul if h.data is not None and np.ndim(h.data) == 2]
    if not images:
        raise ValueError("FITS file contains no 2D image")

    # DJA names both extensions after the filter (EXTNAME = 'F444W-CLEAR') and marks them
    # in EXTVER: 'SCI' / 'WHT'. Check the name and the version keyword.
    def _tag(h):
        return " ".join(str(v).upper() for v in (h.name, h.header.get("EXTVER", ""),
                                                 h.header.get("EXTTYPE", "")))

    wht = next((h for h in images if "WHT" in _tag(h) or "WEIGHT" in _tag(h)), None)
    sci = next((h for h in images if h is not wht and "SCI" in _tag(h)), None)
    if sci is None:
        sci = next((h for h in images if h is not wht), None)
    if sci is None:
        raise ValueError("no science image found")

    tag = filt.upper()
    for h in (sci, wht):                     # non-integer EXTVER values would confuse lookups
        if h is not None:
            h.header.pop("EXTVER", None)
    sci_hdu = fits.ImageHDU(np.asarray(sci.data, dtype=np.float32), header=sci.header, name=f"SCI_{tag}")
    sci_hdu.header["FILTER"] = (tag, "DJA filter name")
    sci_hdu.header["TELESCOP"] = (telescope, "Telescope")
    sci_hdu.header["INSTRUME"] = (instrument, "Instrument(s) contributing")
    wht_hdu = None
    if wht is not None:
        wht_hdu = fits.ImageHDU(np.asarray(wht.data, dtype=np.float32), header=wht.header, name=f"WHT_{tag}")
        wht_hdu.header["FILTER"] = (tag, "DJA filter name")
        wht_hdu.header["TELESCOP"] = (telescope, "Telescope")
        wht_hdu.header["COMMENT"] = "Inverse variance weight (1 / sigma^2)"
    return sci_hdu, wht_hdu


def _has_data(hdu):
    d = hdu.data
    good = np.isfinite(d) & (d != 0)
    return good.mean() if d.size else 0.0


# --------------------------------------------------------------------------
# Main function
# --------------------------------------------------------------------------
def get_dja_cutouts(ra, dec, size_arcsec, bands="all", output_path="dja_cutout.fits",
                    with_weight=True, telescopes=("JWST", "HST"), min_valid_fraction=0.05,
                    extra_params=None, timeout=180, overwrite=True, verbose=True):
    """
    Download DJA cutouts at (ra, dec) and save them as one multi-extension FITS file.

    Parameters
    ----------
    ra, dec : float
        Position in decimal degrees (ICRS).
    size_arcsec : float
        Full side length of the (square) cutout [arcsec].
    bands : "all", "jwst", "hst", str or list of str
        "all"  = every filter (of the selected telescopes) covering the position,
        "jwst" / "hst" = all filters of one telescope, or filter names such as
        "F444W", "f150w-clear", ["F814W", "F160W", "F444W"], "F606W,F200W".
    output_path : str
        Output FITS path. Directories are created if needed.
    with_weight : bool
        Also download the inverse-variance (WHT) image for each band.
    telescopes : tuple of "JWST", "HST"
        Telescopes to consider. Default: both.
    min_valid_fraction : float
        Cutouts with fewer valid (finite, non-zero) pixels are treated as not observed.
    extra_params : dict, optional
        Extra parameters passed unchanged to the DJA `thumb` endpoint.

    Returns
    -------
    astropy.io.fits.HDUList or None (if no band could be retrieved).

    Output file layout
    ------------------
    [0] PRIMARY          : RA, DEC, SIZE, BANDS, MISSING in the header
    [n] SCI_<FILTER>     : science cutout (header with WCS, TELESCOP, INSTRUME and
                           photometric keywords), ordered by wavelength
    [n+1] WHT_<FILTER>   : inverse variance (if with_weight)
    """
    if not (0 <= ra < 360 and -90 <= dec <= 90):
        raise ValueError("ra must be in [0, 360) and dec in [-90, 90] degrees")
    if size_arcsec <= 0:
        raise ValueError("size_arcsec must be positive")

    if verbose:
        print(f"DJA cutouts at RA={ra:.6f} Dec={dec:.6f}, size={size_arcsec}\"")

    # 1. Which filters cover the position?
    tel_set = _norm_telescopes(telescopes)
    tel_label = "/".join(sorted(tel_set))
    available = list_available_filters(ra, dec, telescopes=tel_set, timeout=timeout, verbose=verbose)
    if len(available) == 0:
        print("=" * 70)
        print(f"NOT OBSERVED: no DJA {tel_label} exposure covers this position.")
        print("=" * 70)
        return None
    if verbose:
        print("Filters with exposures covering the position:")
        available.pprint_all()

    wanted, missing = _resolve_bands(bands, available)
    info = {str(r["filter"]): (str(r["telescope"]), str(r["instrument"])) for r in available}
    if missing:
        print(f"NOT OBSERVED in: {', '.join(m.upper() for m in missing)}")
    if not wanted:
        print("None of the requested bands covers this position: nothing to download.")
        return None

    # Primary header, written together with every successful band so that an
    # interruption or a server error never loses the bands already downloaded
    primary = fits.PrimaryHDU()
    h = primary.header
    h["ORIGIN"] = ("DJA", "DAWN JWST Archive, grizli-cutout API")
    h["RA_TARG"] = (ra, "Target RA [deg]")
    h["DEC_TARG"] = (dec, "Target Dec [deg]")
    h["SIZE"] = (size_arcsec, "Requested cutout side length [arcsec]")
    out_dir = os.path.dirname(os.path.abspath(output_path))
    os.makedirs(out_dir, exist_ok=True)

    def _save(final=False):
        h["NBANDS"] = (len(got), "Number of bands retrieved")
        h["BANDS"] = ",".join(got)
        h["TELESCOP"] = ",".join(sorted({info[f.lower()][0] for f in got if f.lower() in info}))
        not_obs = [m.upper() for m in missing] + [f.upper() for f in failed]
        h["MISSING"] = ",".join(not_obs) if not_obs else "NONE"
        h["COMPLETE"] = (final, "False while the download is still running")
        hdul = fits.HDUList([primary] + hdus)
        hdul.writeto(output_path, overwrite=True)
        return hdul, not_obs

    if os.path.exists(output_path) and not overwrite:
        raise FileExistsError(f"{output_path} exists (overwrite=False)")

    # 2. Download each band
    size_param = size_arcsec / 2.0 if DJA_SIZE_IS_HALF_WIDTH else size_arcsec
    hdus, got, failed = [], [], {}
    for filt in wanted:
        filt = str(filt)
        params = {"coords": f"{ra},{dec}", "size": size_param, "filters": filt,
                  "output": "fits_weight" if with_weight else "fits"}
        if extra_params:
            params.update(extra_params)
        if verbose:
            print(f"  downloading {info.get(filt, ('?',))[0]:4s} {filt.upper():14s} ...", end=" ")
        try:
            r = _get(f"{DJA_API}/thumb", params, timeout, verbose=verbose)
            sci, wht = _parse_cutout(r.content, filt, *info.get(filt, ("", "")))
            frac = _has_data(sci)
            if frac < min_valid_fraction:
                raise ValueError(f"only {100 * frac:.1f}% valid pixels "
                                 "(not processed, proprietary, or at a gap/edge)")
        except Exception as err:
            failed[filt] = str(err)
            if verbose:
                print(f"FAILED: {err}")
            continue

        ny, nx = sci.data.shape
        pix = np.mean(proj_plane_pixel_scales(WCS(sci.header).celestial)) * 3600
        sci.header["PIXSCALE"] = (round(pix, 5), "arcsec/pixel")
        if verbose:
            print(f"ok  ({nx}x{ny} px, {pix:.3f}\"/px = {nx * pix:.1f}\"x{ny * pix:.1f}\", "
                  f"{100 * frac:.0f}% valid)")
        hdus.append(sci)
        if wht is not None:
            hdus.append(wht)
        got.append(filt.upper())
        _save(final=False)

    if not got:
        print("=" * 70)
        print("NOT OBSERVED: exposures exist, but no usable cutout could be retrieved.")
        for f, why in failed.items():
            print(f"  {f.upper()}: {why}")
        print("=" * 70)
        return None

    # 3. Final save
    hdul, not_obs = _save(final=True)

    if verbose:
        print(f"\nSaved {len(got)} band(s) to {output_path}: {', '.join(got)}")
        if not_obs:
            print(f"Not observed / not retrieved: {', '.join(not_obs)}")
        # Flux scale can differ between bands and telescopes: report it per band
        print("Flux-scale keywords per band (check before doing photometry):")
        for hdu in hdus:
            if not hdu.name.startswith("SCI_"):
                continue
            keys = [k for k in ("BUNIT", "PHOTFNU", "PHOTFLAM", "PHOTPLAM", "ZP", "ABZP")
                    if k in hdu.header]
            txt = ", ".join(f"{k}={hdu.header[k]}" for k in keys) if keys else "none found"
            print(f"  {hdu.header.get('TELESCOP', ''):4s} {hdu.name[4:]:14s} {txt}")
    return hdul


if __name__ == "__main__":
    get_dja_cutouts(34.4048289, -5.22487, size_arcsec=8.0, bands="all",
                    output_path="dja_test_cutout.fits")
