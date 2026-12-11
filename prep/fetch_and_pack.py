import argparse
import csv
import io
import os
import struct
import sys
import time
import warnings
from collections import Counter
import numpy as np
import requests
from astropy.wcs import FITSFixedWarning

warnings.filterwarnings("ignore", category=FITSFixedWarning)

def _download_frame(session, row, ra_deg, dec_deg, prefer_static=False):
    ff = row["filefracday"].strip()
    year, mmdd, frac = ff[0:4], ff[4:8], ff[8:]
    field = f"{int(row['field']):06d}"
    fcode = row["filtercode"].strip()
    ccdid = f"{int(row['ccdid']):02d}"
    itype = row["imgtypecode"].strip()
    qid = int(row["qid"])

    base_url = (
        f"https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/"
        f"{year}/{mmdd}/{frac}/"
        f"ztf_{ff}_{field}_{fcode}_c{ccdid}_{itype}_q{qid}_sciimg.fits"
    )
    cutout_url = f"{base_url}?center={ra_deg},{dec_deg}&size=0.30&gzip=false"

    attempts = (
        [(base_url, "static", 110)]
        if prefer_static
        else [(cutout_url, "cutout", 50), (base_url, "static", 110)]
    )

    last_err = "unknown"
    for i, (url, mode, total_to) in enumerate(attempts):
        t_req = time.monotonic()
        try:
            with session.get(url, timeout=(15, 25), stream=True) as r:
                if r.status_code == 200:
                    chunks = []
                    timed_out = False
                    for chunk in r.iter_content(chunk_size=65536):
                        if time.monotonic() - t_req > total_to:
                            last_err = "TotalTimeout"
                            timed_out = True
                            break
                        if chunk:
                            chunks.append(chunk)
                    if not timed_out:
                        data = b"".join(chunks)
                        if len(data) > 2880:
                            return (data, mode, None)
                        last_err = "EmptyBody"
                        continue
                else:
                    last_err = f"HTTP_{r.status_code}"
                    if r.status_code in (429, 500, 502, 503, 504):
                        time.sleep(2 * (i + 1))
                        continue
                    return (None, mode, last_err)
        except requests.exceptions.Timeout:
            last_err = "Timeout"
            time.sleep(2 * (i + 1))
        except Exception as e:
            last_err = type(e).__name__
            time.sleep(2 * (i + 1))

    return (None, "fail", last_err)

def fetch_live_ztf(ra_deg, dec_deg, cutout_size=1024, max_frames=80, out_prefix="data/tile"):
    from astropy.wcs import WCS
    from astropy.time import Time
    from astropy.coordinates import get_body_barycentric, SkyCoord
    from astropy.nddata import Cutout2D
    from astropy.io import fits
    import astropy.units as u
    from astroquery.gaia import Gaia

    tag = f"{ra_deg:.2f}_{dec_deg:.2f}".replace(".", "p").replace("-", "m")
    out_file = f"{out_prefix}_{tag}.bin"
    gaia_file = f"{out_prefix}_{tag}_gaia.bin"

    if os.path.exists(out_file):
        print(f"[Skip] {out_file} bestaat al.", flush=True)
        return 0

    size_arcmin = (cutout_size * 1.01) / 60.0
    print(f"\n[Prep] Tegel RA={ra_deg:.2f}, Dec={dec_deg:.2f} | Gaia DR4 masker ophalen...", flush=True)
    coord = SkyCoord(ra=ra_deg * u.deg, dec=dec_deg * u.deg)
    radius_deg = (size_arcmin / 60.0) * 0.80

    Gaia.ROW_LIMIT = 25000
    gaia_tbl = None
    for table_name in ("gaiadr4.gaia_source", "gaiadr3.gaia_source"):
        try:
            query = f"""
            SELECT ra, dec, phot_g_mean_mag
            FROM {table_name}
            WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra_deg}, {dec_deg}, {radius_deg}))
            AND phot_g_mean_mag < 21.5
            """
            gaia_tbl = Gaia.launch_job(query).get_results()
            print(f"[Prep] {len(gaia_tbl)} sterren gevonden in {table_name}.", flush=True)
            break
        except Exception as e:
            print(f"[Waarschuwing] {table_name} fout: {e}", flush=True)

    if gaia_tbl is None:
        return 2

    os.makedirs(os.path.dirname(out_file) or "data", exist_ok=True)
    with open(gaia_file, "wb") as gf:
        gf.write(struct.pack("<i", len(gaia_tbl)))
        gf.write(np.radians(np.array(gaia_tbl["ra"], dtype=np.float64)).tobytes())
        gf.write(np.radians(np.array(gaia_tbl["dec"], dtype=np.float64)).tobytes())

    print("[Prep] Zoeken naar ZTF r-band opnames via IRSA IBE API...", flush=True)
    session = requests.Session()
    ibe_url = f"https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci?POS={ra_deg},{dec_deg}&ct=csv"
    try:
        resp = session.get(ibe_url, timeout=(15, 60))
        resp.raise_for_status()
    except Exception as e:
        print(f"[Netwerkfout] IRSA zoeklijst mislukt: {e}", flush=True)
        if os.path.exists(gaia_file):
            os.remove(gaia_file)
        return 2

    rows = list(csv.DictReader(io.StringIO(resp.text)))
    sci_rows = [r for r in rows if r.get("imgtypecode", "").strip() == "o" and r.get("filtercode", "").strip() == "zr"]
    if len(sci_rows) < 20:
        sci_rows = [r for r in rows if r.get("imgtypecode", "").strip() == "o"]

    sci_rows.sort(key=lambda r: float(r["obsjd"]))
    if len(sci_rows) > max_frames:
        idx = np.linspace(0, len(sci_rows) - 1, max_frames, dtype=int)
        sci_rows = [sci_rows[i] for i in idx]

    print(f"[Prep] {len(sci_rows)} ZTF-frames ophalen (van {len(rows)} in archief)...", flush=True)
    if len(sci_rows) < 20:
        print(f"[Info] Te weinig ZTF-opnames ({len(sci_rows)}) in archief voor dit veld; overgeslagen.", flush=True)
        if os.path.exists(gaia_file):
            os.remove(gaia_file)
        return 0

    gaia_coords = SkyCoord(ra=gaia_tbl["ra"], dec=gaia_tbl["dec"], unit=u.deg)
    gaia_mags = np.array(gaia_tbl["phot_g_mean_mag"], dtype=np.float32)
    results = []
    errors = Counter()
    static_hits = 0
    cutout_streak_fail = 0
    prefer_static = False

    for done, row in enumerate(sci_rows, start=1):
        t_start = time.monotonic()
        content, mode, err = _download_frame(session, row, ra_deg, dec_deg, prefer_static=False)
        if mode == "static" and err is None:
            static_hits += 1

        if err is not None:
            errors[err] += 1
        else:
            try:
                with fits.open(io.BytesIO(content)) as hdul:
                    hdu = hdul[1] if (len(hdul) > 1 and hdul[0].data is None) else hdul[0]
                    hdr = hdu.header
                    wcs = WCS(hdr)
                    cut = Cutout2D(hdu.data, coord, (cutout_size, cutout_size), wcs=wcs, mode="partial", fill_value=np.nan)
                    arr = cut.data.astype(np.float32)

                    med = np.nanmedian(arr)
                    rms = 1.4826 * np.nanmedian(np.abs(arr - med))
                    if not np.isfinite(rms) or rms <= 0:
                        errors["BadRMS"] += 1
                    else:
                        arr -= med
                        px, py = cut.wcs.world_to_pixel(gaia_coords)
                        valid_mask = np.isfinite(px) & np.isfinite(py)
                        for x, y, mag in zip(px[valid_mask], py[valid_mask], gaia_mags[valid_mask]):
                            ix, iy = int(round(x)), int(round(y))
                            r_mask = 14 if mag < 10.0 else (10 if mag < 13.0 else (6 if mag < 16.0 else 3))
                            if r_mask <= ix < cutout_size - r_mask and r_mask <= iy < cutout_size - r_mask:
                                arr[iy-r_mask:iy+r_mask+1, ix-r_mask:ix+r_mask+1] = np.nan

                        mjd = float(hdr["OBSMJD"]) if "OBSMJD" in hdr else (float(row["obsjd"]) - 2400000.5)
                        t = Time(mjd, format="mjd")
                        earth = get_body_barycentric("earth", t)
                        ex, ey, ez = earth.x.to_value(u.au), earth.y.to_value(u.au), earth.z.to_value(u.au)
                        magzp = float(hdr.get("MAGZP", row.get("magzp") or 26.0))
                        results.append((mjd, (mjd, ex, ey, ez, magzp, float(rms)), arr))
            except Exception as e:
                errors[f"Parse_{type(e).__name__}"] += 1

        dt = time.monotonic() - t_start
        print(f"  -> Frame {done}/{len(sci_rows)} ({dt:.1f}s, {mode}) | OK: {len(results)} | Static: {static_hits} | Err: {dict(errors)}", flush=True)

        time.sleep(0.35)

    results.sort(key=lambda x: x[0])
    n_frames = len(results)
    if n_frames < 20:
        print(f"[Netwerkfout] Slechts {n_frames} bruikbare frames ({dict(errors)}); later opnieuw proberen.", flush=True)
        if os.path.exists(gaia_file):
            os.remove(gaia_file)
        return 2

    tmp_file = out_file + ".tmp"
    with open(tmp_file, "wb") as f:
        f.write(struct.pack("<IIII ddd", 0x50394854, n_frames, cutout_size, cutout_size, ra_deg, dec_deg, 1.01))
        for _, meta, _ in results:
            f.write(struct.pack("<d 3d d d", *meta))
        for _, _, arr in results:
            f.write(arr.tobytes())

    os.replace(tmp_file, out_file)
    print(f"[Prep] Opgeslagen: {out_file} ({n_frames} frames, {os.path.getsize(out_file)/1e6:.1f} MB)", flush=True)
    return 0

def _load_tag_set(path):
    if not os.path.exists(path):
        return set()
    with open(path, "r") as f:
        return {line.strip() for line in f if line.strip()}


def fetch_quadrant(ra_q, dec_q, cutout_size=1024, max_frames=60, out_prefix="data/tile"):
    from astropy.wcs import WCS
    from astropy.time import Time
    from astropy.coordinates import get_body_barycentric, SkyCoord
    from astropy.nddata import Cutout2D
    from astropy.io import fits
    import astropy.units as u
    from astroquery.gaia import Gaia

    completed = _load_tag_set("data/completed_tiles.txt")
    skipped = _load_tag_set("data/skipped_tiles.txt")

    subtiles = []
    for dy in (-1, 0, 1):
        for dx in (-1, 0, 1):
            ra_t = round(ra_q + dx * 0.25, 4)
            dec_t = round(dec_q + dy * 0.25, 4)
            tag = f"{ra_t:.2f}_{dec_t:.2f}".replace(".", "p").replace("-", "m")
            out_file = f"{out_prefix}_{tag}.bin"
            gaia_file = f"{out_prefix}_{tag}_gaia.bin"
            if tag in completed or tag in skipped or os.path.exists(out_file):
                continue
            subtiles.append({
                "ra": ra_t,
                "dec": dec_t,
                "tag": tag,
                "out_file": out_file,
                "gaia_file": gaia_file,
                "coord": SkyCoord(ra=ra_t * u.deg, dec=dec_t * u.deg),
                "results": [],
            })

    if not subtiles:
        print(f"[Skip] Quadrant RA={ra_q:.2f}, Dec={dec_q:.2f}: alle 9 tegels al klaar.", flush=True)
        return 0

    print(f"\n[Prep] Quadrant RA={ra_q:.2f}, Dec={dec_q:.2f} ({len(subtiles)}/9 tegels nodig) | Gaia DR4 ophalen...", flush=True)
    Gaia.ROW_LIMIT = 50000
    gaia_tbl = None
    for table_name in ("gaiadr4.gaia_source", "gaiadr3.gaia_source"):
        try:
            query = f"""
            SELECT ra, dec, phot_g_mean_mag
            FROM {table_name}
            WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra_q}, {dec_q}, 0.65))
            AND phot_g_mean_mag < 21.5
            """
            gaia_tbl = Gaia.launch_job(query).get_results()
            print(f"[Prep] {len(gaia_tbl)} sterren gevonden in {table_name} voor dit quadrant.", flush=True)
            break
        except Exception as e:
            print(f"[Waarschuwing] {table_name} fout: {e}", flush=True)

    if gaia_tbl is None:
        return 2

    gaia_ra_deg = np.array(gaia_tbl["ra"], dtype=np.float64)
    gaia_dec_deg = np.array(gaia_tbl["dec"], dtype=np.float64)
    gaia_coords = SkyCoord(ra=gaia_ra_deg * u.deg, dec=gaia_dec_deg * u.deg)

    print("[Prep] Zoeken naar ZTF r-band quadranten via IRSA IBE API...", flush=True)
    session = requests.Session()
    ibe_url = f"https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci?POS={ra_q},{dec_q}&ct=csv"
    try:
        resp = session.get(ibe_url, timeout=(15, 60))
        resp.raise_for_status()
    except Exception as e:
        print(f"[Netwerkfout] IRSA zoeklijst mislukt: {e}", flush=True)
        return 2

    rows = list(csv.DictReader(io.StringIO(resp.text)))
    sci_rows = [r for r in rows if r.get("imgtypecode", "").strip() == "o" and r.get("filtercode", "").strip() == "zr"]
    if len(sci_rows) < 20:
        sci_rows = [r for r in rows if r.get("imgtypecode", "").strip() == "o"]

    sci_rows.sort(key=lambda r: float(r["obsjd"]))
    if len(sci_rows) > max_frames:
        idx = np.linspace(0, len(sci_rows) - 1, max_frames, dtype=int)
        sci_rows = [sci_rows[i] for i in idx]

    print(f"[Prep] {len(sci_rows)} volledige ZTF-quadranten ophalen (voor {len(subtiles)} tegels tegelijk)...", flush=True)
    if len(sci_rows) < 20:
        print(f"[Info] Te weinig ZTF-opnames ({len(sci_rows)}) voor quadrant RA={ra_q:.2f}, Dec={dec_q:.2f}.", flush=True)
        return 0

    errors = Counter()
    ok_frames = 0
    min_finite = int(0.35 * cutout_size * cutout_size)

    for done, row in enumerate(sci_rows, start=1):
        t_start = time.monotonic()
        content, mode, err = _download_frame(session, row, ra_q, dec_q, prefer_static=True)
        if err is not None:
            errors[err] += 1
        else:
            try:
                with fits.open(io.BytesIO(content)) as hdul:
                    hdu = hdul[1] if (len(hdul) > 1 and hdul[0].data is None) else hdul[0]
                    hdr = hdu.header
                    wcs = WCS(hdr)
                    mjd = float(hdr["OBSMJD"]) if "OBSMJD" in hdr else (float(row["obsjd"]) - 2400000.5)
                    t = Time(mjd, format="mjd")
                    earth = get_body_barycentric("earth", t)
                    ex, ey, ez = earth.x.to_value(u.au), earth.y.to_value(u.au), earth.z.to_value(u.au)
                    magzp = float(hdr.get("MAGZP", row.get("magzp") or 26.0))

                    frame_used = False
                    for st in subtiles:
                        try:
                            cut = Cutout2D(hdu.data, st["coord"], (cutout_size, cutout_size), wcs=wcs, mode="partial", fill_value=np.nan)
                            arr = cut.data.astype(np.float32)
                            if int(np.isfinite(arr).sum()) < min_finite:
                                continue
                            med = np.nanmedian(arr)
                            rms = 1.4826 * np.nanmedian(np.abs(arr - med))
                            if not np.isfinite(rms) or rms <= 0:
                                continue
                            arr -= med
                            px, py = cut.wcs.world_to_pixel(gaia_coords)
                            valid_mask = np.isfinite(px) & np.isfinite(py)
                            for x, y in zip(px[valid_mask], py[valid_mask]):
                                ix, iy = int(round(x)), int(round(y))
                                if 3 <= ix < cutout_size - 3 and 3 <= iy < cutout_size - 3:
                                    arr[iy-3:iy+4, ix-3:ix+4] = np.nan
                            st["results"].append((mjd, (mjd, ex, ey, ez, magzp, float(rms)), arr))
                            frame_used = True
                        except Exception:
                            continue
                    if frame_used:
                        ok_frames += 1
            except Exception as e:
                errors[f"Parse_{type(e).__name__}"] += 1

        dt = time.monotonic() - t_start
        print(f"  -> Quadrant {done}/{len(sci_rows)} ({dt:.1f}s) | OK: {ok_frames} | Err: {dict(errors)}", flush=True)
        time.sleep(0.2)

    if ok_frames < 20 and sum(errors.values()) > len(sci_rows) // 2:
        print(f"[Netwerkfout] Te veel downloadfouten ({dict(errors)}); quadrant later opnieuw proberen.", flush=True)
        return 2

    os.makedirs(os.path.dirname(out_prefix) or "data", exist_ok=True)
    saved = 0
    for st in subtiles:
        res = st["results"]
        res.sort(key=lambda x: x[0])
        n_frames = len(res)
        if n_frames < 20:
            print(f"[Info] Tegel {st['tag']}: slechts {n_frames} frames, overgeslagen.", flush=True)
            with open("data/skipped_tiles.txt", "a") as sf:
                sf.write(st["tag"] + "\n")
            continue

        with open(st["gaia_file"], "wb") as gf:
            gf.write(struct.pack("<i", len(gaia_ra_deg)))
            gf.write(np.radians(gaia_ra_deg).tobytes())
            gf.write(np.radians(gaia_dec_deg).tobytes())

        tmp_file = st["out_file"] + ".tmp"
        with open(tmp_file, "wb") as f:
            f.write(struct.pack("<IIII ddd", 0x50394854, n_frames, cutout_size, cutout_size, st["ra"], st["dec"], 1.01))
            for _, meta, _ in res:
                f.write(struct.pack("<d 3d d d", *meta))
            for _, _, arr in res:
                f.write(arr.tobytes())
        os.replace(tmp_file, st["out_file"])
        saved += 1
        print(f"[Prep] Opgeslagen: {st['out_file']} ({n_frames} frames, {os.path.getsize(st['out_file'])/1e6:.1f} MB)", flush=True)

    print(f"[Prep] Quadrant RA={ra_q:.2f}, Dec={dec_q:.2f} klaar: {saved}/{len(subtiles)} tegels opgeslagen.", flush=True)
    return 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--ra-start", "--ra", dest="ra_start", type=float, default=75.0)
    parser.add_argument("--dec-start", "--dec", dest="dec_start", type=float, default=12.0)
    parser.add_argument("--nx", type=int, default=1)
    parser.add_argument("--ny", type=int, default=1)
    parser.add_argument("--quadrant", action="store_true", help="Haal 1 static quadrant op en snijd lokaal 9 tegels")
    parser.add_argument("--max-frames", type=int, default=60)
    args = parser.parse_args()

    if args.quadrant:
        sys.exit(fetch_quadrant(args.ra_start, args.dec_start, max_frames=args.max_frames))

    step_deg = 0.25
    exit_code = 0
    for iy in range(args.ny):
        for ix in range(args.nx):
            ra = args.ra_start + ix * step_deg
            dec = args.dec_start + iy * step_deg
            rc = fetch_live_ztf(ra, dec, max_frames=args.max_frames)
            if rc != 0:
                exit_code = rc
    sys.exit(exit_code)
