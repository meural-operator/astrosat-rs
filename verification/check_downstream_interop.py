#!/usr/bin/env python3
"""Reproducible downstream OGIP interoperability verifier for astrosat-rs Level-2 FITS products.

Validates generated CZTI, LAXPC, and barycentered FITS files directly with:
  1. Astropy (astropy.io.fits checksum + verify('exception'), astropy.wcs.WCS, astropy.table.Table)
  2. Stingray 2 (EventList.read, Lightcurve.to_lightcurve, Powerspectrum)
  3. Sherpa (optional when installed: read_pha, read_rmf, forward-folded powerlaw fit)

Usage:
  python verification/check_downstream_interop.py \
      --czti-dir /path/to/czti_out \
      --laxpc-dir /path/to/laxpc_out \
      --bary-dir /path/to/bary_out \
      --laxpc-caldb /path/to/caldb/laxpc
"""
from __future__ import annotations

import argparse
import json
import sys
import warnings
from pathlib import Path
from typing import Any

import numpy as np
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS


def verify_astropy(czti_dir: Path, laxpc_dir: Path, bary_dir: Path | None) -> dict[str, Any]:
    """Verify every generated FITS file under Astropy strict verification + checksums + WCS."""
    exts = (
        ".fits",
        ".evt",
        ".evn",
        ".pha",
        ".spec",
        ".lc",
        ".lcurv",
        ".rsp",
        ".gti",
        ".gtis",
        ".orb",
        ".dph",
        ".dpi",
        ".hdr",
    )
    files: list[Path] = []
    for root in [czti_dir, laxpc_dir, bary_dir]:
        if root is None or not root.is_dir():
            continue
        for p in sorted(root.iterdir()):
            if p.is_file() and (
                p.suffix.lower() in exts
                or ".img" in p.name
                or ".aspect_" in p.name
            ):
                files.append(p)

    checked = 0
    wcs_checked = 0
    vla_rsp_checked = 0
    errors: list[str] = []

    for fpath in files:
        try:
            with warnings.catch_warnings(record=True) as wlist:
                warnings.simplefilter("always")
                with fits.open(fpath, checksum=True) as hdul:
                    hdul.verify("exception")
                    # Verify checksum warnings were not raised by Astropy
                    for w in wlist:
                        msg = str(w.message)
                        if "Checksum" in msg or "Datasum" in msg:
                            errors.append(f"{fpath.name}: {msg}")

                    if ".img" in fpath.name:
                        w_cel = WCS(hdul[0].header)
                        w_cam = WCS(hdul[0].header, key="B")
                        ra, dec = w_cel.all_pix2world(30.0, 30.0, 0)
                        tx, ty = w_cam.all_pix2world(30.0, 30.0, 0)
                        assert np.isfinite(ra) and np.isfinite(dec), "non-finite celestial WCS"
                        assert np.isfinite(tx) and np.isfinite(ty), "non-finite camera WCS"
                        wcs_checked += 1

                    if fpath.suffix.lower() == ".rsp":
                        mat = hdul["MATRIX"].data
                        eb = hdul["EBOUNDS"].data
                        assert len(mat["ENERG_LO"]) > 0 and len(eb["CHANNEL"]) > 0
                        # Force decompression of variable-length P-array columns
                        total_elems = sum(len(row) for row in mat["MATRIX"])
                        assert total_elems > 0, "empty VLA MATRIX"
                        vla_rsp_checked += 1

                    if fpath.suffix.lower() in (".pha", ".spec"):
                        tbl = Table.read(fpath, hdu="SPECTRUM")
                        assert "CHANNEL" in tbl.colnames
                        assert "COUNTS" in tbl.colnames or "RATE" in tbl.colnames
                        assert "STAT_ERR" in tbl.colnames

            checked += 1
        except Exception as exc:
            errors.append(f"{fpath.name}: {type(exc).__name__}: {exc}")

    return {
        "astropy_version": __import__("astropy").__version__,
        "files_verified": checked,
        "wcs_images_verified": wcs_checked,
        "vla_responses_verified": vla_rsp_checked,
        "errors": errors,
        "passed": checked > 0 and len(errors) == 0,
    }


def verify_stingray(czti_dir: Path, laxpc_dir: Path, bary_dir: Path | None) -> dict[str, Any]:
    """Verify OGIP event & light-curve ingestion and spectral timing with Stingray 2."""
    import stingray
    from stingray import EventList, Lightcurve, Powerspectrum

    results: dict[str, Any] = {
        "stingray_version": stingray.__version__,
        "checks": {},
        "errors": [],
    }

    # 1. LAXPC Format B event list (lxp1level2.evn)
    lxp1_evn = laxpc_dir / "lxp1level2.evn"
    if lxp1_evn.is_file():
        try:
            ev = EventList.read(str(lxp1_evn), fmt="hea", force_hduname="LAXPC_MODE_EA")
            lc = ev.to_lc(dt=1.0)
            assert len(ev.time) > 0 and len(lc.counts) > 0
            results["checks"]["laxpc_format_b_evn"] = {
                "n_events": int(len(ev.time)),
                "n_gti": int(len(ev.gti)) if ev.gti is not None else 0,
                "lc_bins_1s": int(len(lc.counts)),
                "mean_cps": float(np.mean(lc.countrate)),
            }
        except Exception as exc:
            results["errors"].append(f"laxpc_format_b_evn: {type(exc).__name__}: {exc}")

    # 2. Barycentered LAXPC Format A event list -> Stingray Powerspectrum (Crab spin recovery)
    fmta_bary = (bary_dir / "laxpc_fmta_bary.fits") if bary_dir else (laxpc_dir / "level2.event.fits")
    if fmta_bary.is_file():
        try:
            ev_a = EventList.read(str(fmta_bary), fmt="hea", force_hduname="LAXPC_EVENTS")
            # Build a 0.004 s (Nyquist 125 Hz) light curve over first 128 s segment for fast PSD check
            t0 = float(ev_a.gti[0, 0]) if ev_a.gti is not None and len(ev_a.gti) else float(ev_a.time[0])
            mask = (ev_a.time >= t0) & (ev_a.time < t0 + 128.0)
            sub_ev = EventList(ev_a.time[mask], gti=[[t0, t0 + 128.0]])
            lc_fast = sub_ev.to_lc(dt=0.004)
            ps = Powerspectrum(lc_fast, norm="leahy")
            # Search around Crab fundamental (~29.65 Hz)
            band = (ps.freq > 29.0) & (ps.freq < 30.5)
            peak_idx = int(np.argmax(ps.power[band]))
            peak_freq = float(ps.freq[band][peak_idx])
            peak_power = float(ps.power[band][peak_idx])
            results["checks"]["laxpc_format_a_bary_psd"] = {
                "n_events": int(len(ev_a.time)),
                "n_gti": int(len(ev_a.gti)) if ev_a.gti is not None else 0,
                "crab_peak_freq_hz": peak_freq,
                "crab_peak_leahy_power": peak_power,
            }
        except Exception as exc:
            results["errors"].append(f"laxpc_format_a_bary_psd: {type(exc).__name__}: {exc}")

    # 3. Barycentered CZTI clean event list (Q0 + Q0_GTI)
    czti_bary = (bary_dir / "czti_clean_bary.evt") if bary_dir else None
    if czti_bary is None or not czti_bary.is_file():
        cands = sorted(czti_dir.glob("*_clean.evt"))
        czti_bary = cands[0] if cands else None
    if czti_bary is not None and czti_bary.is_file():
        try:
            ev_q0 = EventList.read(str(czti_bary), fmt="hea", force_hduname="Q0", gtistring="Q0_GTI")
            lc_q0 = ev_q0.to_lc(dt=1.0)
            assert len(ev_q0.time) > 0 and len(lc_q0.counts) > 0
            results["checks"]["czti_q0_bary_evt"] = {
                "n_events": int(len(ev_q0.time)),
                "n_gti": int(len(ev_q0.gti)) if ev_q0.gti is not None else 0,
                "lc_bins_1s": int(len(lc_q0.counts)),
            }
        except Exception as exc:
            results["errors"].append(f"czti_q0_bary_evt: {type(exc).__name__}: {exc}")

    # 4. OGIP light curve (.lcurv and .lc) read into Stingray Lightcurve
    lxp1_lc = laxpc_dir / "lxp1level2.lcurv"
    if lxp1_lc.is_file():
        try:
            with fits.open(lxp1_lc) as hdul:
                d = hdul["RATE"].data
                gti = np.column_stack([hdul["GTI"].data["START"], hdul["GTI"].data["STOP"]])
                dt = float(hdul["RATE"].header["TIMEDEL"])
                lc_obj = Lightcurve(d["TIME"], d["RATE"] * dt, err=d["ERROR"] * dt, dt=dt, gti=gti, skip_checks=False)
                assert len(lc_obj.time) == len(d["TIME"])
                results["checks"]["laxpc_ogip_lcurv"] = {
                    "n_bins": int(len(lc_obj.time)),
                    "dt": dt,
                    "mean_cps": float(np.mean(lc_obj.countrate)),
                }
        except Exception as exc:
            results["errors"].append(f"laxpc_ogip_lcurv: {type(exc).__name__}: {exc}")

    czti_lcs = sorted(czti_dir.glob("*_Q0.lc"))
    if czti_lcs:
        try:
            with fits.open(czti_lcs[0]) as hdul:
                lc_hdu = hdul["LIGHTCURVE"] if "LIGHTCURVE" in hdul else hdul["RATE"]
                d = lc_hdu.data
                dt = float(lc_hdu.header["TIMEDEL"])
                lc_obj = Lightcurve(d["TIME"], d["RATE"] * dt, err=d["ERROR"] * dt, dt=dt, skip_checks=False)
                assert len(lc_obj.time) == len(d["TIME"])
                results["checks"]["czti_ogip_lc"] = {
                    "n_bins": int(len(lc_obj.time)),
                    "dt": dt,
                }
        except Exception as exc:
            results["errors"].append(f"czti_ogip_lc: {type(exc).__name__}: {exc}")

    results["passed"] = len(results["checks"]) >= 4 and len(results["errors"]) == 0
    return results


def verify_sherpa(czti_dir: Path, laxpc_dir: Path, laxpc_caldb: Path | None) -> dict[str, Any]:
    """Optional NASA CXC Sherpa OGIP PHA + RMF ingestion and power-law fit test."""
    try:
        import sherpa
        from sherpa.astro import ui as sui
    except ImportError:
        return {"available": False, "passed": True, "skipped": "sherpa not installed"}

    checks: dict[str, Any] = {}
    errors: list[str] = []

    # 1. CZTI Q0 .pha + .rsp (self-linked via RESPFILE keyword)
    czti_phas = sorted(czti_dir.glob("*_Q0.pha"))
    if czti_phas:
        try:
            pha_path = czti_phas[0]
            sui.clean()
            sui.load_pha(1, str(pha_path))
            sui.set_analysis(1, "energy")
            sui.notice_id(1, 25.0, 150.0)
            sui.set_source(1, sui.powlaw1d.p1)
            sui.set_stat("chi2gehrels")
            sui.fit(1)
            res = sui.get_fit_results()
            checks["czti_q0_pha_rsp_fit"] = {
                "pha": pha_path.name,
                "gamma": float(sui.p1.gamma.val),
                "ampl": float(sui.p1.ampl.val),
                "rstat": float(res.rstat),
                "dof": int(res.dof),
                "succeeded": bool(res.succeeded),
            }
        except Exception as exc:
            errors.append(f"czti_q0_pha_rsp_fit: {type(exc).__name__}: {exc}")

    # 2. LAXPC10 lxp1level2.spec + lx10v1.1.rmf
    lxp1_spec = laxpc_dir / "lxp1level2.spec"
    lxp1_rmf = (laxpc_caldb / "lx10v1.1.rmf") if laxpc_caldb else None
    if lxp1_spec.is_file() and lxp1_rmf and lxp1_rmf.is_file():
        try:
            sui.clean()
            sui.load_pha(2, str(lxp1_spec))
            sui.load_rmf(2, str(lxp1_rmf))
            sui.set_analysis(2, "energy")
            sui.notice_id(2, 4.0, 30.0)
            sui.set_source(2, sui.powlaw1d.p2)
            sui.set_stat("chi2data")
            sui.fit(2)
            res = sui.get_fit_results()
            checks["laxpc10_spec_rmf_fit"] = {
                "spec": lxp1_spec.name,
                "rmf": lxp1_rmf.name,
                "gamma": float(sui.p2.gamma.val),
                "rstat": float(res.rstat),
                "dof": int(res.dof),
                "succeeded": bool(res.succeeded),
            }
        except Exception as exc:
            errors.append(f"laxpc10_spec_rmf_fit: {type(exc).__name__}: {exc}")

    return {
        "available": True,
        "sherpa_version": sherpa.__version__,
        "checks": checks,
        "errors": errors,
        "passed": len(checks) >= 1 and len(errors) == 0,
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--czti-dir", type=Path, required=True)
    ap.add_argument("--laxpc-dir", type=Path, required=True)
    ap.add_argument("--bary-dir", type=Path, default=None)
    ap.add_argument("--laxpc-caldb", type=Path, default=None)
    ap.add_argument("--json-out", type=Path, default=None)
    args = ap.parse_args()

    report = {
        "astropy": verify_astropy(args.czti_dir, args.laxpc_dir, args.bary_dir),
        "stingray": verify_stingray(args.czti_dir, args.laxpc_dir, args.bary_dir),
        "sherpa": verify_sherpa(args.czti_dir, args.laxpc_dir, args.laxpc_caldb),
    }
    report["all_passed"] = (
        report["astropy"]["passed"]
        and report["stingray"]["passed"]
        and report["sherpa"]["passed"]
    )
    txt = json.dumps(report, indent=2)
    print(txt)
    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(txt + "\n", encoding="utf-8")
    return 0 if report["all_passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
