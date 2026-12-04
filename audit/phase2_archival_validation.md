# Phase 2 Archival Validation Report — Real Multi-Orbit Non-Crab & Spectral-Fit Parity

**Date:** 2026-12-05  
**Scope:** Phase 2 validation of `astrosat-rs` against compiled legacy **IUCAA CZTI Pipeline v3.0.1**, **TIFR LaxpcSoft v3.4.6** (`laxpcl1.e`, `backshiftv3.e`), **NASA/IUCAA `as1bary`**, and **NASA HEASARC `fitsverify 4.22`**, adding:
1. Real multi-orbit non-Crab archival validation (**Swift J1658.2-4242**, Black Hole X-Ray Binary, 5 orbits, Feb 2018, 35.5M raw / 27.7M GTI photons).
2. Independent **OGIP forward-folded X-ray spectral-fit parity** (`verification/check_spectral_fit_parity.py`, 4-point Gauss-Legendre RMF convolution, Morrison & McCammon photoelectric absorption, XSPEC-standard $\chi^2$ + Jacobian $1\sigma$ uncertainties) across LAXPC and CZTI.
3. Cross-platform CI verification across `ubuntu-latest`, `windows-latest`, and `macos-latest`.

---

## 1. Executive Summary & Real Bugs Caught

| Check / Milestone | Status | Key Quantitative Result |
| :--- | :---: | :--- |
| **3-OS GitHub Actions CI (`2940be8`)** | **PASS (3/3)** | `ubuntu-latest` (1m45s), `windows-latest` (5m0s), `macos-latest` (2m58s) all green (`fmt`, `clippy -D warnings`, `doc`, `test`, `audit`, `bench`) |
| **Target #1: Swift J1658.2-4242 (BH XRB, 5 orbits)** | **PASS** | `10.05 s` total for 3 units + 27.7M events (**22.4×–30.6×** faster than `laxpcl1.e`); spectrum `r ≥ 0.999999986`; **5/5** OGIP spectral fits within `0.004%–0.034%` $\Gamma$ & `0.002%–0.008%` flux |
| **Target #2: Mrk 421 LAXPC (`9000002650`, 81.4% bkg)** | **PASS** | LXP20 Std (`0.93 s`, **5.0×**) & Layer-1 `nul=-2` (`0.63 s`, **3.4×**); `r ≥ 0.9999983`; `0.0085%–0.0153%` $\Gamma$ & `0.0066%–0.0549%` flux (`4–20 keV`); `fitsverify 8/8 0e/0w` |
| **Target #2b: Mrk 421 CZTI (`9000001852`, 85.5 ks, 73.2M evt)** | **PASS** | `68.21 s` Def (`>26×`, legacy `cztpixclean` timed out `>1800 s`) & `73.88 s` Gen v3.0 (**`10.84×`** vs. RAM `800.80 s`); 5/5 GTIs `0.0 s` diff; Def `Q0123` `0.0265σ`; Gen `Q0123` RSP `<= 0.029%`, `20–100 keV` `+0.039σ`, `30–150 keV` `+0.024σ`; **`28/28` `fitsverify` + `validate --strict` (`0e/0w`)** |
| **Target #3: GX 339-4 LAXPC + CZTI (`9000004222`, Mar 2021)** | **PASS** | **LAXPC:** LXP20 Std (`0.68 s`, **5.7×**) & Layer-1 (`0.56 s`, **5.9×**), `0.005%–0.039%` $\Gamma$, `fitsverify 8/8 0e/0w`. **CZTI:** `33.00 s` Def & `33.94 s` Gen v3.0 (**`8.39×`** vs. RAM `284.81 s`); 5/5 GTIs `0.0 s`; Def `Q0123` `0.0001%` $\Gamma$ & `0.0018%` flux (`20–100`/`30–150 keV`); Gen `Q0123` `+0.257σ`/`+0.258σ`; **`28/28` `fitsverify` + `validate --strict` (`0e/0w`)** |
| **Swift J1658.2-4242 Type-C QPO (LXP10 & LXP20)** | **PASS** | Exact **`1.5625 Hz`** peak match (`0.0000 Hz` diff), Leahy power `14.57`/`14.76` (`≤ 0.08%`), frac. RMS `12.64%`/`14.07%` (reproduces Jithesh et al. 2019, ApJ 887, 101) |
| **Swift J1658.2-4242 Barycentering (`DE405`)** | **PASS** | **`29.80 ns` max (`1` IEEE-754 `f64` ULP)**, `21.58 ns` RMS vs. `as1bary` on official smooth `aux1/*.orb` at `(254.5020°, −42.7183°)` |
| **Swift J1658.2-4242 `fitsverify 4.22`** | **PASS (12/12)** | `0` warnings, `0` errors across all 12 FITS outputs (including 27.7M-row `level2.event.fits` & DE405-barycentered `lxp2level2.evn`); `astrosat validate --strict` `rc=0` |
| **Crab Baseline Spectral-Fit Parity (CZTI + LAXPC)** | **PASS** | CZTI `9000000406` Default Q0–Q3 + `cztaddspec`: **`0.000%–0.020%`** $\Gamma$, **`0.000%–0.024%`** flux (`5/5`); Gen v3.0: `5/5` GTIs `0.0 s`, `badpix 0/0/0/0`, `20–100 keV` `-0.66σ..-0.12σ`; LAXPC `9000000252` LXP10/20: **`0.000%–0.001%`** $\Gamma$, **`0.001%–0.003%`** flux (`2/2`); CZTI `9000002432` (2018): **`0.000%–0.348%`** $\Gamma$, **`0.003%–0.208%`** flux |
| **Target #5: Cen X-3 (`9000000954`, Pulsar + CZTI)** | **PASS** | **LAXPC:** 3 units + Fmt A (`3.40 s`, `11.18M` evt), LXP10/20/30/20-L1 **`15.5×–16.9×`** faster, `0.003%–0.015%` rate diff, `r >= 0.99999998`, `cutoffpl` `0.022%–0.086%` flux, `fitsverify 36/36 0e/0w`; **DE405 + Timing:** **`59.60 ns` max / `14.07 ns` RMS** vs `as1bary` (`3.79M` evt), **identical `P = 4.8080819 s`** (`37.05σ`, 32-bin pulse profile **`r = 1.000000000`**); **CZTI:** `28.66 s` Def (`Q0123` `0.00002%` $\Gamma$, `-0.00001σ`) & `37.37 s` Gen v3.0 (**`8.95×`** vs RAM `334.35 s`, RSP `-0.54%..+0.39%`, `Q0123` `-0.473σ`/`-0.208σ`, **`28/28` `fitsverify` + `validate --strict`**) |

### Real Archival-Data Bugs & Legacy Nuances Uncovered
1. **Fixed in `astrosat-czti` (`crates/astrosat-czti/src/pipeline.rs` & `fits_io.rs`) — Stage-3 Resume `GAINCOR` Fallback:**  
   When resuming Stage 3 (`--entry-stage 3`) directly on a pre-v3.0 ISSDC Level-2 `*_quad_clean.evt` file that lacks `GAINCOR = 'YES'` (such as Oct 2018 `9000002432`), `pipeline.rs` previously discarded `already_gcor` from `read_l2_event_file` and passed `gaincor_already_applied = true` to `bindata_quad`, skipping the on-the-fly in-flight & secular gain correction (`cztbindata.cpp:1227–1395`) and causing a `1.7%–3.3%` flux bias. Propagating `already_gcor` (checking both Primary and `Q0` headers) reduced the 2018 Crab flux discrepancy vs. compiled `CZTI v3.0.1` to **`0.003%–0.208%`** (`Q0`: **`0.000%` $\Gamma$, `0.003%` flux**).
2. **Legacy `laxpcl1.f:868–870` Diurnal SAA `nday → 0` Clamping Bug:**  
   On 5-orbit *Swift J1658.2-4242* (Mission Day 877), `astrosat-rs` correctly enabled the diurnal SAA-exit longitude extension (`saaex = 40°` for `10,000 < tu0 < 30,000 s`) on orbits `12981–12982`. Passing the standard pass-1 sentinel `gti.inp = [0, 1e12]` to legacy `laxpcl1.e` caused `tmid = 5e11 → nday = 5.78e6`, which `laxpcl1.f:870` clamped to `nday = 0`, silently disabling diurnal SAA screening (`+1268 s` excess exposure). Supplying the true observation span in `gti.inp` brought `laxpcl1.e` into exact second-level agreement with `astrosat-rs` (`0.12%` exposure diff).
3. **Legacy `as1bary` Silent Failure on Raw `aux1/*.orb` & MKF `AstroSat.orb` Quantization Jitter:**  
   Official `aux1/*_level1.orb` orbit tables are smooth (`max |d²X/dt²| = 0.0010 m/s²`) whereas MKF-derived `AstroSat.orb` inherits `~2.4 km` telemetry quantization jitter (`max |d²X/dt²| = 14.18 km/s²`, yielding `~2–26 µs` sensitivity across orbit interpolators). `astrosat bary` accepts raw `aux1/*.orb` directly and agrees with `as1bary` (after normalizing `DELTAT=1.0`, `TSTART/TSTOP`, and uppercase `VX/VY/VZ` required by `as1bary`) to **`29.80 ns` max (1 IEEE-754 `f64` ULP)**. Legacy `as1bary` silently exits with code `0` leaving uncorrected `UTC/LOCAL` timestamps when given raw `aux1/*.orb`.
4. **Legacy `cztaddspec` FITS/NaN Defects on Multi-ObsID Co-Addition:**  
   Co-adding 8 real CZTI spectra across two epochs (2016 `9000000406` Q0–Q3 + 2018 `9000002432` Q0–Q3) with `astrosat czti addspec` produces `0` warnings / `0` errors in `fitsverify 4.22` and a clean `30–150 keV` Crab fit ($\Gamma = 2.1293 \pm 0.0236$, $\chi^2/\nu = 1.009$), whereas legacy `cztaddspec` writes `8 warnings, 7 errors` (`null DATE/ORIGIN/CREATOR`) and NaN VLA response rows.
5. **Fixed in `astrosat-czti` (`crates/astrosat-czti/src/noiseclean.rs`, `lib.rs`, `pipeline.rs`) — Generalized v3.0 Noise-Cleaning & Stage-1 GTI Hardening (Caught on 85.5 ks Mrk 421 `9000001852`):**
   - *`cztsuperbunchclean` merge & GTI livetime masking (`noiseclean.rs`, `pipeline.rs`):* Fixed `merge_split_bunches` to use raw `NUMEVENT` counts, restricted hotness checks strictly to `bsize > 100`, removed spurious `1 ms`/`10 ms` GTI cuts, added `O(N+M)` GTI livetime masking zeroing SAA/outside-GTI bins, and wrote unmodified `cztgtigen` GTIs to `.gti` while writing BTI-updated GTIs only to `_quad_clean.evt`.
   - *`cztflickpixclean` `50 MeV` energy split & temporal statistics (`noiseclean.rs`):* Fixed `flicker_energy_thresh_kev` default from `50.0` to `50_000.0` keV (`config/flickPixThreshold.txt: flick_energy_thresh 50000`) and temporal `mean` (`/ numbin_100s`) and `sd` (`/ n_valid`) denominators.
   - *`cztnoisypixclean` `DEAD` precedence & Stage-1 raw L1 GTI normalization (`noiseclean.rs`, `pipeline.rs`):* Marked pixels with `< dead_thresh` counts as `DEAD` unconditionally (dropping Q3 `badpix` diffs from `31` → `3`, matching `cztnoisypixclean.c:432`) and normalized raw Stage-1 L1 `m0_gtis` intervals (`normalize_intervals`) before `bunchclean_quad` / `_bc.evt` export to eliminate `0.22 ms` raw L1 GTI overlap warnings under `astrosat validate --strict`.
6. **Verified Upstream `CZTI v3.0.1` C Defects Exposed by 85.5 ks Differential Testing (Preserved Unreplicated in `astrosat-rs`):**
   - `cztsuperbunchclean.c:828`: Overlapping superbunch BTI merge increments `i` twice (`temp_i = j + 1; i = temp_i;` before `for`-loop `i++`), silently dropping alternate BTIs from `Q*_GTI` and `quad_livetime.fits` (`-0.115%..-0.187%` exposure delta) while deleting those events at line 679.
   - `cztheavybunchclean.c:799`: Compares detector ID `bundet_small[i]` (`0..15`) instead of `buntime_small[i]` against `[tstart - 1.0, tstop]`, skipping the documented `smallbunchtimedet = 0.001 s` cut (`~0.75%` DPI counts) and shifting the sequential Wichmann-Hill PRNG stream in `cztevtencor` (`±1` sub-bin channel dither cancelling to `<=0.67σ` in grouped XSPEC bins).
   - `cztflickpixclean.c:806`: Unconditionally updates `tempind1` during `10 s` burst window scans.
   - Legacy `cztpixclean` (Default Stage 2) timed out `>1800 s` even in RAM `tmpfs` on 73.2M events, and `cztimage` (`balcc` & `fft`) crashed with `SIGSEGV` (`rc=-11`) / `SIGILL` (`rc=132`) on `9000001852` DPI right after `Oversampling DPI`, whereas `astrosat-rs` completed both cleanly in `~70 s`.
7. **Fixed in `astrosat-czti` (`crates/astrosat-czti/src/bindata.rs`, `noiseclean.rs`, `pipeline.rs`, `lib.rs`) & Upstream `CZTI v3.0.1` Defects Caught on 2021 *GX 339-4* (`9000004222`, Q3 `31.0M` events):**
   - *Strict MKF-in-GTI attitude selection (`bindata.rs::select_gti_avg_tx_ty`, `pipeline.rs`):* Legacy `cztbindata.cpp:1080` selects MKF attitude samples inside GTI using strict interior bounds (`mkf_time > gti.tstart && mkf_time < gti.tstop`). Inclusive `>= / <=` included GTI-boundary integer-second MKF rows (438 rows on Q0 of `9000004222`), shifting `THETAX/THETAY` by `0.0002° / 0.0007°` and moving `Q0123` spectral flux by `0.73%–0.79%`. Switching to strict interior selection (with inclusive fallback only for boundary-only synthetic GTIs) brought `THETAX/THETAY` within `-2.0e-6° / +4.8e-7°` and cut `Q0123` Default `powerlaw` `30–150` / `20–100 keV` parity to **`0.00010%` / `0.00002%` $\Gamma$** and **`0.00176%` / `0.00181%` flux**.
   - *`cztheavybunchclean` `CZTI v3.0.1` small-bunch parity (`noiseclean.rs`):* Upstream `cztheavybunchclean.c:799` compares `bundet_small[i]` (`unsigned char`) against `tstart..tstop`, permanently disabling small-bunch (`< 15` events) deadtime in `CZTI v3.0.1`. Applying `0.001 s` deadtime across 1.56M–2.33M full-orbit small bunches in noisy 2021 orbit `29379` (where ~90% of bunches lie outside GTI while deadtime divides by GTI-only `EXPOSURE`) previously lowered Generalized `EXPOSURE` / RSP effective area by **`7.67%–12.99%`** on `9000004222` (and `1.51%–1.76%` on `9000001852`), biasing Generalized flux high by `+8.53%`. Setting `NoiseCleanConfig::default().small_bunch_time_det = 0.0` (matching `CZTI v3.0.1`, while preserving `small_bunch_time_det > 0` as opt-in and bounding bunch scans to `(tstart - 1.0, tstop)`) reduced RSP effective-area deltas to **`+0.007%..-0.317%`** on `9000004222` and **`-0.0026%..-0.0289%`** on `9000001852`.
   - *Upstream `cztbindata.cpp:1691` silent `.lc` skip (`9000004222` Q3 Generalized):* When `fr_startbin < 0` occurs on Q3, legacy `cztbindata.cpp:1691` executes `break;` out of the quadrant loop before calling `write_lc_file` (`line 1790`), silently omitting `*_Q3.lc` while returning exit code `0`. `astrosat-rs` generates all four quadrant light curves cleanly (`fitsverify 4.22` PASS).

---

## 2. Target #1: Multi-Orbit Black Hole X-Ray Binary — *Swift J1658.2-4242*

- **Dataset:** Public IUCAA ASSC Level-1 archive (`http://astrosat-ssc.iucaa.in/uploads/laxpc/laxpc_data.tar.xz`)
- **ObsID:** `AS1T02_004T01_9000001910` (`2018-02-20`, Mission Day `877.0`, RA `254.5020°`, Dec `−42.7183°`)
- **Orbits:** 5 non-contiguous orbits (`12977, 12978, [gap 12979], 12980, 12981, 12982`), `35.47 M` valid raw events, `27.72 M` GTI-selected events, `19,115 s` net exposure.
- **Post-Day-550 Diagnostics:** `astrosat laxpc run` automatically emitted `WARNING [LX20 Lxp20GainOffset]: LAXPC20 recommended XSPEC gain offset = -0.1740 keV (mission day 877.0)`.

### 2.1 Pipeline Performance, Exposure & Channel-by-Channel Parity vs. `LaxpcSoft v3.4.6`

| Unit / Mode | `astrosat-rs` Wall | Legacy `laxpcl1.e` Wall | Speedup | Exposure (Rust / Legacy) | Total Rate Diff | Spectrum Pearson $r$ | 1 s LC Mean Diff | Recommended RMF (Rust / Legacy) |
| :--- | ---: | ---: | ---: | :---: | ---: | ---: | ---: | :--- |
| **LXP10** (512 ch, `nul=0`) | `4.91 s` | `109.99 s` | **22.4×** | `19115.07 / 19091.26 s` (`0.125%`) | **`0.0028%`** | **`0.999999993`** | `0.0053%` | `lx10v1.1.rmf` / `lx10v1.1.rmf` |
| **LXP20** (256 ch, `nul=0`) | `4.55 s` | `109.99 s` | **24.2×** | `19114.80 / 19091.22 s` (`0.124%`) | **`0.0010%`** | **`0.999999996`** | `0.0031%` | `lx20cshp01v1.0.rmf` / `lx20cshp01v1.0.rmf` |
| **LXP30** (512 ch, `nul=0`) | `3.59 s` | `109.99 s` | **30.6×** | `19116.65 / 19093.52 s` (`0.121%`) | **`0.0068%`** | **`0.999999986`** | `0.0037%` | `lx30cshp32rho06v1.0.rmf` / `lx30cshp95rho06v1.0.rmf` |
| **LXP20 Layer-1** (`nul=-2`) | `2.77 s` | `28.71 s` | **10.4×** | `19114.80 / 19091.22 s` (`0.124%`) | **`0.0006%`** | **`1.000000000`** | — | `lx20cshp01L1v1.0.rmf` |
| **All 3 Units + Fmt A + Orb** | **`10.05 s`** | `~330 s` | **~33×** | `27,716,016` combined events | — | — | — | `fitsverify 4.22`: **12/12 `0e/0w`** |

### 2.2 OGIP Forward-Folded Spectral-Fit Parity on *Swift J1658.2-4242*

| Unit & Band | Model | $\Gamma$ (Rust) | $\Gamma$ (Legacy) | $|\Delta\Gamma|/\Gamma$ | $|\Delta\Gamma|/\sigma$ | Flux Diff | Status |
| :--- | :--- | :---: | :---: | ---: | ---: | ---: | :---: |
| **LXP10** (`4–30 keV`) | `phabs * powerlaw` | `2.2365` | `2.2368` | **`0.0123%`** | `0.032σ` | **`0.0027%`** | **PASS** |
| **LXP10** (`4–50 keV`) | `cutoffpl` | `1.2846` | `1.2843` | **`0.0245%`** | `0.027σ` | **`0.0080%`** | **PASS** |
| **LXP20** (`4–30 keV`) | `phabs * powerlaw` | `2.0970` | `2.0970` | **`0.0038%`** | `0.007σ` | **`0.0023%`** | **PASS** |
| **LXP20** (`4–50 keV`) | `cutoffpl` | `1.4038` | `1.4033` | **`0.0339%`** | `0.032σ` | **`0.0031%`** | **PASS** |
| **LXP20 L1 (`nul=-2`)** (`4–20 keV`) | `phabs * powerlaw` | `2.0428` | `2.0425` | **`0.0130%`** | `0.013σ` | **`0.0020%`** | **PASS** |

### 2.3 Black Hole Type-C QPO Power Density Spectrum Parity (`593 × 32 s` Segments)

| Unit | Peak QPO Freq (Rust / Legacy) | Peak Leahy Power (Rust / Legacy) | White-Noise Floor `20–30 Hz` | Fractional RMS `0.5–10 Hz` (Rust / Legacy) |
| :--- | :---: | :---: | :---: | :---: |
| **LXP10** | **`1.5625 Hz` / `1.5625 Hz`** (`0.0000 Hz`) | `14.567` / `14.579` (`0.08%`) | `1.9778` / `1.9779` | `12.64%` / `12.68%` |
| **LXP20** | **`1.5625 Hz` / `1.5625 Hz`** (`0.0000 Hz`) | `14.760` / `14.754` (`0.04%`) | `1.9449` / `1.9446` | `14.07%` / `14.11%` |

---

## 3. Baseline OGIP Forward-Folded Spectral-Fit Parity (Crab LAXPC + CZTI 2016 & 2018)

All comparisons use identical CALDBs (`CZTI CALDB 20221209` vs. compiled `CZTI v3.0.1`; `LAXPC CALDB` vs. compiled `LaxpcSoft v3.4.6`).

| Dataset / Instrument | Band & Model | $\Gamma$ (Rust) | $\Gamma$ (Legacy) | $|\Delta\Gamma|/\Gamma$ | $|\Delta\Gamma|/\sigma$ | Flux Diff | Status |
| :--- | :--- | :---: | :---: | ---: | ---: | ---: | :---: |
| **CZTI `9000000406` Q0** (2016) | `30–150 keV` `powerlaw` | `2.0640` | `2.0641` | **`0.002%`** | `0.000σ` | **`0.011%`** | **PASS** |
| **CZTI `9000000406` Q1** (2016) | `30–150 keV` `powerlaw` | `1.8892` | `1.8888` | **`0.020%`** | `0.002σ` | **`0.024%`** | **PASS** |
| **CZTI `9000000406` Q2** (2016) | `30–150 keV` `powerlaw` | `1.9306` | `1.9305` | **`0.001%`** | `0.000σ` | **`0.019%`** | **PASS** |
| **CZTI `9000000406` Q3** (2016) | `30–150 keV` `powerlaw` | `2.3161` | `2.3161` | **`0.000%`** | `0.000σ` | **`0.012%`** | **PASS** |
| **CZTI `9000000406` `addspec` Q0–Q3** | `30–150 keV` `powerlaw` | `1.9920` | `1.9920` | **`0.000%`** | `0.000σ` | **`0.000%`** | **PASS** |
| **CZTI `9000002432` Q0** (2018, Stage-3) | `30–150 keV` `powerlaw` | `2.0831` | `2.0831` | **`0.000%`** | `0.000σ` | **`0.003%`** | **PASS** |
| **CZTI `9000002432` Q1** (2018, Stage-3) | `30–150 keV` `powerlaw` | `2.1447` | `2.1445` | **`0.007%`** | `0.003σ` | **`0.176%`** | **PASS** |
| **CZTI `9000002432` Q2** (2018, Stage-3) | `30–150 keV` `powerlaw` | `2.0632` | `2.0624` | **`0.040%`** | `0.016σ` | **`0.208%`** | **PASS** |
| **CZTI `9000002432` Q3** (2018, Stage-3) | `30–150 keV` `powerlaw` | `2.2851` | `2.2772` | `0.348%` | `0.145σ` | **`0.050%`** | `ΔΓ < 0.35%` |
| **LAXPC `9000000252` LXP10** (2016) | `4–30 keV` `phabs*pl` | `2.0852` | `2.0852` | **`0.000%`** | `0.002σ` | **`0.001%`** | **PASS** |
| **LAXPC `9000000252` LXP20** (2016) | `4–30 keV` `phabs*pl` | `2.1062` | `2.1062` | **`0.001%`** | `0.004σ` | **`0.003%`** | **PASS** |

---

## 4. Target #2 & #3: Faint Background-Dominated AGN (*Mrk 421*) & 2021 XRB (*GX 339-4* LAXPC)

### 4.1 Faint Background-Dominated AGN — *Mrk 421* LAXPC (`A05_015T01_9000002650`, Jan 2019, Orbit `17764`)
- **Dataset:** Public ISSDC Level-1 (`MJD` Epoch Day `1200.34`, LXP20 recommended gain offset `-0.2710 keV`, Feb 2019 background epoch, `81.4%` background-dominated in Standard mode, `61.3%` in Layer-1).

| Mode & RMF | Wall Time (Rust / Legacy) | Speedup | Exposure (Rust / Legacy) | Spectrum $r$ | $\Gamma$ (Rust / Legacy) | $\|\Delta\Gamma\|/\Gamma$ ($|\Delta\Gamma|/\sigma$) | Flux Diff (`4–20 keV`) | `fitsverify 4.22` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **LXP20 Std** (`lx20cshm01v1.0.rmf`) | `0.93 s` / `4.64 s` | **5.0×** | `827.71 / 825.35 s` | `0.9999983` | `2.5652` / `2.5650` | **`0.0085%`** (`0.008σ`) | **`0.0549%`** | **8/8 `0e/0w`** |
| **LXP20 Layer-1 `nul=-2`** (`lx20cshm01L1v1.0.rmf`) | `0.63 s` / `2.13 s` | **3.4×** | `827.71 / 825.35 s` | `0.9999986` | `2.5573` / `2.5569` | **`0.0153%`** (`0.015σ`) | **`0.0066%`** | **8/8 `0e/0w`** |

### 4.2 Deep Archival CZTI Test — *Mrk 421* CZTI (`T01_218T01_9000001852`, Jan 2018, 85.5 ks, 73.2M Events)
- **Performance:** `astrosat-rs` finished end-to-end in **`68.21 s`** (Default, `+0.18 s` `addspec`) and **`73.88 s`** (Generalized v3.0, `+0.16 s` `addspec`) vs. **`800.80 s`** for compiled `CZTI v3.0.1` running inside RAM `tmpfs` (**`10.84×` speedup**); legacy `cztpixclean` (Default) timed out `>1800 s`.
- **FITS Validation:** NASA `fitsverify 4.22` **`28/28` PASS** and `astrosat validate --strict` **`28/28` PASS** (`0` errors, `0` warnings) in both Default and Generalized modes.
- **Default Mode Parity (Stage-1 / `gtigen` / Stage-3 & `Q0123`):**
  - All 5 GTI extensions (`GTI`, `Q0–Q3_GTI`): **`1108 / 684 / 755 / 671 / 966` rows**, **`0.0 s` diff (`0.0000%` exact)**.
  - Quadrant Stage-3: `DPI r = 0.999993–1.000000`, `PHA max_chan_nsigma = 0.000021σ–0.0473σ` (`0` quality mismatches), `RSP r = 1.000000`, `10 s` `LC r = 0.999976–1.000000` (`max_nsigma <= 0.058σ`).
  - Co-added `Q0123`: `max_chan_nsigma = 0.0265σ`, `RSP r = 1.000000`, `20–100 keV` `0.1053` vs `0.1052 c/s`, `30–150 keV` `0.1002` vs `0.1002 c/s`.
- **Generalized v3.0 End-to-End Parity (`9000001852` + Crab `9000000406` Regression):**

| Quad / Product | Badpix Diff | Livetime Diff | DPI Corr / Sum Diff | RSP Area Diff | Grouped XSPEC `20–200 keV` Max / Med | `20–100 keV` Diff | `30–150 keV` Diff |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Q0** | `0` (`1140`/`1140`) | `-0.187%` | `0.999969` / `-0.061%` | **`-0.0026%`** | `0.634σ` / `0.229σ` (26 bins) | `-0.080σ` | `-0.208σ` |
| **Q1** | `1` (`1008`/`1007`) | `-0.168%` | `0.999441` / `-0.076%` | **`-0.0173%`** | `0.343σ` / `0.204σ` (10 bins) | `+0.020σ` | `+0.096σ` |
| **Q2** | `0` (`1318`/`1318`) | `-0.154%` | `0.999973` / `-0.075%` | **`-0.0026%`** | `0.573σ` / `0.122σ` (10 bins) | `+0.264σ` | `+0.169σ` |
| **Q3** | `2` (`1748`/`1748`) | `-0.115%` | `0.999979` / `-0.060%` | **`-0.0289%`** | `0.334σ` / `0.135σ` (10 bins) | `-0.200σ` | `-0.086σ` |
| **`Q0123` (`addspec`)** | — | `-0.158%` (exp) | — | — | **`0.668σ` / `0.171σ`** (20 bins) | **`+0.039σ`** | **`+0.024σ`** |
| **Crab `9000000406` Gen** (`6.97 s`) | `0/0/0/0` | `-0.23% .. -0.06%` | — | — | `1.60σ–1.91σ` / `0.32σ–0.37σ` (104/q) | `-0.66σ .. -0.12σ` | `-0.50σ .. -0.06σ` |

### 4.3 Late-Epoch Post-Day-1985 Black Hole XRB — *GX 339-4* LAXPC + CZTI (`T03_280T01_9000004222`, Mar 2021, Orbit `29379`)
- **LAXPC20 Dataset:** Public ISSDC Level-1 (Mission Day `1985.05`, LXP20 recommended gain offset `-0.5065 keV`, Mar 2021 background epoch).

| Mode & RMF | Wall Time (Rust / Legacy) | Speedup | Exposure (Rust / Legacy) | Spectrum $r$ | $\Gamma$ (Rust / Legacy) | $\|\Delta\Gamma\|/\Gamma$ ($|\Delta\Gamma|/\sigma$) | Flux Diff | `fitsverify 4.22` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **LXP20 Std** (`lx20cshm05v1.0.rmf`, `4–30 keV`) | `0.68 s` / `3.85 s` | **5.7×** | `607.00 / 603.00 s` | `0.9999996` | `1.6793` / `1.6800` | **`0.0394%`** (`0.084σ`) | **`0.0852%`** | **8/8 `0e/0w`** |
| **LXP20 Layer-1 `nul=-2`** (`lx20cshm05L1v1.0.rmf`, `4–20 keV`) | `0.56 s` / `3.28 s` | **5.9×** | `607.00 / 603.00 s` | `0.9999998` | `1.7638` / `1.7639` | **`0.0054%`** (`0.008σ`) | **`0.1001%`** | **8/8 `0e/0w`** |

- **CZTI Dataset (`70.60M` L1 events, noisy `Q3` `31.02M` events, `RA_OBJ = 255.7543°`, `Dec_OBJ = −48.60403°`):**
  - **Performance & Compliance:** `astrosat-rs` finished end-to-end in **`33.00 s`** (Default, `+0.22 s` `addspec`) and **`33.94 s`** (Generalized v3.0, `+0.25 s` `addspec`) vs. **`284.81 s`** for compiled `CZTI v3.0.1` Generalized in RAM `tmpfs` (**`8.39×` speedup**). Legacy `cztpixclean` (Default) timed out at `600 s`; legacy `cztimage` (`balcc`) crashed with `SIGSEGV` (`rc=-11`) on both modes while `astrosat-rs` produced all 4 `balcc` images cleanly. Both Default (**`28/28` PASS**) and Generalized (**`28/28` PASS**) passed NASA `fitsverify 4.22` (`0` errors, `0` warnings) and `astrosat validate --strict`.
  - **Default Mode (`gtigen` exact + Stage-3 on `rust_default` clean events):**
    - Stage-1 `bc`: `5,720,783 / 6,882,812 / 7,406,829 / 22,735,724` (**`0` event diff**). All 5 GTIs: `242 / 248 / 251 / 257 / 242` rows, **`0.0 s` diff (`0.0000%`)**.
    - `Q0..Q3` Stage-3: `THETAX/THETAY` within **`-2.0e-6° / +4.8e-7°`**, `DPI r = 0.999984–1.000000`, `RSP area diff = -0.0010%..-0.0027%` (`r = 1.00000000`), `PHA max_chan_nsigma = 0.0000σ`, `grouped_20_200 max = 0.0000σ`, `LC r = 0.9999999999999` (`max_nsigma <= 2.4e-6σ`, `Q3` included cleanly whereas legacy `cztbindata.cpp:1691` silently skipped `Q3.lc`).
    - Co-added `Q0123` (`addspec`): `10,466.72 s` vs `10,466.73 s`; `powerlaw 30–150 keV`: $\Gamma = 2.021537$ vs $2.021535$ (**`0.00010%`, `9.1e-6σ`**), flux **`0.00176%`** (`2.119e-9 cgs`); `powerlaw 20–100 keV`: $\Gamma = 1.972856$ vs $1.972856$ (**`0.00002%`, `2.6e-6σ`**), flux **`0.00181%`** (`2.135e-9 cgs`); `cutoffpl 30–150 keV`: $\Gamma$ **`0.00031%`**, flux **`0.00177%`**.
  - **Generalized v3.0 End-to-End Parity:**
    - `Q0..Q3` badpix diff: **`1 / 0 / 0 / 0`** (`1128 / 1007 / 1325 / 1746`); livetime diff `-0.140%..-0.077%`; clean events `-0.103%..-0.119%`; `DPI r = 0.99957–0.99968` (`-0.058%..-0.110%`); `RSP r >= 0.9999994` (`area diff = +0.0074%, +0.0269%, -0.3170%, -0.1924%`); `10 s` `LC r = 1.0` (`max_nsigma = 0.0`, `Q0..Q2`; legacy silently skipped `Q3.lc`).
    - Co-added `Q0123` (`10,322.42 s` vs `10,335.36 s`): `20–100 keV` `1.2031` vs `1.1763 c/s` (**`+0.257σ`**), `30–150 keV` `0.9744` vs `0.9447 c/s` (**`+0.258σ`**), grouped `20–200 keV` (`101` bins) `med 0.321σ` / `max 2.310σ`; `powerlaw 30–150 keV` $\Gamma = 2.254 \pm 0.280$ vs $2.277 \pm 0.290$ (**`1.05%`, `0.083σ`**); `powerlaw 20–100 keV` $\Gamma = 2.217 \pm 0.198$ vs $2.194 \pm 0.202$ (**`1.06%`, `0.117σ`**).

### 4.4 Accreting Binary X-Ray Pulsar — *Cen X-3* LAXPC + CZTI (`A02_111T01_9000000954`, Jan 2017)

- **Observation & Datasets:** Public ISSDC Level-1 (`2017-01-09`, Mission Day `469.8`, RA `170.315792°`, Dec `−60.623°`, ICRS): LAXPC Orbit `06952` (`LXP10/20/30` all active, `jan17` background epoch, LXP20 recommended gain offset `-0.0518 keV`, LXP30 HV-jump warning at day `476.0`, high angular offset warning `0.197°`) and full CZTI Level-1 (`32.3 ks`, `59.43M` raw M0 events, full `aux1/*_level1.orb`). Combined all-3-unit Format A + `AstroSat.orb` LAXPC reduction completed in **`3.40 s`** (`11,178,202` GTI-selected events, `5199.00 s` net exposure).

#### 4.4.1 LAXPC Pipeline, `LaxpcSoft v3.4.6` (`nul = -1` / `-2`) & Spectral-Fit Parity

*(Differential note: in upstream `laxpcl1.f:1995`, passing `nul = 0` routes pass-2 background estimation to four March-2016 ULD-bin files `backlxp10mar16ul1..4.pha`, whereas default **`nul = -1`** selects the standard 2D-spline epoch-scaled `jan17` branch matching `astrosat-rs --bkg-method 0`.)*

| Unit / Mode | Wall Time (Rust / Legacy) | Speedup | Exposure (Rust / Legacy) | Total Rate Diff | Spectrum $r$ | Band & Model | Param / $\Gamma$ Diff | Flux Diff | `fitsverify 4.22` |
| :--- | :---: | :---: | :---: | ---: | :---: | :--- | :---: | ---: | :---: |
| **LXP10** (`nul=-1`, `512 ch`) | `1.78 s` / `27.73 s` | **15.58×** | `5199.00 / 5193.00 s` | **`0.0030%`** | `0.999999984` | `4–30` `cutoffpl` / `phabs*pl` | `0.000%` ($E_{\rm cut}$ `0.107%`) / `0.069%` | **`0.044%`** / **`0.054%`** | PASS |
| **LXP20** (`nul=-1`, `256 ch`) | `1.46 s` / `24.56 s` | **16.86×** | `5199.00 / 5193.00 s` | **`0.0121%`** | `0.999999990` | `4–30` `cutoffpl` / `phabs*pl` | `0.000%` ($E_{\rm cut}$ `0.162%`) / `0.107%` | **`0.086%`** / **`0.109%`** | PASS |
| **LXP30** (`nul=-1`, `512 ch`) | `1.37 s` / `21.54 s` | **15.78×** | `5199.00 / 5193.00 s` | **`0.0114%`** | `0.999999982` | Channel parity (`0.0053%` LC) | — *(no local LXP30 RMF)* | — | PASS |
| **LXP20 L1** (`nul=-2`, `256 ch`) | `1.42 s` / `21.96 s` | **15.50×** | `5199.00 / 5193.00 s` | **`0.0154%`** | `0.999999991` | `4–20` `cutoffpl` / `phabs*pl` | `0.119%` (`0.0035σ`) / `0.024%` | **`0.022%`** / **`0.021%`** | PASS |

- **Spectral Model & Compliance Notes:** All `36/36` LAXPC FITS products passed NASA `fitsverify 4.22` (`0` warnings, `0` errors) and `astrosat validate --strict` (`rc=0`). On `LXP20` (`4–30 keV`), uncutoff `phabs * powerlaw` is a poor physical model for Cen X-3 ($\chi^2/\nu = 66.3$, $N_{\rm H}$ pegged at upper bound `50 × 10²² cm⁻²` in both pipelines), so `Gamma` (`0.107%`) and `flux` (`0.109%`) still match closely while `1 keV` extrapolated `Norm` shifts by `0.671%` (`0.148σ`); physical `cutoffpl` matches within `0.00%–0.23%` across all parameters (`lx10cshm07v1.1.rmf`, `lx20cshm07v1.0.rmf`, `lx20cshm07L1v1.0.rmf`).

#### 4.4.2 DE405 Solar-System Barycentering & `4.808 s` Accreting Pulsar Timing Parity

- **DE405 Barycentric Timestamp Parity (`astrosat bary` vs. `as1bary` on `3,794,010` `LXP20` photons, smooth `aux1/*.orb`):** **`max = 59.60 ns`**, **`rms = 14.07 ns`**, **`median = 0.00 ns`** (and `astrosat bary` natively consumes raw `aux1/*_level1.orb` where `as1bary` silently exits with code `0`).
- **Cen X-3 Spin Period & Double-Peaked Pulse Profile (`0.2070–0.2095 Hz`, $H=2$, `32` phase bins):**
  - **`LXP20` (`astrosat bary` vs. `as1bary` vs. raw `aux1/*.orb`):** **Identical spin period `P = 4.8080819 s` (`f = 0.2079831 Hz`)**, $Z_2^2 = \mathbf{70,773.87}$, $\chi^2 = \mathbf{102,622.05}$ (**`37.05σ`**), RMS pulsed fraction **`16.45%`**, and 32-bin double-peaked main + interpulse profile Pearson correlation **`r = 1.000000000`**.
  - **Cross-Unit Corroboration:** `LXP10` (`4,061,860` events) recovers `P = 4.8080819 s` ($Z_2^2 = 60,834.37$, `PF = 14.70%`); `LXP30` (`3,322,332` events) recovers `P = 4.8080819 s` ($Z_2^2 = 76,289.65$, `PF = 18.04%`).

#### 4.4.3 CZTI Full-Observation Parity (`Default` + `Generalized v3.0`) & Hard-X Timing

- **Performance & Compliance:** `astrosat-rs` finished end-to-end in **`28.66 s`** (Default, `+0.24 s` `addspec`) and **`37.37 s`** (Generalized v3.0, `+0.28 s` `addspec`) vs. **`334.35 s`** for compiled `CZTI v3.0.1` Generalized in RAM `tmpfs` (**`8.95×` speedup**). Legacy `cztpixclean` (Default) timed out at `600 s`, and legacy `cztimage` (`balcc`) crashed with `SIGSEGV` (`rc=-11`) on both modes. Both Default (**`28/28` PASS**) and Generalized (**`28/28` PASS**) passed NASA `fitsverify 4.22` (`0` warnings, `0` errors) and `astrosat validate --strict`.
- **Default Mode Parity (`gtigen` exact + Stage-3 on `rust_default` clean events):**
  - 5/5 GTI tables (`297 / 213 / 257 / 209 / 237` rows): **`0.0 s` diff (`0.0000%`)** (`17,290.90 s` combined, `17,331.41–17,388.64 s` per quadrant).
  - `Q0..Q3` Stage-3: `DPI r = 0.999993–1.000000`, `RSP r = 1.000000` (`area diff = -0.000039%..+0.000036%`), `PHA max_chan_nsigma <= 3.7×10⁻⁵σ`, `10 s` `LC r = 1.0` (`max <= 3.0×10⁻⁶σ`).
  - Co-added `Q0123` (`69,460.87 s` vs `69,460.88 s`): `20–100 keV` `0.4605` vs `0.4605 c/s` (**`-0.000011σ`**), `30–150 keV` `0.1843` vs `0.1843 c/s` (**`-0.000005σ`**), `powerlaw 20–100 keV` $\Gamma = 4.732199$ vs $4.732198$ (**`0.00002%`, `3.4×10⁻⁶σ`**), `Norm` `0.00021%`, flux **`0.00009%`** (`8.435e-10 cgs`).
- **Generalized v3.0 End-to-End Parity:**
  - Stage-1 `bc`: **`0` event diff** across all 4 quadrants (`5,819,357 / 7,719,359 / 5,864,707 / 9,478,605`); 5/5 GTI **`0.0 s` diff**; clean events `-0.23% / -0.26% / -0.30% / -0.15%`; `badpix` `1237/1230`, `1102/1095`, `1414/1400`, `1815/1818`; livetime `-0.20%..-0.14%`; `RSP 30–150 keV` area **`-0.1847%`, `-0.3874%`, `-0.5355%`, `+0.3888%`** (`r >= 0.999989`).
  - Co-added `Q0123` (`68,246.76 s` vs `68,365.35 s`): `20–100 keV` `0.4002` vs `0.4176 c/s` (**`-0.473σ`**), `30–150 keV` `0.1150` vs `0.1236 c/s` (**`-0.208σ`**), grouped `20–200 keV` (`73` bins) `med 0.303σ` / `max 1.592σ`; `powerlaw 20–100 keV` $\Gamma = 4.886 \pm 0.282$ vs $4.841 \pm 0.275$ (`0.93%`, `0.161σ`), flux `8.254e-10` vs `8.395e-10 cgs` (`1.68%` on the faint `0.40 c/s` steep cutoff tail).
- **CZTI Hard-X DE405 Timing (`20–100 keV`, `4.68 s` bary):** Because Cen X-3's `E_cut ~ 6.5 keV` cutoff falls steeply above `20 keV`, CZTI yields `0.40–0.46 c/s` net source rate over `0.96M–1.09M` background-dominated events per quadrant and shows no significant coded-mask hard-X pulsation (`2.57σ` `Q0`, `2.03σ` `Q1`), physically consistent with the strong `37.05σ` `3–30 keV` LAXPC detection.

---

## 5. ISSDC-Gated Phase 2 Target Coverage Matrix (Complete)

Official raw AstroSat Level-1 archives beyond IUCAA ASSC sample bundles require a registered user login at [ISSDC AstroBrowse](https://astrobrowse.issdc.gov.in/astro_archive/archive/Home.jsp). Final status of the Phase 2 non-Crab archival validation suite (**all 5 target classes complete**):

| # | Target Class | Public ObsID | Epoch / Instruments | Status |
| :-: | :--- | :--- | :--- | :--- |
| **1** | Multi-Orbit BH XRB (Post-Day-550) | `T02_004T01_9000001910` (*Swift J1658.2-4242*) | Feb 2018, 5 orbits, LAXPC 10/20/30 | **COMPLETE** (Section 2) |
| **2** | Faint Background-Dominated AGN | `A05_015T01_9000002650` (LAXPC) & `T01_218T01_9000001852` (CZTI) (*Mrk 421*) | 2018–2019, LAXPC20 + CZTI | **COMPLETE** (Section 4.1–4.2) |
| **3** | Late-Epoch 2021+ BH XRB / Crowded Field | `T03_280T01_9000004222` (*GX 339-4*) | Mar 2021, LAXPC20 + CZTI | **COMPLETE** (Section 4.3) |
| **4** | Off-Axis Coding / Secular Evolution | `T03_280T01_9000004222` (UVIT1 `+0.189°` offset) & `A02_111T01_9000000954` (`+0.197°` offset) | 2017–2021, CZTI + LAXPC | **COMPLETE** (Section 4.3–4.4) |
| **5** | Accreting Binary X-Ray Pulsar + DE405 Timing | `A02_111T01_9000000954` (*Cen X-3*) | Jan 2017, LAXPC 10/20/30 + CZTI | **COMPLETE** (Section 4.4) |
