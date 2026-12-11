# Limitations, Technical Caveats, and Calibration Scope

This document consolidates the implementation boundaries, numerical precision budgets, upstream legacy pipeline nuances, and calibration-override boundaries for `astrosat-rs`. For quantitative verification results and reproducible benchmarks, see [`docs/VERIFICATION.md`](VERIFICATION.md) and the full audit reports in [`audit/`](../audit/).

---

## 1. Scientific Scope Boundaries

`astrosat-rs` implements Level-1 to Level-2 reduction, Solar System barycentric correction, and OGIP FITS I/O for AstroSat's **CZTI** and **LAXPC** instruments. The following AstroSat instruments and specialized modes are explicitly out of scope:

- Soft X-ray Telescope (**SXT**), Ultraviolet Imaging Telescope (**UVIT**), and Scanning Sky Monitor (**SSM**).
- CZTI **Compton polarimetry** (double-event azimuthal scattering analysis) and **off-axis gamma-ray burst (GRB) veto-detector** spectroscopy/localization.

---

## 2. FITS I/O, Safety, and Memory Characteristics (`astrosat-fits`)

- **Supported FITS/OGIP subset:** Covers the AstroSat/OGIP binary-table and image subset (`CONTINUE` long strings, `HIERARCH`, canonical FITS 4.0 `CHECKSUM`/`DATASUM` per Seaman, Pence & Rots 2012, gzip via `flate2`, 2D/3D images, gnomonic `TAN` WCS, and 32-bit `P` variable-length array [VLA] writing). 64-bit `Q` VLA descriptors are read-only; ASCII `TABLE` extensions, tile-compressed images, and non-gnomonic WCS projections are not implemented.
- **`unsafe` inventory and `mmap` caveat:** The entire 7-crate workspace contains exactly three narrowly scoped `unsafe` blocks: two read-only `memmap2::Mmap::map` calls (in `astrosat-fits` for uncompressed FITS files and in `astrosat-core` for raw binary JPL DE ephemerides, both with `std::fs::read` fallbacks) and one Windows-only `BCryptGenRandom` call for AstroSat Studio bearer tokens. Under POSIX `mmap` semantics, externally truncating or overwriting an open mapped FITS or ephemeris file while it is in use can raise `SIGBUS`. Output writes are non-atomic; users should always write to distinct output paths rather than overwriting an open input file in place (or use `FitsFile::from_bytes` in library code).
- **Peak memory (RSS) scaling:** Pipeline stages buffer quadrant/unit event arrays in memory for deterministic sorting and zero-disk intermediate staging. On a 52-vCPU Linux host (`astrosat-bench`), 52-thread peak RSS is ~679 MiB on 2.4M-event Default Crab CZTI (`9000000406`) and ~2.27 GiB on 28.5M-event single-orbit Crab LAXPC (`9000000252`). Peak RSS for deep (>70M-event) Generalized CZTI observations has not yet been profiled in `astrosat-bench`.

---

## 3. Timing and Solar-System Barycentering (`astrosat-core`)

- **Floating-point ULP budget:** All event timestamps, GTI intervals, orbit records, and barycentric corrections use IEEE-754 `f64`. At AstroSat mission times ($\sim 2 \times 10^8\,\mathrm{s}$ since `2010-01-01 UTC`), one `f64` unit in the last place (ULP) is $2^{-25}\,\mathrm{s} \approx 29.80\,\mathrm{ns}$. Across audited smooth or cadence-normalized orbits (`DE405` / `JPLEPH.405`), `astrosat bary` agrees with `as1bary` within 0–2 `f64` ULPs ($\le 59.61\,\mathrm{ns}$ max; $0.00\,\mathrm{ns}$ differential leap-step residual; up to $\sim 1$ ULP attributable to `as1bary`'s $\approx 31.6\,\mathrm{ns}$ daily linearization of `TDB - TT` vs. `astrosat-core`'s direct 127-term Fairhead & Bretagnon 1990 series).
- **Relativistic model scope:** Matches HEASARC `as1bary` (Roemer delay, Solar gravitational Shapiro delay, and geocentric/topocentric Einstein delay via the 127-term `TDB - TT` series). Planetary Shapiro delays, stellar parallax, proper motion, and binary-pulsar orbital demodulation are not included.
- **Ephemeris coverage:**
  - `DE405` and HEASARC `JPLEPH.405`: audited end-to-end against `as1bary` on real Crab, Swift J1658.2-4242, and Cen X-3 observations.
  - `JPLEPH.200`: audited against `as1bary` on synthetic FK5 inputs; the reverse ICRS-to-FK5 rotation path for `DE200` is covered by unit tests only.
  - `DE421`, `DE430`, and `DE440`: supported at the binary JPL DE parser level; embedded `TT-TDB` tables in `DE430t`/`DE440t` are ignored in favor of the 127-term analytical `TDB - TT` series.
  - **Built-in analytical fallback:** When no JPL ephemeris file is supplied, the analytical Earth-orbit model yields $4.15$–$8.28\,\mathrm{ms}$ RMS ($< 10\,\mathrm{ms}$ peak) residuals and is intended strictly for coarse quick-look timing.
- **Orbit file quality:** Official smooth `aux1/*_level1.orb` orbit tables have smooth accelerations ($\max |\mathrm{d}^2X/\mathrm{d}t^2| \approx 10^{-3}\,\mathrm{m/s^2}$). By contrast, MKF-derived `AstroSat.orb` tables inherit $\sim 2.4\,\mathrm{km}$ telemetry quantization jitter, producing up to $\sim 26\,\mu\mathrm{s}$ differences across orbit interpolators; use `aux1/*.orb` whenever sub-microsecond pulsar timing is required.
- **Short-exposure Crab spin residual (`9000000406`):** On the 2016 CZTI Crab sample (`367 s` exposure), the Jodrell Bank Crab spin residual is $-2.47\sigma$ (compared with $+0.20\sigma$ on 2016 LAXPC and $+0.11\sigma$ on the `5,945 s` 2018 CZTI Crab observation `9000002432`). This wider residual is consistent with the coarse Fourier resolution ($\Delta\nu \approx 1/367\,\mathrm{s} \approx 2.7\,\mathrm{mHz}$) and lower photon counts of a 6-minute observation.

---

## 4. CZTI Pipeline Nuances (`astrosat-czti`)

- **Generalized small-bunch deadtime (`--small-bunch-time-det`):** In upstream `CZTI Pipeline v3.0.1`, `cztheavybunchclean.c:799` compares detector ID `bundet_small[i]` (`0..15`) instead of `buntime_small[i]` against `[tstart - 1.0, tstop]`, permanently disabling small-bunch (`< 15` events) deadtime. Applying `0.001 s` deadtime across full-orbit small bunches on noisy late-epoch orbits (where ~90% of bunches lie outside GTI while deadtime divides by GTI-only `EXPOSURE`) biases Generalized exposure/RSP effective area by `7.7%–13.0%` (observed on 2021 GX 339-4 `9000004222`). Therefore `astrosat-rs` defaults `small_bunch_time_det` to `0.0 s` for v3.0.1 parity, while exposing the published Ratheesh et al. (2021) non-zero cut directly via `--small-bunch-time-det`, TOML `czti.small_bunch_time_det`, AstroSat Studio, and the Rust API.
- **Chained CLI (`datasel` -> `clean`) vs. `czti run` stage ordering:** In `czti run --algo generalized` (matching official `CZTI v3.0.1` `cztpipeline`), `cztnoisypixclean` runs on pre-GTI `_bc.evt` events *before* `cztdatasel` GTI filtering so noisy-pixel statistics reflect the full observation. Passing an already GTI-filtered event file (carrying `GTITYPE`) into standalone `astrosat czti clean --algo generalized` runs noisy-pixel detection *after* `datasel`, which alters marginal pixel thresholds and diverges in clean event counts by `0.20%–0.58%`. `astrosat czti clean` detects `GTITYPE` in Generalized mode, emits a runtime warning explaining this difference, and directs users to pass pre-`datasel` `_bc.evt` with `--gti` or use `astrosat czti run` for exact parity.
- **Coded-aperture sky imaging (`balcc` and `fft`):** Legacy `cztimage` crashes (`SIGSEGV`) under GCC 15.2.0 due to upstream C++ undefined behavior—even after locally patching all 8 `-Wreturn-type` missing-return sites across its call tree (`utils.cpp:610`, `level2validation.cpp:141, 3413, 3419, 3970`, `ExpMap.cpp:578`, `Exposure.cpp:36`, `cztpixclean.cpp:913`). Consequently, pixel-by-pixel parity against legacy `cztimage` is unavailable under GCC 15.2.0. Instead, `astrosat czti image` is verified via planted synthetic off-axis source recovery (`(+2.40°, -1.80°)` recovered at `(+2.40°, -1.70°)` in `balcc` and `(+2.34°, -1.75°)` in `fft`) and real 2016/2018 Crab peak centering (`fft` centers all four 2018 Crab quadrants at `(240, 240)` with `SNR 11.0–20.9`; `balcc` centers the combined 2018 Crab image at `(30, 31)` [`0.10°`, `SNR = 6.77`] and `Q0` at `(30, 30)` [`SNR = 9.89`], with `Q2`/`Q3` within `0.10°` and `Q1` exhibiting a single-quadrant edge alias at `(0, 1)`).
- **Determinism and header timestamps:** Science data payloads, spectra, light curves, responses, images, and LAXPC/barycentric FITS files are bit-for-bit identical across thread counts (`--threads 1` vs. `16`) and `czti run` stage resume (`--entry-stage 2/3`). CZTI Level-2 event FITS files embed the wall-clock UTC `DATE` card, `FILENAME`, and corresponding `CHECKSUM`, so only those header cards differ across runs separated by >1 second.

---

## 5. LAXPC Deadtime Saturation Guard (`astrosat-laxpc`)

Legacy `laxpcl1.f` applies unguarded non-paralyzable deadtime inversion $r_{\mathrm{corr}} = r / (1 - r\tau)$ ($\tau \approx 43\,\mu\mathrm{s}$), which yields unphysical negative count rates whenever $r \ge 1/\tau \approx 23{,}256\,\mathrm{counts/s}$.

`astrosat-laxpc` enforces a dynamic saturation threshold scaled to the active deadtime parameter (`--deadtime`):
$$r_{\max}(\tau) = \frac{0.989}{\tau} \quad (= 23{,}000\,\mathrm{counts/s}\text{ at nominal }\tau = 43\,\mu\mathrm{s}).$$

When any spectrum or light-curve bin exceeds $r_{\max}(\tau)$:
1. A structured `LaxpcWarningKind::DeadtimeSaturated` runtime warning is emitted (both to stderr/logs and JSON job summaries).
2. **Spectra:** Uncorrected rates are written with `DEADAPP = F` and OGIP `QUALITY = 2` on all channels so downstream tools (`XSPEC`, `Sherpa`) flag or ignore the saturated spectrum instead of silently fitting uncorrected rates.
3. **Light curves:** Saturated time bins are written with `QUALITY = 2` and `RATE = ERROR = NaN`, and are excluded from the reported summary mean count rate.

Non-saturated spectra and light curves remain bit-for-bit identical to unflagged outputs.

---

## 6. Runtime-Overridable vs. Compiled-In Calibration Metadata

| Calibration Artifact | Override Mechanism | Requires Rebuild? |
| :--- | :--- | :---: |
| CZTI FITS CALDB (`BADPIX`, `LLD`, `ULD`, `GAINCOR`, `EBOUNDS`, `EFFAREA`, `MASK`, `PIXRESP`, `SHADOWLIB`, `TELDEF`) | `--caldb <DIR>` | No |
| LAXPC background spectra, 2D B-spline `.dat` models, `.channel`, `gaina8.dat`, `lxhv.dat`, `.rmf` | `--caldb <DIR>` / `--bkg-dir <DIR>` | No |
| LAXPC `backshiftv3.inp` epoch/30-keV peak catalog | Loaded from `--caldb` / `--bkg-dir` when present; built-in catalog used as fallback | No |
| CZTI MKF screening thresholds | `--mkf-thresholds <FILE>` or TOML `czti.mkf_thresholds` | No |
| UTC leap seconds & clock offset | `--leapsec <FILE>`, `--clock-offset <SEC>` | No |
| JPL Solar System ephemerides | `--ephem <FILE>` (`DE200/405/421/430/440`, `JPLEPH.405/200`) | No |
| LAXPC deadtime $\tau$ & CZTI small-bunch cut | `--deadtime <SEC>`, `--small-bunch-time-det <SEC>` | No |
| LAXPC secular background-scaling polynomials & LXP20 post-day-550 gain-offset advisory curve | Compiled-in Rust constants (`crates/astrosat-laxpc/src/background.rs`) | Yes |
| CZTI `radec2CZTI` boresight rotation constants & fallback LLD/MKF presets | Compiled-in Rust constants (`crates/astrosat-czti/src/`) | Yes |

---

## 7. AstroSat Studio Security Model (`astrosat-ui`)

AstroSat Studio (`astrosat ui`) is a single-user local or SSH-tunneled HTTP workbench built on `tiny_http` without embedded TLS. It binds to `127.0.0.1` by default. Non-loopback binds fail closed unless an explicit bind address is requested, generate a 256-bit OS-RNG bearer token (constant-time comparison), enforce `Host` header validation on all `/api/*` endpoints, validate `Origin` and `application/json` on `POST` requests, canonicalize file paths against `--data-dir` / `--allow-dir`, and cap concurrent background jobs.
