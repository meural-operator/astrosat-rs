---
title: 'astrosat-rs: Pure-Rust Level-1 to Level-2 Data Reduction and Barycentric Timing Pipelines for AstroSat CZTI and LAXPC'
tags:
  - Rust
  - astronomy
  - astrophysics
  - AstroSat
  - X-ray astronomy
  - FITS
  - CZTI
  - LAXPC
  - barycentric correction
authors:
  - given-names: Ashish
    surname: Musale
    orcid: 0009-0007-4408-7688
    corresponding: true
    affiliation: 1
affiliations:
  - name: Defence Institute of Advanced Technology (DIAT), Pune, India
    index: 1
    ror: 05qpbfx18
date: 11 December 2026
bibliography: paper.bib
---

# Summary

AstroSat is India's first multi-wavelength space observatory, operated by the Indian Space Research Organisation (ISRO); its Large Area X-ray Proportional Counter (LAXPC) and Cadmium Zinc Telluride Imager (CZTI) span $3$–$200\,\mathrm{keV}$ [@Singh2014; @Agrawal2017; @Bhalerao2017]. Converting Level-1 Indian Space Science Data Centre (ISSDC) telemetry into Level-2 event lists, spectra, light curves, response matrices, coded-aperture sky maps (reconstructed from mask shadows), and barycentered timestamps (corrected to the Solar System's center of mass) normally chains C, C++, and Fortran tools under NASA's High Energy Astrophysics Software (HEASoft) suite [@HEASoft2014].

`astrosat-rs` is a dual-licensed (MIT/Apache-2.0) pure-Rust suite unifying CZTI and LAXPC reduction, barycentric correction, Flexible Image Transport System (FITS) I/O [@Pence2010; @FITSWorkingGroup2016] following Office of Guest Investigator Programs (OGIP) conventions, and an optional browser workbench (AstroSat Studio) in one executable without external C, C++, or Fortran toolchains or HEASoft.

# Statement of need

Archival AstroSat reduction chains three institutional suites: Inter-University Centre for Astronomy and Astrophysics (IUCAA) CZTI Pipeline v3.0.1 [@Bhalerao2017; @Ratheesh2021; @Vibhute2021], comprising 19 executables across three stages linked to CFITSIO [@Pence1999] and C++ `glog`; Tata Institute of Fundamental Research (TIFR) LaxpcSoft v3.4.6 [@Antia2017; @Antia2021; @Antia2022], centered on `laxpcl1.f` and `backshiftv3.f`; and NASA/IUCAA `as1bary` [@HEASoft2014]. Three limitations result:

- **Compiler fragility:** Under GNU Compiler Collection (GCC) 15.2.0, `cztimage` (CZTI imaging) crashes from omitted C++ `return` statements, and `laxpcl1.f` aborts on housekeeping filter (make-filter, MKF) headers from missing Fortran `FORMAT` commas.
- **Silent defects and singularities:** Audits in the repository's `audit/` directory found that `as1bary` exits with status 0 without barycentering raw ISRO orbits lacking cadence keywords and drops small non-zero `TIMEZERO` offsets; single-precision cancellation shifts CZTI energies up to $20.7\,\mathrm{keV}$ across gain bins; and unguarded spectral deadtime inversion in `laxpcl1.f` ($r / (1 - r\tau)$ for rate $r$, deadtime $\tau \approx 43\,\mu\mathrm{s}$) yields negative rates above $1/\tau \approx 23{,}256\,\mathrm{counts/s}$.
- **Workflow limits:** Legacy stages run single-threaded via intermediate files, require `preplaxbary` header patching on merged three-unit LAXPC files (Format A, units 10, 20, and 30) before `as1bary`, and rely on prompts without quick-look inspection or declarative recipes.

# State of the field

Institutional suites remain authoritative references for AstroSat analysts and pipeline re-implementations, but ship as tarballs of over 20 executables without embeddable libraries or Git workflows. Wrappers and pinned-toolchain containers neither expose libraries nor overcome file-staged execution across CZTI's 19 executables—taking hundreds of seconds on deep observations even on `tmpfs` in Generalized mode [@Ratheesh2021], adding cosmic-ray bunch cleaning over Default mode—while forcing private forks for bugs like a `cztpixclean` infinite loop under AstroSat's 2022 Calibration Database (CALDB). On `crates.io`, `fitsio` wraps CFITSIO, while read-oriented crates like `fitsrs` omit memory-mapped indexing and OGIP variable-length array (VLA) writing with `CHECKSUM`/`DATASUM` keywords. Pure-Rust FITS/OGIP I/O avoids C toolchains, and native barycentering handles raw orbits and Format A without `as1bary` or `preplaxbary`.

Downstream tools—Astropy [@Astropy2022], Stingray [@Huppenkothen2019] and Stingray 2 [@Bachetti2024], and XSPEC [@Arnaud1996]—consume Level-2 OGIP files rather than decoding telemetry, CALDB indices, or LAXPC B-spline backgrounds [@Antia2022]; `astrosat-rs` supplies those files. AstroSat's Soft X-ray Telescope (SXT), Ultraviolet Imaging Telescope (UVIT), CZTI polarimetry, and off-axis gamma-ray burst veto analysis are out of scope.

# Software design

`astrosat-rs` is a seven-crate Rust workspace (\autoref{fig:architecture}) whose offline continuous integration (CI) runs unit and synthetic suites on Linux, macOS, and Windows (archival and opt-in user-interface, UI, suites run locally). Six crates compile into one cross-platform executable (`astrosat`) combining the command-line interface (CLI) and AstroSat Studio, alongside `astrosat-bench`; the Linux `ldd` release audit confirms standard-library-only linkage (`libc`, `libm`, `libgcc_s`), while Linux/macOS CI rejects forbidden scientific and Transport Layer Security (TLS) shared libraries.

![Seven-crate `astrosat-rs` workspace showing external inputs, reusable library crates, frontends linked into `astrosat` alongside `astrosat-bench`, OGIP outputs (with Level-2 read-back for barycentering, stage resume, CLI, and Studio UI), and validation/downstream tools. Solid gray arrows show data flow; dashed amber connectors show invocation and embedding.](architecture.png){#fig:architecture width="100%"}

Four trade-offs shape the workspace:

- **Memory-mapped FITS/OGIP I/O:** `astrosat-fits` indexes FITS 3.0/4.0 files (`CONTINUE`, `CHECKSUM`, `DATASUM`, and `HIERARCH`) via read-only `memmap2` mappings (with full-read fallback), handles gzip via `flate2`, and writes OGIP tables. Workspace code has three `unsafe` blocks: two `mmap` calls (`astrosat-fits` and raw Jet Propulsion Laboratory, JPL, ephemerides) and one Windows-only OS randomness call for UI tokens. Trade-offs are POSIX `mmap` truncation sensitivity on uncompressed FITS and raw ephemerides (requiring distinct input/output paths while mappings remain open; writes are non-atomic), an AstroSat subset (32-bit VLA writing, 64-bit read-only; no ASCII `TABLE`, tile compression, or non-gnomonic WCS), and linear RAM scaling (52-thread `astrosat-bench` peak resident set size, RSS, $\approx 679\,\mathrm{MiB}$ on 2.4M Default Crab CZTI; $\approx 2.27\,\mathrm{GiB}$ on 28.5M single-orbit Crab LAXPC; deep Generalized CZTI RSS unmeasured).
- **Timing and barycentering:** `astrosat-core` handles AstroSat epochs, CALDB indexing, overridable leap seconds, Taylor orbit interpolation, and `rayon`-parallel barycentering via the 127-term Barycentric Dynamical Time minus Terrestrial Time ($\mathrm{TDB} - \mathrm{TT}$) series [@Fairhead1990], giving $< 100\,\mathrm{ns}$ accuracy and removing `as1bary`'s $\approx 31.6\,\mathrm{ns}$ daily linearization error. Binary JPL Development Ephemeris (DE200/405/421/430/440; non-DE405 parser-level, ignoring DE430t/440t `TT-TDB` tables) and NASA's High Energy Astrophysics Science Archive Research Center (HEASARC) FITS (`JPLEPH.405`/`JPLEPH.200`) files are supported; audited DE405/`JPLEPH.405` (real data) and `JPLEPH.200` (synthetic FK5; reverse ICRS-to-FK5 rotation for DE200 is unit-tested only) match `as1bary` to 64-bit floating-point (`f64`) limits ($\approx 29.8\,\mathrm{ns}$ per unit in the last place, ULP, at $\sim 2 \times 10^8\,\mathrm{s}$) under the same relativistic model (no planetary Shapiro delay, parallax, proper motion, or binary demodulation). The default analytical fallback ($4.15$–$8.28\,\mathrm{ms}$ root-mean-square, $< 10\,\mathrm{ms}$ peak) suits coarse timing only.
- **Deterministic parallel pipelines:** `astrosat-czti` and `astrosat-laxpc` parallelize via `rayon` over CZTI quadrants Q0–Q3 (16 modules each) and LAXPC units (10, 20, and 30) and orbits. Per-quadrant Wichmann–Hill dithering and deterministic Format A sorting yield thread-invariant payloads and bit-identical FITS outputs for repeated runs and `czti run` stage resume (except `DATE`, `FILENAME`, and `CHECKSUM` in CZTI event files; chained `datasel`-to-`clean` Generalized CLI runs diverge $0.20\%$–$0.58\%$ from stage ordering). Legacy fixes apply by default, except CZTI Generalized cleaning defaults small-bunch exclusion to $0.0\,\mathrm{s}$ (matching v3.0.1's `cztheavybunchclean` bug to avoid out-of-Good-Time-Interval, GTI, exposure bias), while the non-zero cut of @Ratheesh2021 is opt-in via Rust. For LAXPC deadtime, a hardcoded guard at $\ge 23{,}000\,\mathrm{counts/s}$ (nominal $\tau = 43\,\mu\mathrm{s}$, unscaled for custom `--deadtime`) avoids negative rates by discontinuously returning unscaled rates without warnings or quality flags in spectra or time bins.
- **Frontends and interoperability:** `astrosat-cli` drives reduction, barycentering, validation, and timing via TOML/JSON recipes and flags. Embedding AstroSat Studio (`astrosat-ui`, `tiny_http`) trades binary surface and a single-user local/SSH HTTP-only scope (no TLS) for zero-dependency inspection, jobs, and recipe export without Node.js or Python. Large datasets (telemetry, ephemerides, FITS CALDB masks/responses, LAXPC background spectra/B-spline models) stay external, while compact empirical calibration metadata (`backshiftv3.inp` epoch/peak tables, secular curves, CZTI boresight/LLD constants, default MKF rules) are compiled in. FITS exchange avoids language-binding coupling.

**Verification.** Audits compared `astrosat-rs` against `as1bary`, CZTI v3.0.1 (excluding `cztimage`, so no legacy imaging parity; sky imaging recovered an injected off-axis source within one `balcc` cell, $0.10^\circ$, and centered 2018 all-quadrant Crab FFT peaks, with `balcc` untested on 2018 Crab), and LaxpcSoft v3.4.6 (local `FORMAT`-comma fixes) across Crab (2016/2018), Swift J1658.2-4242 (LAXPC-only), GX 339-4, Mrk 421, and Cen X-3. All 149 release-suite (137 archival Crab, 12 synthetic) and over 230 archival FITS products pass HEASARC `fitsverify` 4.22 (0 errors/warnings), with 0 panics on 69 adversarial inputs/invocations. On smooth or cadence-normalized orbits (DE405/`JPLEPH.405`), `astrosat bary` matches `as1bary` within 0–2 `f64` ULPs ($\le 59.61\,\mathrm{ns}$, from rounding, evaluation order, and up to $\sim 1$ ULP of daily linearization; $0.00\,\mathrm{ns}$ differential leap-step residual, $29.80\,\mathrm{ns}$ max per event), while quantized MKF-derived `AstroSat.orb` timestamps differ up to $26\,\mu\mathrm{s}$ between interpolators.

Under matched GTIs on Crab (isolating integer-second legacy truncation), LAXPC shows zero event-count or channel discrepancies against LaxpcSoft; independent CZTI GTIs (matched MKF thresholds) match v3.0.1 to $0.0\,\mathrm{s}$ on all four CZTI sources. Forward-folded OGIP spectral fits (power-law, absorbed power-law, cutoff power-law via a Python response-matrix script normalizing $\sigma$ to single-observation uncertainties plus $2\%$ systematic floor; XSPEC and Stingray 2 were not run automatically) agree in slope within $0.35\%$ and flux within $0.21\%$ on LAXPC and CZTI Default spectra (using `astrosat-rs` or official 2018 Crab cleaned events where `cztpixclean` stalled, leaving Default Stage 1–2 cleaning spectrally unvalidated end-to-end). End-to-end Generalized runs match $20$–$100\,\mathrm{keV}$ and $30$–$150\,\mathrm{keV}$ rates within $0.66\sigma$ on all four CZTI sources (per-bin Poisson scatter up to $2.31\sigma$ from dithering) and slopes within $1.06\%$ ($\le 0.17\sigma$; $1.68\%$ flux on faint Cen X-3) on GX 339-4 and Cen X-3. External non-barycentered power-density analysis of `astrosat laxpc` events recovers Swift J1658.2-4242's $1.5625\,\mathrm{Hz}$ quasi-periodic oscillation (QPO) peak [@Jithesh2019]; barycentered timing reproduces `as1bary`'s Cen X-3 pulse profile ($r > 0.999999$) and ongoing Jodrell Bank Crab spin frequencies [@Lyne1993] with residuals of $+0.20\sigma$ (LAXPC), $+0.11\sigma$ (2018 CZTI), and $-2.47\sigma$ (2016 CZTI, $367\,\mathrm{s}$; in `README.md`).

**Performance.** In indicative single-run ($N = 1$, unquantified cache/jitter variance) timings on a 52-vCPU Linux host (GCC/Rust release builds, without 1-thread `astrosat-rs` baselines against single-threaded legacy tools), multi-threaded runs are $7.3\times$–$11.2\times$ faster than `as1bary` ($\approx 185{,}000$ events: $0.52\,\mathrm{s}$ `JPLEPH.405` and $0.80\,\mathrm{s}$ DE405 vs. $5.83\,\mathrm{s}$), $8.39\times$–$10.84\times$ faster than `tmpfs`-staged CZTI v3.0.1 Generalized runs (59–73M events: $34$–$74\,\mathrm{s}$ vs. $285$–$801\,\mathrm{s}$), and $3.4\times$–$16.9\times$ faster per unit than single-orbit LaxpcSoft v3.4.6 ($0.56$–$1.78\,\mathrm{s}$ vs. $2.13$–$27.73\,\mathrm{s}$). Separate `astrosat-bench` runs ($N = 1$, 1–52 threads) saturate near four threads at $1.38\times$ (2.4M Default CZTI) and $1.60\times$ (28.5M three-unit LAXPC)—peaking at $1.40\times$ and $1.75\times$ at 52 threads—from sequential FITS checkpoint writes and detector-count parallelism; isolating single-thread vs. multi-thread legacy gains requires 1-thread head-to-head and per-stage profiling.

# Research impact statement

`astrosat-rs` contributes to AstroSat workflows in three ways:

- **Compiler-resilient reproducibility:** A cross-platform binary, declarative recipes, and AstroSat Studio provide an auditable alternative as newer compilers break legacy C, C++, and Fortran sources, supplying OGIP-compliant Level-2 products for XSPEC, Stingray 2, and Astropy.
- **Public defect auditing:** Open audits document upstream edge-case failures in `as1bary`, CZTI v3.0.1, and LaxpcSoft v3.4.6 so analysts can guard against them even when retaining institutional pipelines.
- **Library modularity:** External adoption has not yet been reported; as early composability evidence, three Zenodo-archived, author-developed repositories reuse workspace crates: `xnav-india` [@Musale2026xnav] uses `astrosat-fits`, `astrosat-core`, and `astrosat-laxpc` for X-ray pulsar navigation, `bh-radar` [@Musale2026bhradar] uses `astrosat-fits` for FITS ingestion in spectral timing, and `daksha-sentinel` [@Musale2026daksha] uses `astrosat-fits` for CZTI GTI ingestion in transient analysis.

# AI usage disclosure

Generative AI (Google Antigravity with Gemini) assisted with drafting, editing, and reviewing `paper.md` and `paper.bib`. The author independently developed `astrosat-rs`, verified all metrics and citations against code and audits, and assumes full responsibility.

# Acknowledgements

This work uses public data, calibration archives, and specifications from ISRO's AstroSat mission, ISSDC, the CZTI Payload Operations Centre (IUCAA, TIFR, Physical Research Laboratory, and Vikram Sarabhai Space Centre), the TIFR LAXPC team, and HEASARC (`as1bary`, `fitsverify`, OGIP), as well as Crab radio ephemerides from Jodrell Bank.

# References
