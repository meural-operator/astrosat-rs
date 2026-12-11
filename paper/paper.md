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
date: 12 December 2026
bibliography: paper.bib
---

# Summary

AstroSat is India's first multi-wavelength space observatory, operated by the Indian Space Research Organisation (ISRO); its Large Area X-ray Proportional Counter (LAXPC) and Cadmium Zinc Telluride Imager (CZTI) cover $3$–$200\,\mathrm{keV}$ [@Singh2014; @Agrawal2017; @Bhalerao2017]. Reducing Level-1 Indian Space Science Data Centre (ISSDC) telemetry into Level-2 events, spectra, light curves, responses, coded-aperture sky maps, and Solar System barycentered timestamps normally chains legacy C, C++, and Fortran tools under NASA's HEASoft [@HEASoft2014].

`astrosat-rs` is a dual-licensed (MIT/Apache-2.0) pure-Rust workspace unifying CZTI and LAXPC reduction, barycentric timing, Office of Guest Investigator Programs (OGIP) Flexible Image Transport System (FITS) I/O [@Pence2010; @FITSWorkingGroup2016], and an embedded browser workbench (AstroSat Studio) in one binary without C/C++/Fortran toolchains or HEASoft.

# Statement of need

Archival AstroSat reduction chains three institutional suites: Inter-University Centre for Astronomy and Astrophysics (IUCAA) CZTI Pipeline v3.0.1 [@Bhalerao2017; @Ratheesh2021; @Vibhute2021] (19 executables linked to CFITSIO [@Pence1999] and `glog`), Tata Institute of Fundamental Research (TIFR) LaxpcSoft v3.4.6 [@Antia2017; @Antia2021; @Antia2022], and NASA/IUCAA `as1bary` [@HEASoft2014]. Three barriers result:

- **Compiler fragility:** Under GNU Compiler Collection (GCC) 15.2.0, missing C++ `return` statements segfault `cztimage` and turn `cztpixclean` into an `-O2` infinite loop, while `laxpcl1.f` aborts on housekeeping filter (MKF) headers from missing Fortran `FORMAT` commas.
- **Silent defects and singularities:** Audits (`audit/`) show `as1bary` exits 0 without barycentering raw orbits lacking cadence keywords and drops small `TIMEZERO` offsets; single-precision cancellation shifts CZTI energies up to $20.7\,\mathrm{keV}$; and unguarded LAXPC deadtime inversion ($r/(1 - r\tau)$, $\tau \approx 43\,\mu\mathrm{s}$) yields negative rates above $1/\tau \approx 23{,}256\,\mathrm{counts/s}$.
- **Workflow overhead:** Legacy pipelines run single-threaded via disk-staged files across 19 CZTI executables, require manual `preplaxbary` patching on merged three-unit LAXPC files (Format A), and rely on interactive prompts without declarative recipes.

# State of the field

Institutional suites remain authoritative calibration references but ship as tarballs without embeddable libraries or continuous integration (CI). Containers neither expose libraries nor eliminate disk-staged I/O across CZTI's 19 executables, and force private patches for upstream bugs. On `crates.io`, `fitsio` wraps CFITSIO, while read-oriented pure-Rust crates like `fitsrs` omit memory-mapped indexing and OGIP variable-length array (VLA) writing with canonical `CHECKSUM`/`DATASUM`.

Downstream packages—Astropy [@Astropy2022], Stingray and Stingray 2 [@Huppenkothen2019; @Bachetti2024], and XSPEC [@Arnaud1996]—consume Level-2 OGIP files rather than decoding telemetry, Calibration Database (CALDB) indices, or LAXPC B-spline backgrounds [@Antia2022]; `astrosat-rs` supplies those files. Soft X-ray and ultraviolet telescopes, the Scanning Sky Monitor, CZTI polarimetry, and off-axis gamma-ray burst veto analysis are out of scope.

# Software design

`astrosat-rs` is a seven-crate Rust workspace (\autoref{fig:architecture}) tested on Linux, macOS, and Windows CI. Six crates compile into `astrosat` alongside `astrosat-bench`, with standard-library-only linkage (`libc`, `libm`, `libgcc_s`) and three `unsafe` blocks (two read-only `memmap2` mappings and one Windows OS-RNG call).

![Seven-crate `astrosat-rs` workspace showing external inputs, reusable library crates, frontends linked into `astrosat` alongside `astrosat-bench`, OGIP outputs (with Level-2 read-back for barycentering, stage resume, CLI, and Studio UI), automated validation tools, and downstream OGIP consumers.](architecture.png){#fig:architecture width="100%"}

Four design choices structure the workspace (precision budgets and caveats live in `docs/LIMITATIONS.md`):

- **FITS/OGIP I/O (`astrosat-fits`):** Indexes FITS 3.0/4.0 files (`CONTINUE`, `HIERARCH`, gzip) via read-only `memmap2` mappings, writes OGIP spectra, light curves, Good Time Intervals (GTIs), and VLA responses, and emits canonical `CHECKSUM`/`DATASUM` strings matching `fitsverify` and Astropy.
- **Timing and barycentering (`astrosat-core`):** Implements AstroSat epochs, CALDB indexing, Taylor orbit interpolation, and `rayon`-parallel barycentering using the 127-term $\mathrm{TDB} - \mathrm{TT}$ series [@Fairhead1990] with JPL binary (`DE200/405/421/430/440`), FITS (`JPLEPH.405/200`), or coarse analytical ephemerides, removing `as1bary`'s $\approx 31.6\,\mathrm{ns}$ daily linearization error and raw-orbit/`TIMEZERO` defects.
- **Deterministic parallel pipelines (`astrosat-czti`, `astrosat-laxpc`):** `rayon` parallelism over CZTI quadrants and LAXPC units/orbits yields thread-invariant, bit-identical outputs across runs and `czti run` resume. CZTI Generalized cleaning defaults small-bunch deadtime to $0.0\,\mathrm{s}$ for v3.0.1 parity while exposing the @Ratheesh2021 cut via `--small-bunch-time-det`, TOML config, and Studio UI; `czti clean --algo generalized` warns on post-`datasel` input ($0.20\%$–$0.58\%$ divergence vs. `czti run`). `astrosat-laxpc` guards deadtime dynamically at $0.989/\tau$ ($23{,}000\,\mathrm{counts/s}$ at $\tau = 43\,\mu\mathrm{s}$), warning and flagging saturated spectra (`QUALITY = 2`, `DEADAPP = F`) and light-curve bins (`QUALITY = 2`, `RATE`/`ERROR` = `NaN`).
- **Frontends and runtime calibration (`astrosat-cli`, `astrosat-ui`, `astrosat-bench`):** Declarative TOML/JSON recipes, CLI subcommands, and AstroSat Studio (embedded single-user HTTP UI) require no Node.js or Python. External CALDB FITS tables, LAXPC background/gain/B-spline files (`backshiftv3.inp` included), MKF thresholds, leap seconds, and ephemerides are runtime-overridable without rebuilding; only compact fallback polynomials and boresight constants are compiled in (`docs/LIMITATIONS.md`).

**Verification.** Automated interoperability (`verification/check_downstream_interop.py`) verifies 47 real Level-2 FITS files in `fitsverify` 4.22 (0 errors/warnings; alongside >380 audited outputs and 0 panics on 69 adversarial inputs), `Astropy` 8.0.3 (`checksum=True`, `verify("exception")`, WCS maps, VLA responses), and `Stingray` 2.3.2 (recovering the $29.65625\,\mathrm{Hz}$ Crab spin peak, Leahy power $2509.05$, from 25.8M barycentered LAXPC Format A events).

Across five archival targets (Crab 2016/2018, Swift J1658.2-4242, Mrk 421, GX 339-4, Cen X-3; `docs/VERIFICATION.md`), DE405/`JPLEPH.405` timestamps match `as1bary` within $0$–$2$ `f64` units in the last place ($\le 59.61\,\mathrm{ns}$), reproducing Cen X-3's $4.8080819\,\mathrm{s}$ pulse profile ($r > 0.999999$), Swift J1658.2-4242's $1.5625\,\mathrm{Hz}$ quasi-periodic oscillation [@Jithesh2019], and Jodrell Bank Crab spin frequencies [@Lyne1993] ($+0.20\sigma$ LAXPC, $+0.11\sigma$ 2018 CZTI, $-2.47\sigma$ on the $367\,\mathrm{s}$ 2016 CZTI exposure). Forward-folded OGIP fits match LaxpcSoft and CZTI Stage 3 within $0.35\%$ in slope and $0.21\%$ in flux. Patching GCC 15's missing returns in `cztpixclean` yields end-to-end Default Stage 1–2–3 parity on 2016 Crab (16,383/16,384 bad-pixel flags identical; co-added $30$–$150\,\mathrm{keV}$ slope within $0.91\%$, $0.22\sigma$, flux $0.225\%$). End-to-end Generalized runs agree within $0.66\sigma$ on $20$–$100$ and $30$–$150\,\mathrm{keV}$ rates across all four CZTI targets and within $1.06\%$ ($\le 0.17\sigma$) in slope on GX 339-4 and Cen X-3. Because `cztimage` still segfaults under GCC 15 even after patching missing returns, sky imaging is verified via synthetic off-axis injection ($0.10^\circ$ `balcc` accuracy) and 2018 Crab centering (`fft` all quadrants at `(240, 240)`, signal-to-noise ratio $11.0$–$20.9$; `balcc` combined peak within $0.10^\circ$, signal-to-noise ratio $6.77$, with a Q1 edge alias).

**Performance.** Controlled warm-cache benchmarks ($N = 5$, `/tmp`, 52-vCPU Linux host; median [min–max]; `docs/VERIFICATION.md`) decompose 1-thread architectural gains from 4-thread parallelism. On 2.40M-event Generalized CZTI, eliminating disk-staged intermediates across 18 executables gives $5.45\times$ speedup at 1 thread ($8.44\,\mathrm{s}$ [$8.25$–$12.15\,\mathrm{s}$] vs. $46.00\,\mathrm{s}$ [$45.03$–$54.07\,\mathrm{s}$], excluding crashed `cztimage`) and $7.23\times$ at 4 threads ($6.36\,\mathrm{s}$ [$6.22$–$6.66\,\mathrm{s}$], including `balcc`; 59–73M archival runs reach $8.39\times$–$10.84\times$). Single-unit LAXPC is I/O-bound ($1.82\,\mathrm{s}$ 1T / $1.67\,\mathrm{s}$ 4T vs. $1.94\,\mathrm{s}$ `laxpcl1.e`), while three-unit Format A+B scales $2.32\times$ ($7.70\,\mathrm{s}$ to $3.33\,\mathrm{s}$). On `JPLEPH.405` barycentering, `as1bary` is faster at 1–4 threads ($0.30\,\mathrm{s}$ vs. $0.42\,\mathrm{s}$ at 185k events; $3.36\,\mathrm{s}$ vs. $5.31\,\mathrm{s}$ at 8.94M events, $4.74\times$ 4T scaling) because it linearizes $\mathrm{TDB} - \mathrm{TT}$ daily instead of evaluating all 127 terms per photon.

# Research impact statement

`astrosat-rs` supports AstroSat analysis through:

- **Compiler-resilient reproducibility:** One binary, declarative recipes, and AstroSat Studio provide an auditable alternative to fragile legacy toolchains, producing OGIP files verified with `fitsverify`, Astropy, and Stingray 2 for XSPEC workflows.
- **Public defect auditing:** Open reports document upstream bugs in `as1bary`, CZTI v3.0.1, and LaxpcSoft v3.4.6 so analysts can guard against them even when retaining institutional pipelines.
- **Library modularity:** External adoption has not yet been reported; workspace crates are reused internally across author-developed X-ray pulsar navigation, spectral-timing, and transient-analysis projects.

# AI usage disclosure

Generative AI (Google Antigravity with Gemini) assisted with code implementation and refactoring, verification and benchmark scripting, and drafting and editing `paper.md` and `paper.bib`. The author directed the architecture, audited all code, verified all parity checks and benchmarks, and assumes full responsibility.

# Acknowledgements

This work uses public archives and specifications from ISRO's AstroSat mission, ISSDC, the CZTI Payload Operations Centre (IUCAA, TIFR, Physical Research Laboratory, and Vikram Sarabhai Space Centre), the TIFR LAXPC team, HEASARC (`as1bary`, `fitsverify`, OGIP), and Jodrell Bank Crab ephemerides.

# References
