# Changelog

All notable changes to `astrosat-rs` will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.1.0] - 2026-11-29

### Added
- **7-crate pure-Rust workspace**: `astrosat-fits`, `astrosat-core`, `astrosat-czti`, `astrosat-laxpc`, `astrosat-ui`, `astrosat-cli`, and `astrosat-bench`.
- **FITS 4.0 & OGIP engine (`astrosat-fits`)**: Memory-mapped FITS reader/writer, `CONTINUE` long strings, `HIERARCH` keyword read/write, transparent `flate2` gzip decompression, `DATASUM`/`CHECKSUM`, `P32`/`Q64` variable-length heap reading, and OGIP `GTI`/`SPECTRUM`/`LIGHTCURVE`/`MATRIX`/`EBOUNDS`/`ORBIT` builders + strict validator.
- **Timing & Solar System barycentering (`astrosat-core`)**: Embedded `tai-utc.dat` leap-second table plus optional `--leapsec`, `--clock-offset`/`--clock-file`, `--assume-utc`, CZTI & LAXPC `.tct` interpolation, `GtiSet` / `MkfTable`, 3-point Taylor orbit interpolation, analytical ephemeris, and `memmap2`-backed JPL DE200/405/421/430 (raw binary & HEASARC FITS `JPLEPH.*`) barycentric engine.
- **CZTI L1 -> L2 pipeline (`astrosat-czti`)**: Full 3-stage `rayon`-parallelized reduction (`science2event`, `bunchclean`, `pha2energy`, `gtigen`, `gaas`, `datasel`, `default` & `generalized` v3.0 noise cleaning, `evtencor`, `evtclean`, `flagbadpix`, `dpigen`, `balcc`/`fft` imaging, `bindata`/`.rsp`, `addspec`), L2-only `--entry-stage 2|3` resume, `NCOMPAT` preservation, `--write-double-evt`, `--transients` MKF preset, and collimator cutoff warnings.
- **LAXPC L1 -> L2 pipeline (`astrosat-laxpc`)**: Multi-unit `rayon`-parallelized Format A & Format B reduction (`frames`, `ea`, `bb`, `gti`, `products`, `background`), MKF glitch filtering, graceful missing-unit handling (`units=ALL`) for post-2018 LAXPC20-only archives, epoch-aware `ChannelMap::from_caldb_for_day`, `nul = -2` Layer-1 background scaling, `SE` substitution, `BackgroundCatalog`, `*_corr.lcsr` output, `je = -1` Earth occultation, and HV-jump / bad-MKF / angular-offset diagnostics.
- **AstroSat Studio (`astrosat-ui`)**: Embedded 100% offline web workbench (`astrosat ui`) with canonical `--data-dir` / `--allow-dir` path containment, bearer-token authentication for non-loopback `--host`, `Host`/`Origin` + JSON CSRF validation, bounded job concurrency, generic ObsID auto-discovery, live CLI/TOML round-trip, interactive plots, 2D WCS imaging, $Z_n^2$ pulse alignment, and FITS inspector.
- **Unified CLI & Benchmark Suite (`astrosat-cli`, `astrosat-bench`)**: 29 named subcommands (27 leaf commands across 7 top-level groups) with `--threads`, `--json`, `--config`, plus reproducible `--suite synth` and real-dataset benchmarks.
