# Contributing to `astrosat-rs`

Thank you for your interest in contributing to `astrosat-rs`!

## Prerequisites & Toolchain

- **Rust MSRV**: `1.88` or newer (`rustup` via [https://rustup.rs](https://rustup.rs)) with `rustfmt` and `clippy`.
- **Zero External C/Fortran/CDN Policy**: `astrosat-rs` builds into a standalone pure-Rust binary with zero external C/C++/Fortran scientific libraries (`cfitsio`, `heasoft`, `glog`, `pil`, `gfortran`, OpenSSL) and zero external CDN URLs in `astrosat-ui` assets.

## Development & Verification Workflow

1. **Formatting & Strict Linting**
   ```bash
   cargo fmt --all --check
   cargo clippy --locked --workspace --all-targets -- -D warnings
   cargo doc --locked --workspace --no-deps
   ```
2. **Offline Unit & Integration Tests** (no external observation data required)
   ```bash
   cargo test --locked --workspace
   ```
3. **Real-Observation & Parity Tests** (optional, requires ISSDC sample data + CALDB + `fitsverify`)
   ```bash
   ASTROSAT_TEST_DATA=/path/to/astrosat/data FITSVERIFY_BIN=/path/to/fitsverify cargo test --locked --workspace
   ASTROSAT_TEST_DATA=/path/to/astrosat/data cargo test --locked -p astrosat-ui --test e2e_parity -- --include-ignored
   ```
4. **Synthetic Benchmark Smoke Check**
   ```bash
   cargo run --locked --release -p astrosat-bench -- --suite synth --threads 1 --iterations 1 --synth-events 1000 --czti-synth-events 4000 --laxpc-synth-frames 128
   ```

## Pull Request Guidelines

- Keep changes focused and well-tested; add unit or synthetic regression tests covering edge cases.
- Any modification to FITS output schemas must preserve `astrosat validate --strict` and NASA HEASARC `fitsverify` (`0` errors, `0` warnings) compliance.
- Any modification to numerical/scientific stages must preserve deterministic `--threads 1` vs `--threads N` output and document any intentional divergence from legacy reference behavior.
