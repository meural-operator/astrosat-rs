## Summary

<!-- Briefly describe what this PR changes and why. -->

## Checklist

- [ ] `cargo fmt --all --check` passes
- [ ] `cargo clippy --locked --workspace --all-targets -- -D warnings` passes (`0` warnings)
- [ ] `cargo doc --locked --workspace --no-deps` builds cleanly
- [ ] `cargo test --locked --workspace` passes offline
- [ ] If observation data is available, `ASTROSAT_TEST_DATA=... cargo test --locked --workspace` passes
- [ ] If FITS output schemas changed, `astrosat validate --strict` and NASA `fitsverify` report `0` errors and `0` warnings
- [ ] Zero external C/C++/Fortran/OpenSSL runtime dependencies or external CDN URLs introduced
