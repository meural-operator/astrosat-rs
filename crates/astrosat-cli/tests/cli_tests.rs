//! Unit and integration tests for `astrosat-cli` (CLI tree, config parser, inspect,
//! validate, timing periodicity, and help output across all subcommands).

use std::process::Command;

use astrosat_core::time::ASTROSAT_MJDREFI;
use astrosat_fits::{build_gti_hdu, write_fits, BinTableBuilder, FitsFile, Hdu, OgipMeta};
use tempfile::tempdir;

fn astrosat_bin() -> &'static str {
    env!("CARGO_BIN_EXE_astrosat")
}

#[test]
fn help_succeeds_for_every_subcommand() {
    let subcommands: &[&[&str]] = &[
        &["--help"],
        &["czti", "--help"],
        &["czti", "run", "--help"],
        &["czti", "decode", "--help"],
        &["czti", "bunchclean", "--help"],
        &["czti", "pha2energy", "--help"],
        &["czti", "gtigen", "--help"],
        &["czti", "gaas", "--help"],
        &["czti", "datasel", "--help"],
        &["czti", "clean", "--help"],
        &["czti", "evtencor", "--help"],
        &["czti", "evtclean", "--help"],
        &["czti", "dpigen", "--help"],
        &["czti", "image", "--help"],
        &["czti", "bindata", "--help"],
        &["czti", "addspec", "--help"],
        &["czti", "flagbadpix", "--help"],
        &["laxpc", "--help"],
        &["laxpc", "run", "--help"],
        &["laxpc", "decode", "--help"],
        &["laxpc", "gtigen", "--help"],
        &["laxpc", "lightcurve", "--help"],
        &["laxpc", "spectrum", "--help"],
        &["laxpc", "backshift", "--help"],
        &["laxpc", "orbit", "--help"],
        &["bary", "--help"],
        &["inspect", "--help"],
        &["validate", "--help"],
        &["timing", "--help"],
        &["ui", "--help"],
    ];

    for args in subcommands {
        let out = Command::new(astrosat_bin())
            .args(*args)
            .output()
            .expect("failed to execute astrosat binary");
        assert!(
            out.status.success(),
            "`astrosat {}` failed: {}",
            args.join(" "),
            String::from_utf8_lossy(&out.stderr)
        );
        let stdout = String::from_utf8_lossy(&out.stdout);
        assert!(
            stdout.contains("Usage:"),
            "`astrosat {}` missing Usage block",
            args.join(" ")
        );
    }
}

#[test]
fn inspect_validate_and_timing_on_synthetic_pulsar_fits() {
    let dir = tempdir().unwrap();
    let fits_path = dir.path().join("pulsar_test.fits");

    // Generate 2000 events modulated at 29.66 Hz over 200 seconds
    let freq_true = 29.66_f64;
    let t0 = 190_000_000.0_f64;
    let mut times = Vec::with_capacity(2000);
    let mut chans = Vec::with_capacity(2000);
    for i in 0..2000 {
        let dt_coarse = (i as f64) * 0.1;
        // Concentrate photons near phase 0.25 (pulsed)
        let cycle = (dt_coarse * freq_true).floor();
        let phase_offset = if i % 4 == 0 {
            ((i as f64) * 0.37) % 1.0
        } else {
            0.25 + 0.04 * (((i % 11) as f64) - 5.0) / 5.0
        };
        times.push(t0 + (cycle + phase_offset) / freq_true);
        chans.push((i % 256) as i16);
    }
    times.sort_by(f64::total_cmp);

    let meta = OgipMeta {
        instrume: "LAXPC".into(),
        detnam: Some("LX10".into()),
        object: Some("CRAB_SYNTH".into()),
        ra_obj: Some(83.6331),
        dec_obj: Some(22.0145),
        tstart: t0,
        tstop: t0 + 200.0,
        exposure: 200.0,
        mjdrefi: ASTROSAT_MJDREFI,
        mjdreff: 0.0,
        timesys: "TDB".into(),
        timeref: "SOLARSYSTEM".into(),
        ..Default::default()
    };

    let mut primary = Hdu::empty_primary();
    astrosat_fits::apply_ogip_meta(&mut primary.header, &meta);
    let mut ev = BinTableBuilder::new("EVENTS")
        .add_f64("TIME", Some("s"), times)
        .add_i16("CHANNEL", Some("chan"), chans)
        .build()
        .unwrap();
    astrosat_fits::apply_ogip_meta(&mut ev.header, &meta);
    let gti = build_gti_hdu("GTI", &[t0], &[t0 + 200.0], &meta).unwrap();

    write_fits(&fits_path, &mut [primary, ev, gti], true).unwrap();

    // 1. `astrosat --json inspect --full`
    let insp = Command::new(astrosat_bin())
        .args(["--json", "inspect", "--full", fits_path.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(
        insp.status.success(),
        "inspect failed: {}",
        String::from_utf8_lossy(&insp.stderr)
    );
    let insp_json: serde_json::Value = serde_json::from_slice(&insp.stdout).unwrap();
    assert_eq!(insp_json["files"][0]["health"]["all_checksums_ok"], true);
    assert_eq!(insp_json["files"][0]["health"]["total_events"], 2000);

    // 2. `astrosat --json validate --strict`
    let val = Command::new(astrosat_bin())
        .args([
            "--json",
            "validate",
            "--strict",
            fits_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        val.status.success(),
        "validate --strict failed: {} / {}",
        String::from_utf8_lossy(&val.stdout),
        String::from_utf8_lossy(&val.stderr)
    );
    let val_json: serde_json::Value = serde_json::from_slice(&val.stdout).unwrap();
    assert_eq!(val_json["passed"], true);
    assert_eq!(val_json["total_errors"], 0);

    // 3. `astrosat --threads 2 --json timing`
    let tim = Command::new(astrosat_bin())
        .args([
            "--threads",
            "2",
            "--json",
            "timing",
            fits_path.to_str().unwrap(),
            "--freq",
            "29.66",
            "--search-span",
            "0.02",
            "--harmonics",
            "2",
            "--nbins",
            "32",
        ])
        .output()
        .unwrap();
    assert!(
        tim.status.success(),
        "timing failed: {}",
        String::from_utf8_lossy(&tim.stderr)
    );
    let tim_json: serde_json::Value = serde_json::from_slice(&tim.stdout).unwrap();
    let best_f = tim_json["best_freq_hz"].as_f64().unwrap();
    let z2 = tim_json["max_z2_n"].as_f64().unwrap();
    assert!((best_f - freq_true).abs() < 0.005, "best_f={best_f}");
    assert!(z2 > 100.0, "expected strong pulsar Z^2_2, got {z2}");
}

#[test]
fn config_toml_and_json_work_with_cli() {
    let dir = tempdir().unwrap();
    let toml_path = dir.path().join("cfg.toml");
    std::fs::write(
        &toml_path,
        r#"
# AstroSat CLI config test
threads = 2

[timing]
freq_hz = 29.66
harmonics = 2
nbins = 16
"#,
    )
    .unwrap();

    // Verify --config loads cleanly even with inspect --help or validate
    let fits_path = dir.path().join("tiny.fits");
    let p = Hdu::empty_primary();
    let g = build_gti_hdu("GTI", &[100.0], &[200.0], &OgipMeta::default()).unwrap();
    write_fits(&fits_path, &mut [p, g], true).unwrap();

    let out = Command::new(astrosat_bin())
        .args([
            "--config",
            toml_path.to_str().unwrap(),
            "--json",
            "validate",
            fits_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(out.status.success());
}

#[test]
fn bary_command_corrects_events_and_passes_validate() {
    use astrosat_core::time::mjd_utc_to_astrosat_utc;
    use astrosat_fits::build_orbit_hdu;

    let dir = tempdir().unwrap();
    let orb_path = dir.path().join("test.orb");
    let in_evt = dir.path().join("evt.fits");
    let out_evt = dir.path().join("evt_bary.fits");

    let t0 = mjd_utc_to_astrosat_utc(57394.0);
    let r_km = 7028.0_f64;
    let v_kms = 7.53_f64;
    let omega = v_kms / r_km;
    let mut times = Vec::new();
    let mut pos = Vec::new();
    let mut vel = Vec::new();
    for i in 0..30 {
        let dt = (i as f64) * 10.0;
        let th = omega * dt;
        times.push(t0 + dt);
        pos.push([r_km * th.cos(), r_km * th.sin(), 0.0]);
        vel.push([-v_kms * th.sin(), v_kms * th.cos(), 0.0]);
    }
    let meta = OgipMeta {
        instrume: "LAXPC".into(),
        ra_obj: Some(83.6331),
        dec_obj: Some(22.0145),
        tstart: t0,
        tstop: t0 + 200.0,
        exposure: 200.0,
        ..Default::default()
    };
    let orb_hdu = build_orbit_hdu(&times, &pos, &vel, &meta).unwrap();
    write_fits(&orb_path, &mut [Hdu::empty_primary(), orb_hdu], true).unwrap();

    let mut ev = BinTableBuilder::new("EVENTS")
        .add_f64("TIME", Some("s"), vec![t0 + 10.0, t0 + 50.0, t0 + 100.0])
        .add_i16("CHANNEL", None, vec![10, 20, 30])
        .build()
        .unwrap();
    astrosat_fits::apply_ogip_meta(&mut ev.header, &meta);
    let gti = build_gti_hdu("GTI", &[t0 + 10.0], &[t0 + 100.0], &meta).unwrap();
    write_fits(&in_evt, &mut [Hdu::empty_primary(), ev, gti], true).unwrap();

    let out = Command::new(astrosat_bin())
        .args([
            "--json",
            "bary",
            in_evt.to_str().unwrap(),
            "-o",
            out_evt.to_str().unwrap(),
            "--orbit",
            orb_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "bary failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let j: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(j["events_corrected"], 3);
    assert_eq!(j["gti_rows_corrected"], 1);
    assert_eq!(j["plephem"], "ASTROSAT-ANALYTICAL");

    let val = Command::new(astrosat_bin())
        .args(["validate", "--strict", out_evt.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(val.status.success());
}

#[test]
fn validate_returns_nonzero_on_invalid_file() {
    let dir = tempdir().unwrap();
    let bad = dir.path().join("bad.fits");
    std::fs::write(&bad, b"NOT_A_FITS_FILE").unwrap();

    let out = Command::new(astrosat_bin())
        .args(["--json", "validate", bad.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(!out.status.success());
    let j: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(j["passed"], false);
    assert!(j["total_errors"].as_u64().unwrap() >= 1);
}

#[test]
fn cli_defaults_symmetrically_override_config_and_energy_range_requires_caldb() {
    use astrosat_core::time::mjd_utc_to_astrosat_utc;
    use astrosat_fits::build_orbit_hdu;

    let dir = tempdir().unwrap();
    let cfg_path = dir.path().join("override.toml");
    std::fs::write(
        &cfg_path,
        r#"
[bary]
frame = "fk5"
ephemeris = "/nonexistent/de405"
write_checksums = false

[timing]
fdot = 1.0e-5
harmonics = 4
nbins = 16
"#,
    )
    .unwrap();

    let orb_path = dir.path().join("test.orb");
    let in_evt = dir.path().join("evt.fits");
    let out_evt = dir.path().join("evt_bary.fits");

    let t0 = mjd_utc_to_astrosat_utc(57394.0);
    let mut times = Vec::new();
    let mut pos = Vec::new();
    let mut vel = Vec::new();
    for i in 0..10 {
        times.push(t0 + (i as f64) * 10.0);
        pos.push([7028.0, 0.0, 0.0]);
        vel.push([0.0, 7.53, 0.0]);
    }
    let meta = OgipMeta {
        instrume: "LAXPC".into(),
        ra_obj: Some(83.6331),
        dec_obj: Some(22.0145),
        tstart: t0,
        tstop: t0 + 90.0,
        exposure: 90.0,
        ..Default::default()
    };
    let orb_hdu = build_orbit_hdu(&times, &pos, &vel, &meta).unwrap();
    write_fits(&orb_path, &mut [Hdu::empty_primary(), orb_hdu], true).unwrap();

    let ev_times: Vec<f64> = (0..16).map(|i| t0 + (i as f64) * 0.1).collect();
    let chans: Vec<i16> = vec![10; 16];
    let mut ev = BinTableBuilder::new("EVENTS")
        .add_f64("TIME", Some("s"), ev_times)
        .add_i16("CHANNEL", None, chans)
        .build()
        .unwrap();
    astrosat_fits::apply_ogip_meta(&mut ev.header, &meta);
    let gti = build_gti_hdu("GTI", &[t0], &[t0 + 90.0], &meta).unwrap();
    write_fits(&in_evt, &mut [Hdu::empty_primary(), ev, gti], true).unwrap();

    // Explicitly passing CLI defaults (--frame icrs, --ephem analytical, --checksum) must override config!
    let bary_out = Command::new(astrosat_bin())
        .args([
            "--config",
            cfg_path.to_str().unwrap(),
            "--json",
            "bary",
            in_evt.to_str().unwrap(),
            "-o",
            out_evt.to_str().unwrap(),
            "--orbit",
            orb_path.to_str().unwrap(),
            "--frame",
            "icrs",
            "--ephem",
            "analytical",
            "--checksum",
        ])
        .output()
        .unwrap();
    assert!(
        bary_out.status.success(),
        "bary override failed: {}",
        String::from_utf8_lossy(&bary_out.stderr)
    );
    let bj: serde_json::Value = serde_json::from_slice(&bary_out.stdout).unwrap();
    assert_eq!(bj["frame"], "ICRS");
    assert_eq!(bj["plephem"], "ASTROSAT-ANALYTICAL");

    // Explicitly passing CLI defaults (--fdot 0, --harmonics 2, --nbins 32) must override config!
    let tim_out = Command::new(astrosat_bin())
        .args([
            "--config",
            cfg_path.to_str().unwrap(),
            "--json",
            "timing",
            out_evt.to_str().unwrap(),
            "--freq",
            "10.0",
            "--fdot",
            "0",
            "--harmonics",
            "2",
            "--nbins",
            "32",
        ])
        .output()
        .unwrap();
    assert!(
        tim_out.status.success(),
        "timing override failed: {}",
        String::from_utf8_lossy(&tim_out.stderr)
    );
    let tj: serde_json::Value = serde_json::from_slice(&tim_out.stdout).unwrap();
    assert_eq!(tj["fdot"], 0.0);
    assert_eq!(tj["harmonics"], 2);
    assert_eq!(tj["nbins"], 32);

    // `--energy-range` without `--caldb` must error explicitly instead of silently ignoring!
    let er_out = Command::new(astrosat_bin())
        .args([
            "laxpc",
            "run",
            "--input",
            dir.path().to_str().unwrap(),
            "--energy-range",
            "3:80",
        ])
        .output()
        .unwrap();
    assert!(!er_out.status.success());
    let stderr = String::from_utf8_lossy(&er_out.stderr);
    assert!(
        stderr.contains("--caldb") || stderr.contains("channel"),
        "expected actionable --caldb error, got: {stderr}"
    );

    // `laxpc spectrum --energy-range 3:20` without `--caldb` must also fail explicitly!
    let spec_er = Command::new(astrosat_bin())
        .args([
            "laxpc",
            "spectrum",
            "--ea",
            in_evt.to_str().unwrap(),
            "--mkf",
            in_evt.to_str().unwrap(),
            "--tct",
            in_evt.to_str().unwrap(),
            "--unit",
            "10",
            "--energy-range",
            "3:20",
            "-o",
            dir.path().join("out.spec").to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(!spec_er.status.success());
}

#[test]
fn cli_regressions_negative_args_mkf_precedence_and_timing_guards() {
    use astrosat_core::time::mjd_utc_to_astrosat_utc;
    use astrosat_fits::build_orbit_hdu;

    let dir = tempdir().unwrap();
    let t0 = mjd_utc_to_astrosat_utc(57394.0);

    // 1. Negative --dec and --fdot (hyphen values) + explicit --period overriding config freq_hz
    let orb_path = dir.path().join("good.orb");
    let in_evt = dir.path().join("evt.fits");
    let out_evt = dir.path().join("evt_south_bary.fits");
    let times: Vec<f64> = (0..10).map(|i| t0 + (i as f64) * 10.0).collect();
    let pos = vec![[7028.0, 0.0, 0.0]; 10];
    let vel = vec![[0.0, 7.53, 0.0]; 10];
    let meta = OgipMeta {
        instrume: "LAXPC".into(),
        tstart: t0,
        tstop: t0 + 90.0,
        exposure: 90.0,
        ..Default::default()
    };
    let orb_hdu = build_orbit_hdu(&times, &pos, &vel, &meta).unwrap();
    write_fits(&orb_path, &mut [Hdu::empty_primary(), orb_hdu], true).unwrap();

    let ev_times: Vec<f64> = (0..16).map(|i| t0 + (i as f64) * 0.1).collect();
    let chans: Vec<i16> = vec![10; 16];
    let mut ev = BinTableBuilder::new("EVENTS")
        .add_f64("TIME", Some("s"), ev_times)
        .add_i16("CHANNEL", None, chans)
        .build()
        .unwrap();
    astrosat_fits::apply_ogip_meta(&mut ev.header, &meta);
    let gti = build_gti_hdu("GTI", &[t0], &[t0 + 90.0], &meta).unwrap();
    write_fits(&in_evt, &mut [Hdu::empty_primary(), ev, gti], true).unwrap();

    let bary_south = Command::new(astrosat_bin())
        .args([
            "--json",
            "bary",
            in_evt.to_str().unwrap(),
            "-o",
            out_evt.to_str().unwrap(),
            "--orbit",
            orb_path.to_str().unwrap(),
            "--ra",
            "266.4168",
            "--dec",
            "-29.0078",
        ])
        .output()
        .unwrap();
    assert!(
        bary_south.status.success(),
        "negative --dec failed: {}",
        String::from_utf8_lossy(&bary_south.stderr)
    );
    let bj: serde_json::Value = serde_json::from_slice(&bary_south.stdout).unwrap();
    assert!((bj["dec_deg"].as_f64().unwrap() - (-29.0078)).abs() < 1e-6);

    // 2. Explicit --mkf must take precedence over a sibling AstroSat.orb (even if corrupt)
    let corrupt_sibling = dir.path().join("AstroSat.orb");
    std::fs::write(&corrupt_sibling, b"NOT_A_VALID_ORBIT_FITS").unwrap();
    let mkf_path = dir.path().join("custom.mkf");
    let mkf_t: Vec<f64> = (0..10).map(|i| t0 + (i as f64) * 10.0).collect();
    let mkf_hdu = BinTableBuilder::new("MKF")
        .add_f64("TIME", Some("s"), mkf_t)
        .add_f64("POSX", Some("km"), vec![7028.0; 10])
        .add_f64("POSY", Some("km"), vec![0.0; 10])
        .add_f64("POSZ", Some("km"), vec![0.0; 10])
        .add_f64("VELX", Some("km/s"), vec![0.0; 10])
        .add_f64("VELY", Some("km/s"), vec![7.53; 10])
        .add_f64("VELZ", Some("km/s"), vec![0.0; 10])
        .build()
        .unwrap();
    write_fits(&mkf_path, &mut [Hdu::empty_primary(), mkf_hdu], true).unwrap();

    let out_mkf_bary = dir.path().join("evt_mkf_bary.fits");
    let bary_mkf = Command::new(astrosat_bin())
        .args([
            "--json",
            "bary",
            in_evt.to_str().unwrap(),
            "-o",
            out_mkf_bary.to_str().unwrap(),
            "--mkf",
            mkf_path.to_str().unwrap(),
            "--ra",
            "83.6331",
            "--dec",
            "22.0145",
        ])
        .output()
        .unwrap();
    assert!(
        bary_mkf.status.success(),
        "--mkf precedence over sibling AstroSat.orb failed: {}",
        String::from_utf8_lossy(&bary_mkf.stderr)
    );
    let mj: serde_json::Value = serde_json::from_slice(&bary_mkf.stdout).unwrap();
    assert_eq!(mj["orbit"].as_str().unwrap(), mkf_path.to_str().unwrap());

    // 3. Negative --fdot and CLI --period overriding [timing] freq_hz in config
    let cfg_path = dir.path().join("timing_override.toml");
    std::fs::write(&cfg_path, "[timing]\nfreq_hz = 29.66\n").unwrap();
    let tim_out = Command::new(astrosat_bin())
        .args([
            "--config",
            cfg_path.to_str().unwrap(),
            "--json",
            "timing",
            out_evt.to_str().unwrap(),
            "--period",
            "0.2",
            "--fdot",
            "-3.68e-10",
        ])
        .output()
        .unwrap();
    assert!(
        tim_out.status.success(),
        "negative --fdot / --period override failed: {}",
        String::from_utf8_lossy(&tim_out.stderr)
    );
    let tj: serde_json::Value = serde_json::from_slice(&tim_out.stdout).unwrap();
    assert!((tj["best_freq_hz"].as_f64().unwrap() - 5.0).abs() < 1e-9);
    assert!((tj["fdot"].as_f64().unwrap() - (-3.68e-10)).abs() < 1e-18);

    // 4. Non-finite / OOM timing inputs rejected cleanly
    for bad_args in [
        vec!["timing", out_evt.to_str().unwrap(), "--freq", "NaN"],
        vec![
            "timing",
            out_evt.to_str().unwrap(),
            "--freq",
            "10.0",
            "--fdot",
            "inf",
        ],
        vec![
            "timing",
            out_evt.to_str().unwrap(),
            "--freq",
            "10.0",
            "--n-trials",
            "0",
        ],
        vec![
            "timing",
            out_evt.to_str().unwrap(),
            "--freq",
            "10.0",
            "--n-trials",
            "5000000",
        ],
    ] {
        let res = Command::new(astrosat_bin())
            .args(&bad_args)
            .output()
            .unwrap();
        assert!(
            !res.status.success(),
            "expected failure for {:?}, got success",
            bad_args
        );
    }

    // 5. Invalid config bary.frame cleanly rejected
    let bad_cfg = dir.path().join("bad_frame.toml");
    std::fs::write(&bad_cfg, "[bary]\nframe = \"galactic\"\n").unwrap();
    let bad_bary = Command::new(astrosat_bin())
        .args([
            "--config",
            bad_cfg.to_str().unwrap(),
            "bary",
            in_evt.to_str().unwrap(),
            "-o",
            dir.path().join("should_fail.fits").to_str().unwrap(),
            "--orbit",
            orb_path.to_str().unwrap(),
            "--ra",
            "83.6",
            "--dec",
            "22.0",
        ])
        .output()
        .unwrap();
    assert!(!bad_bary.status.success());
}

fn gzip_compress_stored(data: &[u8]) -> Vec<u8> {
    // Standard RFC 1952 gzip header + RFC 1951 stored DEFLATE blocks + CRC32 + ISIZE.
    let mut out = Vec::with_capacity(data.len() + 64);
    out.extend_from_slice(&[0x1F, 0x8B, 0x08, 0x00, 0, 0, 0, 0, 0x00, 0x03]);
    if data.is_empty() {
        out.extend_from_slice(&[0x01, 0x00, 0x00, 0xFF, 0xFF]);
    } else {
        let mut offset = 0;
        while offset < data.len() {
            let chunk_len = (data.len() - offset).min(65_535);
            let is_final = offset + chunk_len == data.len();
            out.push(if is_final { 0x01 } else { 0x00 });
            let len_u16 = chunk_len as u16;
            out.extend_from_slice(&len_u16.to_le_bytes());
            out.extend_from_slice(&(!len_u16).to_le_bytes());
            out.extend_from_slice(&data[offset..offset + chunk_len]);
            offset += chunk_len;
        }
    }
    let mut crc = 0xFFFF_FFFFu32;
    for &b in data {
        crc ^= u32::from(b);
        for _ in 0..8 {
            let mask = (crc & 1).wrapping_neg();
            crc = (crc >> 1) ^ (0xEDB8_8320 & mask);
        }
    }
    crc = !crc;
    out.extend_from_slice(&crc.to_le_bytes());
    out.extend_from_slice(&(data.len() as u32).to_le_bytes());
    out
}

#[test]
fn validate_gzipped_fits_accepts_valid_and_rejects_corrupt_and_non_2880() {
    let dir = tempdir().unwrap();
    let raw_fits = dir.path().join("valid.fits");
    let valid_gz = dir.path().join("valid.fits.gz");
    let corrupt_gz = dir.path().join("corrupt.fits.gz");
    let unpadded_gz = dir.path().join("unpadded.fits.gz");

    let meta = OgipMeta {
        instrume: "CZTI".into(),
        tstart: 100.0,
        tstop: 200.0,
        exposure: 100.0,
        ..Default::default()
    };
    let mut primary = Hdu::empty_primary();
    astrosat_fits::apply_ogip_meta(&mut primary.header, &meta);
    let mut ev = BinTableBuilder::new("EVENTS")
        .add_f64("TIME", Some("s"), vec![110.0, 150.0])
        .add_i16("CHANNEL", None, vec![10, 20])
        .build()
        .unwrap();
    astrosat_fits::apply_ogip_meta(&mut ev.header, &meta);
    write_fits(&raw_fits, &mut [primary, ev], true).unwrap();

    let raw_bytes = std::fs::read(&raw_fits).unwrap();
    assert_eq!(raw_bytes.len() % 2880, 0);
    std::fs::write(&valid_gz, gzip_compress_stored(&raw_bytes)).unwrap();

    // 1. Valid gzipped FITS passes `validate --strict`
    let ok_out = Command::new(astrosat_bin())
        .args(["--json", "validate", "--strict", valid_gz.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(
        ok_out.status.success(),
        "valid .fits.gz failed validate --strict: {}",
        String::from_utf8_lossy(&ok_out.stdout)
    );
    let ok_json: serde_json::Value = serde_json::from_slice(&ok_out.stdout).unwrap();
    assert_eq!(ok_json["passed"], true);
    assert_eq!(ok_json["total_errors"], 0);

    // 2. Corrupt gzipped FITS is rejected cleanly
    std::fs::write(
        &corrupt_gz,
        [0x1F, 0x8B, 0x08, 0x00, 0xFF, 0xAA, 0x55, 0x00],
    )
    .unwrap();
    let bad_out = Command::new(astrosat_bin())
        .args(["--json", "validate", corrupt_gz.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(!bad_out.status.success());
    let bad_json: serde_json::Value = serde_json::from_slice(&bad_out.stdout).unwrap();
    assert_eq!(bad_json["passed"], false);
    assert!(bad_json["total_errors"].as_u64().unwrap() >= 1);

    // 3. Valid gzip stream wrapping a non-2880-padded FITS stream must be rejected
    // Truncate trailing 100 zero-padding bytes from the last HDU's 2880-byte block.
    let truncated_bytes = &raw_bytes[..raw_bytes.len() - 100];
    assert_ne!(truncated_bytes.len() % 2880, 0);
    std::fs::write(&unpadded_gz, gzip_compress_stored(truncated_bytes)).unwrap();
    let unpad_out = Command::new(astrosat_bin())
        .args(["--json", "validate", unpadded_gz.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(!unpad_out.status.success());
    let unpad_json: serde_json::Value = serde_json::from_slice(&unpad_out.stdout).unwrap();
    assert_eq!(unpad_json["passed"], false);
    let findings = unpad_json["files"][0]["findings"].as_array().unwrap();
    assert!(
        findings.iter().any(|f| {
            let m = f["message"].as_str().unwrap_or("");
            m.contains("Decompressed FITS stream size")
                && m.contains("not a multiple of 2880 bytes")
        }),
        "expected decompressed 2880-byte alignment error, got: {findings:?}"
    );
}

#[test]
fn validate_real_gzipped_czti_caldb_files() {
    let Some(data_root) = std::env::var_os("ASTROSAT_TEST_DATA")
        .filter(|s| !s.is_empty())
        .map(std::path::PathBuf::from)
    else {
        eprintln!("Skipping real gzipped CALDB validate test (ASTROSAT_TEST_DATA not set)");
        return;
    };
    let pixresp = data_root.join("caldb/czti/data/as1/czti/bcf/AS1cztpixresp20150226v03.fits");
    let shadowlib = data_root.join("caldb/czti/data/as1/czti/bcf/AS1cztshadowlib20221004v01.fits");
    if !pixresp.exists() || !shadowlib.exists() {
        return;
    }

    let out = Command::new(astrosat_bin())
        .args([
            "--json",
            "validate",
            "--strict",
            pixresp.to_str().unwrap(),
            shadowlib.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "real gzipped CALDB validate --strict failed: {}",
        String::from_utf8_lossy(&out.stdout)
    );
    let j: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(j["passed"], true);
    assert_eq!(j["total_errors"], 0);
    assert_eq!(j["total_warnings"], 0);
}

#[test]
fn bary_extra_options_and_config_precedence() {
    use astrosat_core::time::mjd_utc_to_astrosat_utc;
    use astrosat_fits::{build_orbit_hdu, FitsFile};

    let dir = tempdir().unwrap();
    let orb_path = dir.path().join("orb.fits");
    let in_evt = dir.path().join("tt_quirk.fits");
    let out_a = dir.path().join("bary_a.fits");
    let out_b = dir.path().join("bary_b.fits");
    let leap_path = dir.path().join("tai-utc.dat");
    let clk_path = dir.path().join("clock.txt");
    let cfg_path = dir.path().join("bary.toml");

    let t0 = mjd_utc_to_astrosat_utc(57394.0);
    let times: Vec<f64> = (0..10).map(|i| t0 + (i as f64) * 10.0).collect();
    let pos = vec![[7028.0, 0.0, 0.0]; 10];
    let vel = vec![[0.0, 7.53, 0.0]; 10];
    let meta = OgipMeta {
        instrume: "CZTI".into(),
        ra_obj: Some(83.6331),
        dec_obj: Some(22.0145),
        tstart: t0,
        tstop: t0 + 90.0,
        exposure: 90.0,
        mjdrefi: ASTROSAT_MJDREFI,
        mjdreff: 0.0,
        timesys: "TT".into(),
        ..Default::default()
    };
    let orb_hdu = build_orbit_hdu(&times, &pos, &vel, &meta).unwrap();
    write_fits(&orb_path, &mut [Hdu::empty_primary(), orb_hdu], true).unwrap();

    let mut ev = BinTableBuilder::new("EVENTS")
        .add_f64("TIME", Some("s"), vec![t0 + 10.0, t0 + 40.0])
        .add_i16("CHANNEL", None, vec![10, 20])
        .build()
        .unwrap();
    astrosat_fits::apply_ogip_meta(&mut ev.header, &meta);
    let gti = build_gti_hdu("GTI", &[t0 + 10.0], &[t0 + 40.0], &meta).unwrap();
    write_fits(&in_evt, &mut [Hdu::empty_primary(), ev, gti], true).unwrap();

    std::fs::write(
        &leap_path,
        "2015 JUL  1 =JD 2457204.5  TAI-UTC=  36.0       S + (MJD - 41317.) X 0.0      S\n",
    )
    .unwrap();
    std::fs::write(
        &clk_path,
        format!("{:.1} 0.05\n{:.1} 0.05\n", t0, t0 + 90.0),
    )
    .unwrap();

    // 1. CLI --assume-utc, --leapsec, --clock-offset (negative), --clock-file
    let out = Command::new(astrosat_bin())
        .args([
            "--json",
            "bary",
            in_evt.to_str().unwrap(),
            "-o",
            out_a.to_str().unwrap(),
            "--orbit",
            orb_path.to_str().unwrap(),
            "--assume-utc",
            "--leapsec",
            leap_path.to_str().unwrap(),
            "--clock-offset",
            "-0.25",
            "--clock-file",
            clk_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "bary with extra options failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let fits_a = FitsFile::open(&out_a).unwrap();
    let hdr_a = fits_a.hdu(1).unwrap().header();
    assert_eq!(hdr_a.get_str("TIMESYS").map(str::trim), Some("TDB"));
    assert_eq!(hdr_a.get_bool("CLOCKAPP"), Some(true));

    // 2. [bary] config file fields + CLI --no-assume-utc override
    std::fs::write(
        &cfg_path,
        format!(
            "[bary]\nassume_utc = true\nleapsec_file = \"{}\"\nclock_offset_s = 0.5\nclock_file = \"{}\"\n",
            leap_path.to_string_lossy().replace('\\', "\\\\"),
            clk_path.to_string_lossy().replace('\\', "\\\\"),
        ),
    )
    .unwrap();
    let out_ov = Command::new(astrosat_bin())
        .args([
            "--config",
            cfg_path.to_str().unwrap(),
            "--json",
            "bary",
            in_evt.to_str().unwrap(),
            "-o",
            out_b.to_str().unwrap(),
            "--orbit",
            orb_path.to_str().unwrap(),
            "--no-assume-utc",
            "--clock-offset",
            "-0.25",
        ])
        .output()
        .unwrap();
    assert!(
        out_ov.status.success(),
        "bary config override failed: {}",
        String::from_utf8_lossy(&out_ov.stderr)
    );
    // Without --assume-utc (TIMESYS='TT'), no UTC->TAI->TT leapsec shift is applied, so timestamps differ by ~68.184 s!
    let fits_b = FitsFile::open(&out_b).unwrap();
    let t_a = fits_a
        .hdu(1)
        .unwrap()
        .as_bintable()
        .unwrap()
        .read_col_f64("TIME")
        .unwrap()[0];
    let t_b = fits_b
        .hdu(1)
        .unwrap()
        .as_bintable()
        .unwrap()
        .read_col_f64("TIME")
        .unwrap()[0];
    assert!(
        (t_a - t_b - 68.184).abs() < 0.01,
        "expected ~68.184 s difference between assume_utc and TT, got t_a={t_a}, t_b={t_b}"
    );
}

#[test]
fn ui_help_exposes_allow_dir_and_auth_token() {
    let out = Command::new(astrosat_bin())
        .args(["ui", "--help"])
        .output()
        .unwrap();
    assert!(out.status.success());
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(
        stdout.contains("--allow-dir"),
        "missing --allow-dir in ui --help"
    );
    assert!(
        stdout.contains("--auth-token"),
        "missing --auth-token in ui --help"
    );
}

#[test]
fn laxpc_cli_flags_and_real_post2018_and_warnings() {
    // 1. Offline validation of invalid --events-extname / --bkg-method
    let dir = tempdir().unwrap();
    let dummy_in = dir.path().join("dummy");
    std::fs::create_dir_all(&dummy_in).unwrap();

    let bad_ext = Command::new(astrosat_bin())
        .args([
            "laxpc",
            "run",
            "--input",
            dummy_in.to_str().unwrap(),
            "--events-extname",
            "INVALID_HDU",
        ])
        .output()
        .unwrap();
    assert!(!bad_ext.status.success());
    assert!(String::from_utf8_lossy(&bad_ext.stderr).contains("EVENTS"));

    let bad_nul = Command::new(astrosat_bin())
        .args([
            "laxpc",
            "run",
            "--input",
            dummy_in.to_str().unwrap(),
            "--nul",
            "99",
        ])
        .output()
        .unwrap();
    assert!(!bad_nul.status.success());
    assert!(String::from_utf8_lossy(&bad_nul.stderr).contains("--bkg-method"));

    // 2. Help output check for new LAXPC flags
    for sub in ["run", "gtigen", "lightcurve", "spectrum"] {
        let h = Command::new(astrosat_bin())
            .args(["laxpc", sub, "--help"])
            .output()
            .unwrap();
        assert!(h.status.success());
        let txt = String::from_utf8_lossy(&h.stdout);
        assert!(
            txt.contains("--earth-occultation"),
            "laxpc {sub} missing --earth-occultation"
        );
        assert!(txt.contains("--anodes"), "laxpc {sub} missing --anodes");
    }

    // 3. Real-data checks when ASTROSAT_TEST_DATA is set
    let Some(data_root) = std::env::var_os("ASTROSAT_TEST_DATA")
        .filter(|s| !s.is_empty())
        .map(std::path::PathBuf::from)
    else {
        eprintln!("Skipping real LAXPC CLI tests (ASTROSAT_TEST_DATA not set)");
        return;
    };
    let orbit_dir =
        data_root.join("sample/laxpc_l1/20160107_G02_010T01_9000000252_level1/laxpc/01509");
    let ref_caldb = data_root.join("ref_src/laxpc");
    if !orbit_dir.exists() || !ref_caldb.exists() {
        return;
    }

    // 3a. Post-2018 LAXPC20-only directory with default units=ALL + --energy-range 3:80 + --events-extname EVENTS
    let lxp2_only_root = dir.path().join("post2018_lxp2_only/01509");
    std::fs::create_dir_all(&lxp2_only_root).unwrap();
    for entry in std::fs::read_dir(&orbit_dir).unwrap() {
        let entry = entry.unwrap();
        let name = entry.file_name();
        let name_str = name.to_string_lossy();
        if name_str == "lxp1" || name_str == "lxp3" {
            continue;
        }
        let dst = lxp2_only_root.join(&name);
        #[cfg(unix)]
        std::os::unix::fs::symlink(entry.path(), &dst).unwrap();
        #[cfg(windows)]
        {
            if entry.path().is_dir() {
                std::os::windows::fs::symlink_dir(entry.path(), &dst).unwrap();
            } else {
                std::os::windows::fs::symlink_file(entry.path(), &dst).unwrap();
            }
        }
    }
    let out_post2018 = dir.path().join("out_post2018");
    let run_post = Command::new(astrosat_bin())
        .args([
            "--json",
            "laxpc",
            "run",
            "--input",
            lxp2_only_root.parent().unwrap().to_str().unwrap(),
            "--output",
            out_post2018.to_str().unwrap(),
            "--caldb",
            ref_caldb.to_str().unwrap(),
            "--energy-range",
            "3:80",
            "--format-a",
            "--events-extname",
            "EVENTS",
            "--no-orbit",
        ])
        .output()
        .unwrap();
    assert!(
        run_post.status.success(),
        "post-2018 lxp2-only laxpc run with default units=ALL failed: {}",
        String::from_utf8_lossy(&run_post.stderr)
    );
    let post_j: serde_json::Value = serde_json::from_slice(&run_post.stdout).unwrap();
    assert_eq!(post_j["unit_results"].as_array().unwrap().len(), 1);
    assert_eq!(post_j["unit_results"][0]["unit"], "Lxp20");
    let warnings_arr = post_j["warnings"].as_array().unwrap();
    assert!(
        warnings_arr
            .iter()
            .any(|w| w["kind"] == "MissingUnitSkipped"),
        "expected MissingUnitSkipped warning, got {warnings_arr:?}"
    );
    let fa_fits = FitsFile::open(out_post2018.join("level2.event.fits")).unwrap();
    assert!(fa_fits.hdu_by_name("EVENTS").is_ok());

    // 3b. Standalone `lightcurve` & `spectrum` with --energy-range, --anodes, --je, --nul -2, --corr-output
    let ea2 = orbit_dir.join("lxp2/modeEA/AS1G02_010T01_9000000252lxp2EA_level1.fits");
    let mkf = orbit_dir.join("AS1G02_010T01_9000000252lxp_level1.mkf");
    let tct = orbit_dir.join("aux/AS1G02_010T01_9000000252lxp_level1.tct");
    let lc_out = dir.path().join("crab_lxp2.lcurv");
    let lc_corr = dir.path().join("crab_lxp2_corr.lcsr");
    let lc_cmd = Command::new(astrosat_bin())
        .args([
            "--json",
            "laxpc",
            "lightcurve",
            "--ea",
            ea2.to_str().unwrap(),
            "--mkf",
            mkf.to_str().unwrap(),
            "--tct",
            tct.to_str().unwrap(),
            "--caldb",
            ref_caldb.to_str().unwrap(),
            "--energy-range",
            "3:20",
            "--anodes",
            "1,2",
            "--nul",
            "-2",
            "--corr-output",
            lc_corr.to_str().unwrap(),
            "-o",
            lc_out.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        lc_cmd.status.success(),
        "laxpc lightcurve failed: {}",
        String::from_utf8_lossy(&lc_cmd.stderr)
    );
    assert!(lc_out.exists());
    assert!(lc_corr.exists());

    let spec_out = dir.path().join("crab_lxp2.spec");
    let spec_cmd = Command::new(astrosat_bin())
        .args([
            "--json",
            "laxpc",
            "spectrum",
            "--ea",
            ea2.to_str().unwrap(),
            "--mkf",
            mkf.to_str().unwrap(),
            "--tct",
            tct.to_str().unwrap(),
            "--caldb",
            ref_caldb.to_str().unwrap(),
            "--energy-range",
            "3:20",
            "--anodes",
            "1,2",
            "-o",
            spec_out.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        spec_cmd.status.success(),
        "laxpc spectrum failed: {}",
        String::from_utf8_lossy(&spec_cmd.stderr)
    );
    assert!(spec_out.exists());

    // 3c. `laxpc backshift` surfaces Lxp20GainOffset warning
    let bs_cmd = Command::new(astrosat_bin())
        .args([
            "--json",
            "laxpc",
            "backshift",
            "--unit",
            "20",
            "--caldb",
            data_root.join("caldb/laxpc").to_str().unwrap(),
            "--mission-day",
            "500",
        ])
        .output()
        .unwrap();
    assert!(bs_cmd.status.success());
    let bs_j: serde_json::Value = serde_json::from_slice(&bs_cmd.stdout).unwrap();
    assert!(
        bs_j["warnings"]
            .as_array()
            .unwrap()
            .iter()
            .any(|w| w["kind"] == "Lxp20GainOffset"),
        "expected Lxp20GainOffset warning in backshift JSON, got {:?}",
        bs_j["warnings"]
    );
}

fn build_synthetic_czti_caldb_for_cli(caldb_dir: &std::path::Path) {
    use astrosat_czti::fits_io::write_badpix_file;
    use astrosat_czti::pha2energy::EboundsTable;
    use astrosat_czti::types::{BadpixTable, PIXELS_PER_QUAD};

    std::fs::create_dir_all(caldb_dir).unwrap();
    write_badpix_file(
        caldb_dir.join("badpix.fits"),
        &astrosat_czti::fits_io::CztiObsMeta::default(),
        &BadpixTable::default(),
    )
    .unwrap();

    let mut gc_hdus = vec![Hdu::empty_primary()];
    let mut gain_hdus = vec![Hdu::empty_primary()];
    let mut lld_hdus = vec![Hdu::empty_primary()];
    let mut uld_hdus = vec![Hdu::empty_primary()];
    let det_col: Vec<u8> = (0..PIXELS_PER_QUAD).map(|i| (i / 256) as u8).collect();
    let pix_col: Vec<u8> = (0..PIXELS_PER_QUAD).map(|i| (i % 256) as u8).collect();
    let gain_vec: Vec<f32> = (0..PIXELS_PER_QUAD)
        .flat_map(|_| [0.5f32, 0.0f32])
        .collect();
    for q in 0..4 {
        gc_hdus.push(
            BinTableBuilder::new(format!("Q{q}"))
                .add_f32("GAINCORPAR", None, vec![1.0f32; PIXELS_PER_QUAD])
                .add_i32("GAINCORFLAG", None, vec![0i32; PIXELS_PER_QUAD])
                .build()
                .unwrap(),
        );
        gain_hdus.push(
            BinTableBuilder::new(format!("Q{q}"))
                .add_u8("DETID", None, det_col.clone())
                .add_u8("PIXID", None, pix_col.clone())
                .add_vec_f32("GAIN_00", None, 2, gain_vec.clone())
                .add_vec_f32("GAIN_05", None, 2, gain_vec.clone())
                .add_vec_f32("GAIN_10", None, 2, gain_vec.clone())
                .add_vec_f32("GAIN_15", None, 2, gain_vec.clone())
                .add_vec_f32("GAIN_20", None, 2, gain_vec.clone())
                .build()
                .unwrap(),
        );
        lld_hdus.push(
            BinTableBuilder::new(format!("Q{q}"))
                .add_i16("LLD", None, vec![0i16; PIXELS_PER_QUAD])
                .build()
                .unwrap(),
        );
        uld_hdus.push(
            BinTableBuilder::new(format!("Q{q}"))
                .add_i16("ULD", None, vec![511i16; PIXELS_PER_QUAD])
                .build()
                .unwrap(),
        );
    }
    write_fits(caldb_dir.join("gaincor.fits"), &mut gc_hdus, true).unwrap();
    write_fits(caldb_dir.join("gain.fits"), &mut gain_hdus, true).unwrap();
    write_fits(caldb_dir.join("lld.fits"), &mut lld_hdus, true).unwrap();
    write_fits(caldb_dir.join("uld.fits"), &mut uld_hdus, true).unwrap();

    let eb_tbl = EboundsTable::default();
    let eb_hdu = BinTableBuilder::new("EBOUNDS")
        .add_i16("CHANNEL", None, eb_tbl.channel)
        .add_f32("E_MIN", Some("keV"), eb_tbl.e_min)
        .add_f32("E_MAX", Some("keV"), eb_tbl.e_max)
        .build()
        .unwrap();
    write_fits(
        caldb_dir.join("ebounds.fits"),
        &mut [Hdu::empty_primary(), eb_hdu],
        true,
    )
    .unwrap();

    let mut td_pri = Hdu::empty_primary();
    td_pri.header.set_f64("ALIGNM11", 1.0, "");
    td_pri.header.set_f64("ALIGNM22", 1.0, "");
    td_pri.header.set_f64("ALIGNM33", 1.0, "");
    write_fits(caldb_dir.join("teldef.fits"), &mut [td_pri], true).unwrap();

    let mut rows: Vec<(String, String, String)> = vec![
        ("NONE".into(), "EBOUNDS".into(), "ebounds.fits".into()),
        ("QUADRANT0".into(), "BADPIX".into(), "badpix.fits".into()),
    ];
    for q in 0..4 {
        let det = format!("QUADRANT{q}");
        rows.push((det.clone(), "GAIN".into(), "gain.fits".into()));
        rows.push((det.clone(), "GAINCOR".into(), "gaincor.fits".into()));
        rows.push((det.clone(), "LLD".into(), "lld.fits".into()));
        rows.push((det.clone(), "ULD".into(), "uld.fits".into()));
        rows.push((det, "TELDEF".into(), "teldef.fits".into()));
    }
    let n = rows.len();
    let cif_hdu = BinTableBuilder::new("CIF")
        .add_strings("TELESCOP", 12, vec!["ASTROSAT".into(); n])
        .add_strings("INSTRUME", 8, vec!["CZTI".into(); n])
        .add_strings("DETNAM", 12, rows.iter().map(|r| r.0.clone()).collect())
        .add_strings("FILTER", 8, vec!["NONE".into(); n])
        .add_strings("CAL_CNAM", 12, rows.iter().map(|r| r.1.clone()).collect())
        .add_strings("CAL_DIR", 4, vec![".".into(); n])
        .add_strings("CAL_FILE", 24, rows.iter().map(|r| r.2.clone()).collect())
        .add_strings("CAL_VSD", 12, vec!["2015-01-01".into(); n])
        .add_strings("CAL_VST", 10, vec!["00:00:00".into(); n])
        .add_strings("CAL_CBD", 8, vec!["NONE".into(); n])
        .add_i64("CAL_XNO", None, vec![1i64; n])
        .add_i64("CAL_QUAL", None, vec![0i64; n])
        .add_f64("REF_TIME", None, vec![55000.0f64; n])
        .build()
        .unwrap();
    write_fits(
        caldb_dir.join("caldb.indx"),
        &mut [Hdu::empty_primary(), cif_hdu],
        true,
    )
    .unwrap();
}

#[test]
fn czti_cli_l2_resume_clean_flagbadpix_transients_and_ncompat() {
    use astrosat_czti::fits_io::{
        read_badpix_fits, read_l2_event_file, write_badpix_file, write_gti_file,
        write_l2_event_file, CztiObsMeta, EventFileWriteOpts,
    };
    use astrosat_czti::gtigen::CztiGtiOutput;
    use astrosat_czti::types::{
        detid_pixid_to_detxy, pix_flag, BadpixTable, GtiType, QuadEvents, SsmDataTable, TempTable,
        VetoSpectrumTable,
    };

    let dir = tempdir().unwrap();
    let caldb_dir = dir.path().join("caldb");
    build_synthetic_czti_caldb_for_cli(&caldb_dir);

    // 1. Build L2-only directory with low ELV = 1.0 (fails standard MKF, passes --transients!)
    //    AND include a strict mkfThresholds.txt in `--input` that `--transients` MUST suppress!
    let l2_dir = dir.path().join("l2_only");
    let m0_dir = l2_dir.join("modeM0");
    std::fs::create_dir_all(&m0_dir).unwrap();
    std::fs::write(l2_dir.join("mkfThresholds.txt"), "ELV 1 5 -\n").unwrap();

    let bc_evt = m0_dir.join("AS1SYNTH_level2_bc.evt");
    let clean_evt = m0_dir.join("AS1SYNTH_level2_quad_clean.evt");
    let mkf_path = l2_dir.join("AS1SYNTH_level2.mkf");

    let mut quads = [
        QuadEvents::new(0),
        QuadEvents::new(1),
        QuadEvents::new(2),
        QuadEvents::new(3),
    ];
    for (q, ev) in quads.iter_mut().enumerate() {
        ev.tstart = 200.0;
        ev.tstop = 260.0;
        ev.exposure = 60.0;
        for k in 0..6 {
            for p in 10..40u8 {
                let t = 200.5 + (k as f64) * 10.0 + (p as f64) * 0.001;
                let (dx, dy) = detid_pixid_to_detxy(q as u8, 0, p);
                ev.time.push(t);
                ev.cztseccnt.push(t);
                ev.cztntick.push(0);
                ev.pha.push(100);
                ev.detid.push(0);
                ev.pixid.push(p);
                ev.detx.push(dx);
                ev.dety.push(dy);
                ev.veto.push(0);
                ev.alpha.push(0);
                ev.pi.push(40);
                ev.energy.push(25.0);
            }
        }
    }
    // Add noisy pixel 5 in Q0: 2000 burst events outside GTI [100, 110] and 6 inside [200, 260]
    for k in 0..2000 {
        let t = 100.0 + (k as f64) * 0.004;
        let (dx, dy) = detid_pixid_to_detxy(0, 0, 5);
        quads[0].time.push(t);
        quads[0].cztseccnt.push(t);
        quads[0].cztntick.push(0);
        quads[0].pha.push(100);
        quads[0].detid.push(0);
        quads[0].pixid.push(5);
        quads[0].detx.push(dx);
        quads[0].dety.push(dy);
        quads[0].veto.push(0);
        quads[0].alpha.push(0);
        quads[0].pi.push(40);
        quads[0].energy.push(25.0);
    }
    for k in 0..6 {
        let t = 200.5 + (k as f64) * 10.0 + 0.005;
        let (dx, dy) = detid_pixid_to_detxy(0, 0, 5);
        quads[0].time.push(t);
        quads[0].cztseccnt.push(t);
        quads[0].cztntick.push(0);
        quads[0].pha.push(100);
        quads[0].detid.push(0);
        quads[0].pixid.push(5);
        quads[0].detx.push(dx);
        quads[0].dety.push(dy);
        quads[0].veto.push(0);
        quads[0].alpha.push(0);
        quads[0].pi.push(40);
        quads[0].energy.push(25.0);
    }

    let gtis = CztiGtiOutput {
        common: vec![(200.0, 260.0)],
        quad: [
            vec![(200.0, 260.0)],
            vec![(200.0, 260.0)],
            vec![(200.0, 260.0)],
            vec![(200.0, 260.0)],
        ],
    };
    let meta = CztiObsMeta {
        obs_id: Some("CLI_M5_TEST".into()),
        ra_pnt: Some(83.633),
        dec_pnt: Some(22.014),
        tstart: 200.0,
        tstop: 260.0,
        ncompat: Some(0),
        ..Default::default()
    };
    write_l2_event_file(
        &bc_evt,
        &meta,
        &quads,
        &VetoSpectrumTable::default(),
        &SsmDataTable::default(),
        &TempTable::default(),
        &gtis,
        &EventFileWriteOpts::default(),
    )
    .unwrap();
    write_l2_event_file(
        &clean_evt,
        &meta,
        &quads,
        &VetoSpectrumTable::default(),
        &SsmDataTable::default(),
        &TempTable::default(),
        &gtis,
        &EventFileWriteOpts {
            gti_type: Some(GtiType::Quad),
            ..Default::default()
        },
    )
    .unwrap();

    let mkf_times: Vec<f64> = (200..=260).map(|t| t as f64).collect();
    let n_mkf = mkf_times.len();
    let mkf_hdu = BinTableBuilder::new("MKF")
        .add_f64("TIME", Some("s"), mkf_times)
        .add_f64("ELV", Some("deg"), vec![1.0; n_mkf])
        .add_f64("ANG_OFFSET", Some("deg"), vec![0.0; n_mkf])
        .add_f64("Roll_RA", Some("deg"), vec![83.633; n_mkf])
        .add_f64("Roll_DEC", Some("deg"), vec![22.014; n_mkf])
        .add_f64("ROLL_ROT", Some("deg"), vec![0.0; n_mkf])
        .add_f64("PITCH_RA", Some("deg"), vec![83.633; n_mkf])
        .add_f64("PITCH_DEC", Some("deg"), vec![112.014; n_mkf])
        .add_f64("YAW_RA", Some("deg"), vec![173.633; n_mkf])
        .add_f64("YAW_DEC", Some("deg"), vec![0.0; n_mkf])
        .add_f64("Q1_MODEID", None, vec![0.0; n_mkf])
        .add_f64("Q2_MODEID", None, vec![0.0; n_mkf])
        .add_f64("Q3_MODEID", None, vec![0.0; n_mkf])
        .add_f64("Q4_MODEID", None, vec![0.0; n_mkf])
        .header_f64("RA_PNT", 83.633, "")
        .header_f64("DEC_PNT", 22.014, "")
        .build()
        .unwrap();
    write_fits(&mkf_path, &mut [Hdu::empty_primary(), mkf_hdu], true).unwrap();

    // 2. Entry stage 1 MUST still fail on L2-only dir without --m0/--tct
    let s1_fail = Command::new(astrosat_bin())
        .args([
            "czti",
            "run",
            "--input",
            l2_dir.to_str().unwrap(),
            "--caldb",
            caldb_dir.to_str().unwrap(),
            "--entry-stage",
            "1",
        ])
        .output()
        .unwrap();
    assert!(!s1_fail.status.success());

    // 3. Entry stage 2 without --m0/--tct + --transients (suppressing mkfThresholds.txt!) + --write-double-evt + --algo generalized
    let out_s2 = dir.path().join("out_s2");
    let s2_ok = Command::new(astrosat_bin())
        .args([
            "--json",
            "czti",
            "run",
            "--input",
            l2_dir.to_str().unwrap(),
            "--caldb",
            caldb_dir.to_str().unwrap(),
            "--output",
            out_s2.to_str().unwrap(),
            "--entry-stage",
            "2",
            "--exit-stage",
            "2",
            "--algo",
            "generalized",
            "--write-double-evt",
            "--transients",
        ])
        .output()
        .unwrap();
    assert!(
        s2_ok.status.success(),
        "czti run --entry-stage 2 --transients failed: {}",
        String::from_utf8_lossy(&s2_ok.stderr)
    );
    let s2_j: serde_json::Value = serde_json::from_slice(&s2_ok.stdout).unwrap();
    let dbl_path = s2_j["double_evt_path"]
        .as_str()
        .expect("double_evt_path must be Some");
    assert!(std::path::Path::new(dbl_path).exists());

    // 4. Entry stage 3 without --m0/--tct using --l2-dir
    let out_s3 = dir.path().join("out_s3");
    let s3_ok = Command::new(astrosat_bin())
        .args([
            "--json",
            "czti",
            "run",
            "--l2-dir",
            l2_dir.to_str().unwrap(),
            "--caldb",
            caldb_dir.to_str().unwrap(),
            "--output",
            out_s3.to_str().unwrap(),
            "--entry-stage",
            "3",
            "--no-mask-weight",
            "--no-resp",
        ])
        .output()
        .unwrap();
    assert!(
        s3_ok.status.success(),
        "czti run --entry-stage 3 --l2-dir failed: {}",
        String::from_utf8_lossy(&s3_ok.stderr)
    );

    // 5. `czti clean --algo generalized --write-double-evt` enforces noisypixclean BEFORE datasel + sets NCOMPAT=1
    let cl_out = dir.path().join("standalone_clean.evt");
    let cl_bp = dir.path().join("standalone_bp.fits");
    let cl_cmd = Command::new(astrosat_bin())
        .args([
            "--json",
            "czti",
            "clean",
            "-i",
            bc_evt.to_str().unwrap(),
            "--caldb",
            caldb_dir.to_str().unwrap(),
            "-o",
            cl_out.to_str().unwrap(),
            "--out-badpix",
            cl_bp.to_str().unwrap(),
            "--algo",
            "generalized",
            "--write-double-evt",
        ])
        .output()
        .unwrap();
    assert!(
        cl_cmd.status.success(),
        "czti clean failed: {}",
        String::from_utf8_lossy(&cl_cmd.stderr)
    );
    let cl_bp_tbl = read_badpix_fits(&cl_bp).unwrap();
    assert_eq!(cl_bp_tbl.flags[0][5], pix_flag::NOISY);
    let (cl_meta, cl_quads, _, _, _) = read_l2_event_file(&cl_out).unwrap();
    assert_eq!(cl_meta.ncompat, Some(1));
    assert!(!cl_quads[0].pixid.contains(&5));
    assert!(cl_out.with_extension("double.evt").exists());

    // 6. NCOMPAT=1 preserved across standalone pha2energy, datasel, evtencor, evtclean
    let gti_file = dir.path().join("test.gti");
    write_gti_file(&gti_file, &cl_meta, &gtis).unwrap();
    let p2e_out = dir.path().join("p2e.evt");
    let ds_out = dir.path().join("ds.evt");
    let ec_out = dir.path().join("ec.evt");
    let evc_out = dir.path().join("evc.evt");
    for cmd_args in [
        vec![
            "czti",
            "pha2energy",
            "-i",
            cl_out.to_str().unwrap(),
            "--caldb",
            caldb_dir.to_str().unwrap(),
            "-o",
            p2e_out.to_str().unwrap(),
        ],
        vec![
            "czti",
            "datasel",
            "-i",
            p2e_out.to_str().unwrap(),
            "--gti",
            gti_file.to_str().unwrap(),
            "-o",
            ds_out.to_str().unwrap(),
        ],
        vec![
            "czti",
            "evtencor",
            "-i",
            ds_out.to_str().unwrap(),
            "--caldb",
            caldb_dir.to_str().unwrap(),
            "-o",
            ec_out.to_str().unwrap(),
        ],
        vec![
            "czti",
            "evtclean",
            "-i",
            ec_out.to_str().unwrap(),
            "-o",
            evc_out.to_str().unwrap(),
        ],
    ] {
        let o = Command::new(astrosat_bin())
            .args(&cmd_args)
            .output()
            .unwrap();
        assert!(
            o.status.success(),
            "stage {:?} failed: {}",
            cmd_args,
            String::from_utf8_lossy(&o.stderr)
        );
    }
    let (final_meta, _, _, _, _) = read_l2_event_file(&evc_out).unwrap();
    assert_eq!(final_meta.ncompat, Some(1));

    // 7. Standalone `czti flagbadpix`
    let bp1 = dir.path().join("bp1.fits");
    let bp2 = dir.path().join("bp2.fits");
    let bp_merged = dir.path().join("bp_merged.fits");
    let mut t1 = BadpixTable::default();
    t1.flags[0][10] = pix_flag::SPEC_BAD;
    t1.flags[2][20] = pix_flag::DEAD;
    let mut t2 = BadpixTable::default();
    t2.flags[0][10] = pix_flag::NOISY;
    t2.flags[1][30] = pix_flag::FLICKERING;
    write_badpix_file(&bp1, &meta, &t1).unwrap();
    write_badpix_file(&bp2, &meta, &t2).unwrap();
    let fbp = Command::new(astrosat_bin())
        .args([
            "--json",
            "czti",
            "flagbadpix",
            "-i",
            bp1.to_str().unwrap(),
            bp2.to_str().unwrap(),
            "-o",
            bp_merged.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(fbp.status.success());
    let merged_tbl = read_badpix_fits(&bp_merged).unwrap();
    assert_eq!(merged_tbl.flags[0][10], pix_flag::NOISY);
    assert_eq!(merged_tbl.flags[1][30], pix_flag::FLICKERING);
    assert_eq!(merged_tbl.flags[2][20], pix_flag::DEAD);

    // 8. Standalone `czti gtigen --transients` + TOML `[czti]` config (`write_double_evt`, `transients`)
    let gti_tr_out = dir.path().join("transients.gti");
    let gti_tr = Command::new(astrosat_bin())
        .args([
            "--json",
            "czti",
            "gtigen",
            "--m0",
            bc_evt.to_str().unwrap(),
            "--mkf",
            mkf_path.to_str().unwrap(),
            "--transients",
            "-o",
            gti_tr_out.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        gti_tr.status.success(),
        "czti gtigen --transients failed: {}",
        String::from_utf8_lossy(&gti_tr.stderr)
    );
    let gti_j: serde_json::Value = serde_json::from_slice(&gti_tr.stdout).unwrap();
    assert!(gti_j["common_exposure_sec"].as_f64().unwrap() > 10.0);

    let cfg_toml = dir.path().join("czti.toml");
    std::fs::write(
        &cfg_toml,
        "[czti]\nwrite_double_evt = true\ntransients = true\n",
    )
    .unwrap();
    let out_toml = dir.path().join("out_toml");
    let cfg_run = Command::new(astrosat_bin())
        .args([
            "--config",
            cfg_toml.to_str().unwrap(),
            "--json",
            "czti",
            "run",
            "--input",
            l2_dir.to_str().unwrap(),
            "--caldb",
            caldb_dir.to_str().unwrap(),
            "--output",
            out_toml.to_str().unwrap(),
            "--entry-stage",
            "2",
            "--exit-stage",
            "2",
            "--no-write-double-evt",
        ])
        .output()
        .unwrap();
    assert!(
        cfg_run.status.success(),
        "czti toml transients + --no-write-double-evt failed: {}",
        String::from_utf8_lossy(&cfg_run.stderr)
    );
    let cfg_j: serde_json::Value = serde_json::from_slice(&cfg_run.stdout).unwrap();
    assert!(cfg_j["double_evt_path"].is_null());
}

#[test]
fn czti_cli_real_9000002432_l2_resume_and_bindata_collimator_warning() {
    let Some(data_root) = std::env::var_os("ASTROSAT_TEST_DATA")
        .filter(|s| !s.is_empty())
        .map(std::path::PathBuf::from)
    else {
        eprintln!("Skipping real CZTI 9000002432 CLI test (ASTROSAT_TEST_DATA not set)");
        return;
    };
    let czti_dir = data_root.join("sample/czti_2018/20181014_C04_007T02_9000002432_level2/czti");
    let caldb_dir = data_root.join("caldb/czti");
    if !czti_dir.exists() || !caldb_dir.exists() {
        return;
    }

    let dir = tempdir().unwrap();
    let out3 = dir.path().join("out_9000002432_s3");
    let run3 = Command::new(astrosat_bin())
        .args([
            "--json",
            "czti",
            "run",
            "--l2-dir",
            czti_dir.to_str().unwrap(),
            "--caldb",
            caldb_dir.to_str().unwrap(),
            "--output",
            out3.to_str().unwrap(),
            "--entry-stage",
            "3",
            "--tbin",
            "10.0",
        ])
        .output()
        .unwrap();
    assert!(
        run3.status.success(),
        "real 9000002432 czti run --entry-stage 3 failed: {}",
        String::from_utf8_lossy(&run3.stderr)
    );
    let r3_j: serde_json::Value = serde_json::from_slice(&run3.stdout).unwrap();
    assert_eq!(r3_j["spectrum_paths"].as_array().unwrap().len(), 4);

    // `czti --json bindata` at ~5.2 deg off-axis surfaces collimator cutoff warnings
    let m0_dir = czti_dir.join("modeM0");
    let in_evt = m0_dir.join("AS1C04_007T02_9000002432cztM0_level2_quad_clean.evt");
    let in_bp = m0_dir.join("AS1C04_007T02_9000002432cztM0_level2_quad_badpix.fits");
    let in_lv = m0_dir.join("AS1C04_007T02_9000002432cztM0_level2_quad_livetime.fits");
    let mkf_file = czti_dir.join("AS1C04_007T02_9000002432czt_level2.mkf");

    let fits_mkf = FitsFile::open(&mkf_file).unwrap();
    let mkf_bt = fits_mkf.hdu(1).unwrap().as_bintable().unwrap();
    let r_ra = mkf_bt
        .read_col_f64("ROLL_RA")
        .or_else(|_| mkf_bt.read_col_f64("Roll_RA"))
        .unwrap()[0];
    let r_dec = mkf_bt
        .read_col_f64("ROLL_DEC")
        .or_else(|_| mkf_bt.read_col_f64("Roll_DEC"))
        .unwrap()[0];
    let src_ra = r_ra + 5.2 / r_dec.to_radians().cos();

    let bd_dir = dir.path().join("bd_cutoff");
    let bd = Command::new(astrosat_bin())
        .args([
            "--json",
            "czti",
            "bindata",
            "-i",
            in_evt.to_str().unwrap(),
            "--mkf",
            mkf_file.to_str().unwrap(),
            "--badpix",
            in_bp.to_str().unwrap(),
            "--livetime",
            in_lv.to_str().unwrap(),
            "--caldb",
            caldb_dir.to_str().unwrap(),
            "-o",
            bd_dir.to_str().unwrap(),
            "--ra",
            &format!("{src_ra:.6}"),
            "--dec",
            &format!("{r_dec:.6}"),
            "--tbin",
            "10.0",
            "--no-resp",
        ])
        .output()
        .unwrap();
    assert!(
        bd.status.success(),
        "czti bindata cutoff test failed: {}",
        String::from_utf8_lossy(&bd.stderr)
    );
    let bd_j: serde_json::Value = serde_json::from_slice(&bd.stdout).unwrap();
    let warns = bd_j["warnings"].as_array().unwrap();
    assert_eq!(
        warns.len(),
        4,
        "expected 4 collimator warnings, got {warns:?}"
    );
    assert!(warns[0]
        .as_str()
        .unwrap()
        .contains("collimator zero-weight cutoff"));
}
