//! Shared AstroSat timing, TCT, GTI, MKF, spacecraft orbit, Solar System Barycentric correction,
//! and CALDB CIF query engine.

pub mod bary;
pub mod caldb;
pub mod error;
pub mod gti;
pub mod mkf;
pub mod orbit;
pub mod tct;
pub mod time;
pub mod toml_lite;

pub use bary::{
    barycenter_fits, barycenter_fits_with_options, fk5_to_icrs, icrs_to_fk5,
    source_unit_vector_icrs, BaryCalculator, BaryCorrection, BaryEphemeris, BaryExtraOptions,
    BaryFitsOptions, BaryFitsSummary, CoordFrame, EphemerisKind, InputTimeSys, JplDeEphemeris,
    SolarSystemState, TimeFrame, TimeUnit, AU_M, C_LIGHT, GM_SUN_OVER_C3,
};
pub use caldb::{CaldbEntry, CaldbIndex};
pub use error::{CoreError, Result};
pub use gti::{GtiInterval, GtiSet};
pub use mkf::MkfTable;
pub use orbit::{OrbitState, OrbitTable};
pub use tct::{
    CztiTct, LaxpcTct, TctTable, CZTI_CLOCK_WRAP_SEC, CZTI_DEFAULT_FEB_LAG, LAXPC_TCT_RATIO_MAX,
    LAXPC_TCT_RATIO_MIN,
};
pub use time::{
    astrosat_utc_to_iso8601, astrosat_utc_to_jd_tt, astrosat_utc_to_mjd_tdb,
    astrosat_utc_to_mjd_tt, astrosat_utc_to_mjd_utc, astrosat_utc_to_tt_sec, header_f64_lenient,
    leap_seconds_since_epoch, lightcurve_bin_center_offset, mjd_offset_to_iso8601,
    mjd_utc_to_astrosat_utc, parse_date_to_mjd, tai_minus_utc_astrosat, tai_minus_utc_mjd,
    tdb_minus_tt, tt_sec_to_astrosat_utc, LeapSecondEntry, LeapSecondTable, ASTROSAT_MJDREFF,
    ASTROSAT_MJDREFI, JD_J2000, JD_MINUS_MJD, LEAP_SECONDS_TABLE, SECS_PER_DAY, TT_MINUS_TAI,
};
pub use toml_lite::{
    parse_toml_to_json, to_canonical_toml, toml_quote, AppConfig, BaryFileConfig, CztiFileConfig,
    LaxpcFileConfig, TimingFileConfig, UiFileConfig,
};

#[cfg(test)]
mod tests {
    use super::*;
    use astrosat_fits::{build_orbit_hdu, write_fits, BinTableBuilder, FitsFile, Hdu, OgipMeta};
    use std::path::PathBuf;
    use tempfile::tempdir;

    fn test_data_root() -> Option<PathBuf> {
        let raw = std::env::var_os("ASTROSAT_TEST_DATA")?;
        if raw.is_empty() {
            return None;
        }
        let p = PathBuf::from(raw);
        if p.is_dir() {
            Some(p)
        } else {
            None
        }
    }

    #[test]
    fn leap_second_boundaries_and_roundtrip() {
        // AstroSat epoch: 2010-01-01 (MJD 55197) -> TAI - UTC = 34 s.
        assert_eq!(tai_minus_utc_mjd(55197.0), 34.0);
        // Just before & at 2012-07-01 (MJD 56109): 34 -> 35 s.
        assert_eq!(tai_minus_utc_mjd(56108.9999), 34.0);
        assert_eq!(tai_minus_utc_mjd(56109.0), 35.0);
        // Just before & at 2015-07-01 (MJD 57204): 35 -> 36 s.
        assert_eq!(tai_minus_utc_mjd(57203.9999), 35.0);
        assert_eq!(tai_minus_utc_mjd(57204.0), 36.0);
        // Just before & at 2017-01-01 (MJD 57754): 36 -> 37 s.
        assert_eq!(tai_minus_utc_mjd(57753.9999), 36.0);
        assert_eq!(tai_minus_utc_mjd(57754.0), 37.0);

        let t_2016 = mjd_utc_to_astrosat_utc(57394.0); // 2016-01-07 (Crab ObsID 9000000252)
        assert_eq!(tai_minus_utc_astrosat(t_2016), 36.0);
        assert_eq!(leap_seconds_since_epoch(t_2016), 2.0);
        assert_eq!(astrosat_utc_to_iso8601(t_2016), "2016-01-07T00:00:00.000");

        let t_tt = astrosat_utc_to_tt_sec(t_2016);
        assert!((t_tt - (t_2016 + 36.0 + 32.184)).abs() < 1e-9);
        assert!((tt_sec_to_astrosat_utc(t_tt) - t_2016).abs() < 1e-9);

        // Fairhead & Bretagnon TDB-TT amplitude is ~1.657 ms with annual period.
        let (jd_hi, jd_lo) = astrosat_utc_to_jd_tt(t_2016);
        let einstein = tdb_minus_tt(jd_hi, jd_lo);
        assert!(
            einstein.abs() < 2.0e-3,
            "unexpected TDB-TT amplitude: {einstein}"
        );
        // Check peak amplitude across a year (~1.66 ms).
        let max_einstein = (0..365)
            .map(|d| tdb_minus_tt(2_457_394.5 + d as f64, 0.0).abs())
            .fold(0.0f64, f64::max);
        assert!(
            (max_einstein - 1.66e-3).abs() < 1.0e-4,
            "annual max TDB-TT should be ~1.66 ms, got {max_einstein}"
        );
    }

    #[test]
    fn czti_and_laxpc_tct_interpolation() {
        // CZTI rollover across 2^20 = 1048576 s with -2.0 s FEB lag.
        let sps = vec![200_000_000.0, 200_000_100.0, 200_000_200.0, 200_000_300.0];
        let inst = vec![1_048_500.0, 24.0, 124.0, 224.0]; // wraps past 1048576 between idx 0 and 1!
        let czti = CztiTct::new(TctTable::from_pairs(sps, inst).unwrap()).unwrap();
        assert_eq!(czti.num_segments(), 1);
        // cztseccnt = 1048552.0 -> minus 2.0s lag = 1048550.0 -> 50s after idx 0 -> 200_000_050.0
        let t1 = czti.interpolate(1_048_552.0, 2.0, None).unwrap();
        assert!((t1 - 200_000_050.0).abs() < 1e-6, "got {t1}");
        // cztseccnt = 76.0 -> minus 2.0s lag = 74.0 -> 50s after idx 1 -> 200_000_150.0
        let t2 = czti.interpolate(76.0, 2.0, None).unwrap();
        assert!((t2 - 200_000_150.0).abs() < 1e-6, "got {t2}");

        // LAXPC glitch rejection: true clock ratio = 1.0005, inject a bad glitch row.
        let l_inst = vec![1000.0, 1100.0, 1150.0, 1200.0, 1300.0];
        let l_sps = vec![
            190_000_000.0,
            190_000_100.05,
            190_000_500.0, // GLITCH: dt_sps/dt_ins = 8.0!
            190_000_200.10,
            190_000_300.15,
        ];
        let laxpc = LaxpcTct::new(TctTable::from_pairs(l_sps, l_inst).unwrap()).unwrap();
        assert_eq!(laxpc.rejected_glitch_count(), 1);
        assert_eq!(laxpc.len(), 4);
        let t_mid = laxpc.interpolate(1150.0);
        assert!((t_mid - 190_000_150.075).abs() < 1e-6, "got {t_mid}");
        let t_nev = laxpc.interpolate_neville(1150.0, 4);
        assert!((t_nev - 190_000_150.075).abs() < 1e-6, "got {t_nev}");
    }

    #[test]
    fn gti_algebra_and_filtering() {
        let a = GtiSet::from_pairs(&[(20.0, 30.0), (0.0, 10.0), (9.5, 15.0), (50.0, 40.0)]);
        assert_eq!(a.len(), 2);
        assert_eq!(a.intervals()[0], GtiInterval::new(0.0, 15.0));
        assert_eq!(a.intervals()[1], GtiInterval::new(20.0, 30.0));
        assert!((a.exposure() - 25.0).abs() < 1e-12);

        // Merge gaps < 6.0 s merges [0,15] and [20,30] (gap=5.0).
        let merged = a.merge_gaps(6.0);
        assert_eq!(merged.len(), 1);
        assert!((merged.exposure() - 30.0).abs() < 1e-12);

        // Intersect & subtract.
        let b = GtiSet::from_pairs(&[(5.0, 25.0)]);
        let inter = a.intersect(&b);
        assert_eq!(
            inter.intervals(),
            &[GtiInterval::new(5.0, 15.0), GtiInterval::new(20.0, 25.0)]
        );
        let sub = a.subtract(&b);
        assert_eq!(
            sub.intervals(),
            &[GtiInterval::new(0.0, 5.0), GtiInterval::new(25.0, 30.0)]
        );
        assert_eq!(
            a.drop_short(12.0).intervals(),
            &[GtiInterval::new(0.0, 15.0)]
        );

        // Overlap & filtering.
        assert!((a.overlap_duration(10.0, 25.0) - 10.0).abs() < 1e-12);
        let mask = a.filter_mask(&[-1.0, 0.0, 12.0, 17.5, 25.0, 35.0]);
        assert_eq!(mask, vec![false, true, true, false, true, false]);
    }

    #[test]
    fn orbit_taylor_and_analytical_barycentric_physics() {
        // Circular 650 km equatorial LEO orbit (R = 7028 km, v = 7.53 km/s, omega = v/R).
        let r_km = 7028.0f64;
        let v_kms = 7.53f64;
        let omega = v_kms / r_km;
        let t0 = mjd_utc_to_astrosat_utc(57394.0); // 2016-01-07

        let mut times = Vec::new();
        let mut pos_km = Vec::new();
        let mut vel_kms = Vec::new();
        for i in 0..100 {
            let dt = (i as f64) * 10.0;
            let th = omega * dt;
            times.push(t0 + dt);
            pos_km.push([r_km * th.cos(), r_km * th.sin(), 0.0]);
            vel_kms.push([-v_kms * th.sin(), v_kms * th.cos(), 0.0]);
        }

        let orb = OrbitTable::from_arrays(times.clone(), pos_km.clone(), vel_kms.clone()).unwrap();
        let st = orb.interpolate(t0 + 25.0).unwrap();
        let th_true = omega * 25.0;
        let err_m = ((st.pos_m[0] - r_km * 1000.0 * th_true.cos()).powi(2)
            + (st.pos_m[1] - r_km * 1000.0 * th_true.sin()).powi(2))
        .sqrt();
        assert!(
            err_m < 2.0,
            "orbit Taylor interp error too large: {err_m} m"
        );

        // Crab pulsar (RA=83.6331, DEC=22.0145) on 2016-01-07 (near opposition -> large positive Roemer!).
        let calc = BaryCalculator::new(
            83.6331,
            22.0145,
            CoordFrame::Icrs,
            orb,
            BaryEphemeris::analytical(),
        );
        let bc = calc.correct_time(t0 + 25.0).unwrap();
        // On Jan 7, Earth is near RA ~ 105 deg (close to Crab RA 83.6 deg), so Earth Roemer delay is ~+460 s!
        assert!(
            bc.roemer_earth_s > 400.0 && bc.roemer_earth_s < 510.0,
            "unexpected Crab Jan-7 Roemer delay: {} s",
            bc.roemer_earth_s
        );
        // Spacecraft Roemer delay <= R_orbit / c ~ 23.4 ms.
        assert!(bc.roemer_sc_s.abs() <= 0.025);
        // Spacecraft Lorentz term <= R * v_earth / c^2 ~ 2.4 us.
        assert!(bc.lorentz_sc_s.abs() <= 3.0e-6);
        // Shapiro term is O(10 us) near opposition.
        assert!(bc.shapiro_s.abs() < 20.0e-6);

        // Verify full FITS barycenter round-trip (including LAXPC Format A without MJDREF in HDU 0).
        let dir = tempdir().unwrap();
        let orb_path = dir.path().join("test.orb");
        let in_evt = dir.path().join("in_evt.fits");
        let out_evt = dir.path().join("out_bary.fits");

        let meta = OgipMeta {
            instrume: "LAXPC".into(),
            tstart: t0,
            tstop: t0 + 900.0,
            exposure: 500.0,
            ..Default::default()
        };
        let p0 = Hdu::empty_primary();
        let orb_hdu = build_orbit_hdu(&times, &pos_km, &vel_kms, &meta).unwrap();
        write_fits(&orb_path, &mut [p0.clone(), orb_hdu], true).unwrap();

        let evt_times = vec![t0 + 10.0, t0 + 25.0, t0 + 50.0];
        let evt_hdu = BinTableBuilder::new("EVENTS")
            .add_f64("TIME", Some("s"), evt_times.clone())
            .add_i16("CHANNEL", None, vec![10, 20, 30])
            .header_i64("MJDREFI", 55197, "MJD ref")
            .header_f64("MJDREFF", 0.0, "MJD ref frac")
            .header_f64("TSTART", t0 + 10.0, "start")
            .header_f64("TSTOP", t0 + 50.0, "stop")
            .build()
            .unwrap();
        let gti = GtiSet::from_pairs(&[(t0 + 10.0, t0 + 50.0)]);
        let gti_hdu = gti.to_fits_hdu("GTI", &meta).unwrap();
        write_fits(&in_evt, &mut [p0, evt_hdu, gti_hdu], true).unwrap();

        let summary = barycenter_fits(
            &in_evt,
            &out_evt,
            &orb_path,
            83.6331,
            22.0145,
            &BaryFitsOptions::default(),
        )
        .unwrap();
        assert_eq!(summary.events_corrected, 3);
        assert_eq!(summary.gti_rows_corrected, 1);

        let out_fits = FitsFile::open(&out_evt).unwrap();
        assert_eq!(
            out_fits.hdu(0).unwrap().header().get_str("TIMESYS"),
            Some("TDB")
        );
        assert_eq!(
            out_fits.hdu(1).unwrap().header().get_str("TIMEREF"),
            Some("SOLARSYSTEM")
        );
        assert_eq!(out_fits.hdu(1).unwrap().verify_checksum(), (true, true));
        let out_times = out_fits
            .hdu_by_name("EVENTS")
            .unwrap()
            .as_bintable()
            .unwrap()
            .read_col_f64("TIME")
            .unwrap();
        assert!((out_times[1] - bc.t_tdb_s).abs() < 1e-9);
    }

    #[test]
    fn caldb_index_query_works() {
        let dir = tempdir().unwrap();
        let indx_path = dir.path().join("caldb.indx");
        let p0 = Hdu::empty_primary();
        let cif = BinTableBuilder::new("CIF")
            .add_strings("TELESCOP", 10, vec!["ASTROSAT".into(), "ASTROSAT".into()])
            .add_strings("INSTRUME", 10, vec!["CZTI".into(), "CZTI".into()])
            .add_strings("DETNAM", 10, vec!["NONE".into(), "NONE".into()])
            .add_strings("FILTER", 10, vec!["NONE".into(), "NONE".into()])
            .add_strings("CAL_CNAM", 12, vec!["GAIN".into(), "GAIN".into()])
            .add_strings("CAL_DIR", 20, vec!["bcf".into(), "bcf".into()])
            .add_strings(
                "CAL_FILE",
                32,
                vec!["gain_v01.fits".into(), "gain_v02.fits".into()],
            )
            .add_i16("CAL_XNO", None, vec![1, 1])
            .add_strings(
                "CAL_VSD",
                12,
                vec!["2015-09-28".into(), "2016-05-01".into()],
            )
            .add_strings("CAL_VST", 10, vec!["00:00:00".into(), "00:00:00".into()])
            .add_f64("REF_TIME", None, vec![57293.0, 57509.0])
            .add_i16("CAL_QUAL", None, vec![0, 0])
            .build()
            .unwrap();
        write_fits(&indx_path, &mut [p0, cif], true).unwrap();

        let caldb = CaldbIndex::open(dir.path(), None).unwrap();
        // Observation on MJD 57400 (Jan 2016) should pick v01; MJD 57600 (Jul 2016) should pick v02!
        let best_early = caldb
            .query_best("ASTROSAT", "CZTI", Some("Q0"), "GAIN", Some(57400.0), None)
            .unwrap();
        assert_eq!(best_early.cal_file, "gain_v01.fits");

        let best_late = caldb
            .query_best("ASTROSAT", "CZTI", Some("Q0"), "GAIN", Some(57600.0), None)
            .unwrap();
        assert_eq!(best_late.cal_file, "gain_v02.fits");
    }

    #[test]
    fn real_astrosat_datasets_integration() {
        let Some(data_root) = test_data_root() else {
            eprintln!("Skipping real AstroSat datasets test (ASTROSAT_TEST_DATA not set)");
            return;
        };
        let caldb_root = data_root.join("caldb/czti");
        if !caldb_root.exists() {
            return;
        }

        // 1. Real CZTI CALDB CIF query.
        let caldb = CaldbIndex::open(&caldb_root, None).expect("open real CZTI caldb.indx");
        assert!(!caldb.entries().is_empty());
        let gain = caldb
            .query_best("ASTROSAT", "CZTI", None, "GAIN", Some(197_000_000.0), None)
            .expect("find CZTI GAIN in real CALDB");
        assert!(
            gain.full_path.exists(),
            "GAIN path missing: {:?}",
            gain.full_path
        );
        let badpix = caldb
            .query_best(
                "ASTROSAT",
                "CZTI",
                None,
                "BADPIX",
                Some(197_000_000.0),
                None,
            )
            .expect("find CZTI BADPIX in real CALDB");
        assert!(
            badpix.full_path.exists(),
            "BADPIX path missing: {:?}",
            badpix.full_path
        );

        // 2. Real CZTI ObsID 9000000406 TCT, MKF, ORB.
        let czti_l1 =
            data_root.join("sample/czti/czti_sample_data/20160331_T01_112T01_9000000406_level1");
        let czti_tct =
            CztiTct::from_fits(czti_l1.join("aux/AS1T01_112T01_9000000406czt_level1.tct"))
                .expect("read real CZTI TCT");
        assert!(czti_tct.num_segments() >= 1);

        let czti_mkf = MkfTable::from_fits(czti_l1.join("AS1T01_112T01_9000000406czt_level2.mkf"))
            .expect("read real CZTI MKF");
        assert!(czti_mkf.len() > 100);
        assert!(czti_mkf.column("ELV").is_some());

        let czti_orb = OrbitTable::from_fits(
            data_root.join("sample/czti_orb/AS1T01_112T01_9000000406czt_level1.orb"),
        )
        .expect("read real CZTI ORB");
        assert!(czti_orb.len() > 100);
        let mid_t = 0.5 * (czti_orb.tstart() + czti_orb.tstop());
        let st = czti_orb.interpolate(mid_t).expect("interp real CZTI ORB");
        let r_km = (st.pos_m[0].powi(2) + st.pos_m[1].powi(2) + st.pos_m[2].powi(2)).sqrt() * 1e-3;
        assert!(
            (6900.0..7200.0).contains(&r_km),
            "AstroSat LEO orbital radius should be ~7028 km, got {r_km:.1} km"
        );

        // 3. Real LAXPC ObsID 9000000252 (Crab) TCT, MKF, ORB + real barycentric FITS correction.
        let laxpc_aux =
            data_root.join("sample/laxpc_l1/20160107_G02_010T01_9000000252_level1/laxpc/01509/aux");
        let laxpc_tct_path = laxpc_aux.join("AS1G02_010T01_9000000252lxp_level1.tct");
        let laxpc_orb_path = laxpc_aux.join("aux1/AS1G02_010T01_9000000252lxp_level1.orb");

        let laxpc_tct = LaxpcTct::from_fits(&laxpc_tct_path).expect("read real LAXPC TCT");
        assert!(laxpc_tct.len() > 10);

        let laxpc_orb = OrbitTable::from_fits(&laxpc_orb_path).expect("read real LAXPC ORB");
        assert!(laxpc_orb.len() > 10);
        let orb_mid = 0.5 * (laxpc_orb.tstart() + laxpc_orb.tstop());
        let calc = BaryCalculator::new(
            83.6331,
            22.0145,
            CoordFrame::Icrs,
            laxpc_orb,
            BaryEphemeris::analytical(),
        );
        let bc = calc
            .correct_time(orb_mid)
            .expect("barycenter Crab timestamp");
        assert!(
            bc.roemer_earth_s > 400.0 && bc.roemer_earth_s < 510.0,
            "Crab Jan-2016 Roemer should be ~+460 s, got {} s",
            bc.roemer_earth_s
        );
    }

    #[test]
    fn safety_edge_cases_nan_double_bary_and_primary_dates() {
        // 1. ISO-8601 never panics on NaN / Inf / extreme values.
        assert_eq!(astrosat_utc_to_iso8601(f64::NAN), "0000-00-00T00:00:00.000");
        assert_eq!(
            astrosat_utc_to_iso8601(f64::INFINITY),
            "0000-00-00T00:00:00.000"
        );
        assert_eq!(astrosat_utc_to_iso8601(1.0e30), "0000-00-00T00:00:00.000");

        // 2. CztiTct rejects NaN/Inf cleanly.
        let czti =
            CztiTct::new(TctTable::from_pairs(vec![100.0, 200.0], vec![10.0, 110.0]).unwrap())
                .unwrap();
        assert!(czti.interpolate(f64::NAN, 2.0, None).is_err());
        assert!(czti.interpolate(f64::INFINITY, 2.0, None).is_err());

        // 3. OrbitTable rejects NaN interpolation & empty 0-row ORBIT FITS cleanly.
        let orb = OrbitTable::from_arrays(
            vec![100.0, 110.0],
            vec![[7000.0, 0.0, 0.0], [6999.0, 75.0, 0.0]],
            vec![[0.0, 7.5, 0.0], [-0.08, 7.5, 0.0]],
        )
        .unwrap();
        assert!(orb.interpolate(f64::NAN).is_err());

        let dir = tempdir().unwrap();
        let empty_orb = dir.path().join("empty.orb");
        let meta = OgipMeta::default();
        let p0 = Hdu::empty_primary();
        let empty_hdu = build_orbit_hdu(&[], &[], &[], &meta).unwrap();
        write_fits(&empty_orb, &mut [p0.clone(), empty_hdu], false).unwrap();
        assert!(OrbitTable::from_fits(&empty_orb).is_err());

        // 4. barycenter_fits updates Primary DATE-OBS/DATE-END from global TSTART/TSTOP
        //    and rejects double-barycentering a file already in TIMESYS='TDB'.
        let t0 = mjd_utc_to_astrosat_utc(57394.0);
        let orb_path = dir.path().join("ok.orb");
        let times = vec![t0, t0 + 10.0, t0 + 20.0, t0 + 30.0];
        let pos = vec![[7000.0, 0.0, 0.0]; 4];
        let vel = vec![[0.0, 7.5, 0.0]; 4];
        let orb_hdu = build_orbit_hdu(&times, &pos, &vel, &meta).unwrap();
        write_fits(&orb_path, &mut [p0.clone(), orb_hdu], false).unwrap();

        let in_evt = dir.path().join("in.evt");
        let out_bary = dir.path().join("bary.evt");
        let out_bary2 = dir.path().join("bary2.evt");
        let mut p_in = Hdu::empty_primary();
        p_in.header.set_f64("TSTART", t0, "");
        p_in.header.set_f64("TSTOP", t0 + 29.0, "");
        let evt = BinTableBuilder::new("EVENTS")
            .add_f64("TIME", Some("s"), vec![t0 + 5.0, t0 + 15.0])
            .header_str("TIMESYS", "UTC", "")
            .header_i64("MJDREFI", 55197, "")
            .header_f64("MJDREFF", 0.0, "")
            .build()
            .unwrap();
        write_fits(&in_evt, &mut [p_in, evt], false).unwrap();

        let s = barycenter_fits(
            &in_evt,
            &out_bary,
            &orb_path,
            83.6331,
            22.0145,
            &BaryFitsOptions::default(),
        )
        .unwrap();
        let f = FitsFile::open(&out_bary).unwrap();
        let p_hdr = f.hdu(0).unwrap().header();
        // When Primary already had its own TSTART/TSTOP, Primary keeps its own barycentered bounds
        // and DATE-OBS/DATE-END match them consistently (never inflated by aux HDUs).
        let p_tstart = p_hdr.get_f64("TSTART").unwrap();
        let p_tstop = p_hdr.get_f64("TSTOP").unwrap();
        assert!(p_tstart < s.tstart_tdb.unwrap() && p_tstop > s.tstop_tdb.unwrap());
        assert_eq!(
            p_hdr.get_str("DATE-OBS"),
            Some(astrosat_utc_to_iso8601(p_tstart).as_str())
        );
        assert_eq!(
            p_hdr.get_str("DATE-END"),
            Some(astrosat_utc_to_iso8601(p_tstop).as_str())
        );

        // When Primary lacks TSTART/TSTOP, it inherits global_tstart/global_tstop + matching dates.
        let in_no_ts = dir.path().join("in_nots.evt");
        let out_no_ts = dir.path().join("bary_nots.evt");
        let evt2 = BinTableBuilder::new("EVENTS")
            .add_f64("TIME", Some("s"), vec![t0 + 5.0, t0 + 15.0])
            .header_str("TIMESYS", "UTC", "")
            .header_i64("MJDREFI", 55197, "")
            .header_f64("MJDREFF", 0.0, "")
            .build()
            .unwrap();
        write_fits(&in_no_ts, &mut [Hdu::empty_primary(), evt2], false).unwrap();
        let s2 = barycenter_fits(
            &in_no_ts,
            &out_no_ts,
            &orb_path,
            83.6331,
            22.0145,
            &BaryFitsOptions::default(),
        )
        .unwrap();
        let f2 = FitsFile::open(&out_no_ts).unwrap();
        let p2 = f2.hdu(0).unwrap().header();
        assert_eq!(
            p2.get_str("DATE-OBS"),
            Some(astrosat_utc_to_iso8601(s2.tstart_tdb.unwrap()).as_str())
        );
        assert_eq!(
            p2.get_str("DATE-END"),
            Some(astrosat_utc_to_iso8601(s2.tstop_tdb.unwrap()).as_str())
        );

        // Re-running barycenter_fits on an already-TDB file MUST error (no silent double-shift).
        assert!(barycenter_fits(
            &out_bary,
            &out_bary2,
            &orb_path,
            83.6331,
            22.0145,
            &BaryFitsOptions::default(),
        )
        .is_err());

        // 4b. 0-row EVENTS extension carrying UTC TSTART/TSTOP MUST still barycenter its header
        //     TSTART/TSTOP & DATE-OBS/DATE-END (and unsorted GTI-only FITS uses min/max bounds).
        let in_empty_evt = dir.path().join("in_empty_evt.fits");
        let out_empty_evt = dir.path().join("out_empty_evt.fits");
        let empty_evt_hdu = BinTableBuilder::new("Q3")
            .add_f64("TIME", Some("s"), vec![])
            .header_str("TIMESYS", "UTC", "")
            .header_i64("MJDREFI", 55197, "")
            .header_f64("MJDREFF", 0.0, "")
            .header_f64("TSTART", t0 + 2.0, "")
            .header_f64("TSTOP", t0 + 25.0, "")
            .build()
            .unwrap();
        let unsorted_gti = BinTableBuilder::new("GTI")
            .add_f64("START", Some("s"), vec![t0 + 15.0, t0 + 3.0])
            .add_f64("STOP", Some("s"), vec![t0 + 28.0, t0 + 10.0])
            .header_str("TIMESYS", "UTC", "")
            .header_i64("MJDREFI", 55197, "")
            .header_f64("MJDREFF", 0.0, "")
            .build()
            .unwrap();
        write_fits(
            &in_empty_evt,
            &mut [Hdu::empty_primary(), empty_evt_hdu, unsorted_gti],
            false,
        )
        .unwrap();
        let s_empty = barycenter_fits(
            &in_empty_evt,
            &out_empty_evt,
            &orb_path,
            83.6331,
            22.0145,
            &BaryFitsOptions::default(),
        )
        .unwrap();
        let f_empty = FitsFile::open(&out_empty_evt).unwrap();
        let q3_hdr = f_empty.hdu_by_name("Q3").unwrap().header();
        let q3_ts = q3_hdr.get_f64("TSTART").unwrap();
        let q3_te = q3_hdr.get_f64("TSTOP").unwrap();
        // Crab Jan-2016 shift is ~+530 s (TT-UTC ~68 s + Roemer ~460 s); must NOT remain UTC!
        assert!(q3_ts > t0 + 400.0 && q3_te > t0 + 400.0);
        assert_eq!(
            q3_hdr.get_str("DATE-OBS"),
            Some(astrosat_utc_to_iso8601(q3_ts).as_str())
        );
        // Unsorted GTI min/max propagated cleanly to GTI header and Primary fallback.
        let gti_hdr = f_empty.hdu_by_name("GTI").unwrap().header();
        assert!(gti_hdr.get_f64("TSTART").unwrap() < gti_hdr.get_f64("TSTOP").unwrap());
        assert!((s_empty.tstart_tdb.unwrap() - gti_hdr.get_f64("TSTART").unwrap()).abs() < 1e-6);
        assert!((s_empty.tstop_tdb.unwrap() - gti_hdr.get_f64("TSTOP").unwrap()).abs() < 1e-6);

        // 5. Real NASA HEASARC FITS JPLEPH.405 & JPLEPH.200 support (when ASTROSAT_TEST_DATA is set).
        if let Some(data_root) = test_data_root() {
            let jpl405 = data_root.join("ephem/JPLEPH.405");
            let jpl200 = data_root.join("ephem/JPLEPH.200");
            if jpl405.exists() && jpl200.exists() {
                let e405 =
                    BaryEphemeris::from_jpl_file(&jpl405).expect("load HEASARC FITS JPLEPH.405");
                assert_eq!(e405.plephem_name(), "JPL-DE405");
                let e200 =
                    BaryEphemeris::from_jpl_file(&jpl200).expect("load HEASARC FITS JPLEPH.200");
                assert_eq!(e200.plephem_name(), "JPL-DE200");

                let orb_ok = OrbitTable::from_fits(&orb_path).unwrap();
                let calc405 =
                    BaryCalculator::new(83.6331, 22.0145, CoordFrame::Icrs, orb_ok.clone(), e405);
                let calc200 = BaryCalculator::new(83.6331, 22.0145, CoordFrame::Fk5, orb_ok, e200);
                // DE200 + FK5 skips FK5->ICRS bias rotation (matches raw unit vector).
                assert_eq!(
                    calc200.unit_vector_icrs(),
                    source_unit_vector_icrs(83.6331, 22.0145, CoordFrame::Icrs)
                );
                let b405 = calc405.correct_time(t0 + 10.0).unwrap();
                let b200 = calc200.correct_time(t0 + 10.0).unwrap();
                // Physical DE200 (1982) vs DE405 (1998) Voyager outer-planet mass shift is ~1.5 ms.
                assert!(
                    (b405.t_tdb_s - b200.t_tdb_s).abs() < 3.0e-3,
                    "DE405 vs DE200 diff too large: {} s",
                    (b405.t_tdb_s - b200.t_tdb_s).abs()
                );

                // HEASARC FITS JPLEPH.405 must match raw JPL binary lnxp1600p2200.405 to < 1 ps!
                let raw405 = data_root.join("ephem/lnxp1600p2200.405");
                if raw405.exists() {
                    let eraw =
                        BaryEphemeris::from_jpl_file(&raw405).expect("load raw binary DE405");
                    let orb_ok2 = OrbitTable::from_fits(&orb_path).unwrap();
                    let calc_raw =
                        BaryCalculator::new(83.6331, 22.0145, CoordFrame::Icrs, orb_ok2, eraw);
                    let braw = calc_raw.correct_time(t0 + 10.0).unwrap();
                    assert!(
                        (b405.t_tdb_s - braw.t_tdb_s).abs() < 1e-11,
                        "HEASARC FITS JPLEPH.405 vs raw binary DE405 mismatch: {} s",
                        (b405.t_tdb_s - braw.t_tdb_s).abs()
                    );
                }
            }
        }
    }

    #[test]
    fn jpl_de440t_ncon_gt_400_and_mmap_roundtrip() {
        // Construct a synthetic little-endian raw JPL DE440t binary file with ncon = 500 (> 400),
        // placing ipt[13] (rptr) and ipt[14] (tptr, TT-TDB, ndim=1) after 6*(500-400)=600 bytes at 2856.
        // tail_off = 2856 + 600 = 3456; ipt[13] at 3456..3468, ipt[14] at 3468..3480.
        let jd_start = 2_457_388.5;
        let jd_end = 2_457_420.5;
        let span_days = 32.0;
        let ncon = 500i32;
        // Layout 1-based f64 offsets inside a data record:
        // [0..2]: t_start, t_end
        // EMB (idx 2): start=3, ncf=2, nsub=1 (6 f64s: 3..8)
        // Moon (idx 9): start=9, ncf=2, nsub=1 (6 f64s: 9..14)
        // Sun (idx 10): start=15, ncf=2, nsub=1 (6 f64s: 15..20)
        // rptr (idx 13): start=21, ncf=2, nsub=1 (6 f64s: 21..26)
        // tptr (idx 14, ndim=1): start=27, ncf=2, nsub=1 (2 f64s: 27..28) -> ncoeff = 28!
        // Note: make rec_bytes = 28 * 8 = 224? Wait: header record must be >= 4096 bytes -> pad ncoeff or
        // put tptr starting at 515 so ncoeff = 516 (rec_bytes = 4128 >= 4096) so record 2 starts cleanly!
        let ncoeff = 516usize;
        let rec_bytes = ncoeff * 8; // 4128 bytes
        let mut buf = vec![0u8; rec_bytes * 3]; // 2 header records + 1 data record

        let write_f64 = |b: &mut [u8], off: usize, v: f64| {
            b[off..off + 8].copy_from_slice(&v.to_le_bytes());
        };
        let write_i32 = |b: &mut [u8], off: usize, v: i32| {
            b[off..off + 4].copy_from_slice(&v.to_le_bytes());
        };

        write_f64(&mut buf, 2652, jd_start);
        write_f64(&mut buf, 2660, jd_end);
        write_f64(&mut buf, 2668, span_days);
        write_i32(&mut buf, 2676, ncon);
        write_f64(&mut buf, 2680, 149_597_870.7);
        write_f64(&mut buf, 2688, 81.300569);
        write_i32(&mut buf, 2840, 440); // DE440t

        // ipt[2] (EMB), ipt[9] (Moon), ipt[10] (Sun)
        let write_ipt = |b: &mut [u8], base_off: usize, s: i32, c: i32, n: i32| {
            b[base_off..base_off + 4].copy_from_slice(&s.to_le_bytes());
            b[base_off + 4..base_off + 8].copy_from_slice(&c.to_le_bytes());
            b[base_off + 8..base_off + 12].copy_from_slice(&n.to_le_bytes());
        };
        write_ipt(&mut buf, 2696 + 2 * 12, 3, 2, 1);
        write_ipt(&mut buf, 2696 + 9 * 12, 9, 2, 1);
        write_ipt(&mut buf, 2696 + 10 * 12, 15, 2, 1);

        // tail_off = 2856 + 6 * (500 - 400) = 3456
        write_ipt(&mut buf, 3456, 21, 2, 1); // ipt[13] (ndim=3) -> 21..26
        write_ipt(&mut buf, 3468, 515, 2, 1); // ipt[14] (ndim=1) -> 515..516 -> ncoeff = 516

        // Populate data record 0 (at byte offset 2 * rec_bytes)
        let d0 = 2 * rec_bytes;
        write_f64(&mut buf, d0, jd_start);
        write_f64(&mut buf, d0 + 8, jd_end);
        // EMB constant X = 1.5e8 km, Y = 2.0e7 km, Z = 1.0e7 km (Chebyshev c0)
        write_f64(&mut buf, d0 + (3 - 1) * 8, 1.5e8);
        write_f64(&mut buf, d0 + (5 - 1) * 8, 2.0e7);
        write_f64(&mut buf, d0 + (7 - 1) * 8, 1.0e7);
        // Moon = 0, Sun X = 5.0e5 km
        write_f64(&mut buf, d0 + (15 - 1) * 8, 5.0e5);

        let dir = tempdir().unwrap();
        let eph_path = dir.path().join("synth_440t.eph");
        std::fs::write(&eph_path, &buf).unwrap();

        let de = JplDeEphemeris::open(&eph_path).expect("open mmap DE440t");
        assert_eq!(de.numde, 440);
        // Verify Clone works with Arc<Mmap>.
        let de_clone = de.clone();
        let st = de_clone.earth_and_sun_state(jd_start + 10.0, 0.0).unwrap();
        assert!((st.earth_pos_m[0] - 1.5e11).abs() < 1.0);
        assert!((st.earth_pos_m[1] - 2.0e10).abs() < 1.0);
        assert!((st.sun_pos_m[0] - 5.0e8).abs() < 1.0);

        // Truncated header for huge ncon must fail cleanly with Err (not panic).
        let mut bad_buf = buf[..4096].to_vec();
        bad_buf[2676..2680].copy_from_slice(&900i32.to_le_bytes());
        let bad_path = dir.path().join("bad_ncon.eph");
        std::fs::write(&bad_path, &bad_buf).unwrap();
        assert!(JplDeEphemeris::open(&bad_path).is_err());
    }

    #[test]
    fn time_frame_mjdref_timesys_timeunit_and_assume_utc() {
        let t0 = mjd_utc_to_astrosat_utc(57394.0); // 2016-01-07 UTC (TAI-UTC = 36, TT-UTC = 68.184)
        let mut times = Vec::new();
        let mut pos_km = Vec::new();
        let mut vel_kms = Vec::new();
        for i in 0..20 {
            times.push(t0 - 120.0 + (i as f64) * 20.0);
            pos_km.push([7000.0, 0.0, 0.0]);
            vel_kms.push([0.0, 7.5, 0.0]);
        }
        let orb = OrbitTable::from_arrays(times.clone(), pos_km.clone(), vel_kms.clone()).unwrap();

        // Baseline: AstroSat UTC seconds since 55197.0
        let calc_utc = BaryCalculator::new(
            83.6331,
            22.0145,
            CoordFrame::Icrs,
            orb.clone(),
            BaryEphemeris::analytical(),
        );
        let ref_bc = calc_utc.correct_time(t0 + 25.0).unwrap();

        // Equivalent instant expressed in TT days since MJD 51910.0 (Swift-like MJDREF + TIMEUNIT=d)
        let t_tt_astrosat_s = astrosat_utc_to_tt_sec(t0 + 25.0);
        let t_tt_days_since_51910 =
            ((55197.0 - 51910.0) * SECS_PER_DAY + t_tt_astrosat_s) / SECS_PER_DAY;
        let calc_tt_days = calc_utc.clone().with_time_frame(TimeFrame {
            mjdrefi: 51910,
            mjdreff: 0.0,
            timesys: InputTimeSys::Tt,
            timeunit: TimeUnit::Days,
        });
        let bc_days = calc_tt_days.correct_time(t_tt_days_since_51910).unwrap();
        let expected_tdb_days =
            ((55197.0 - 51910.0) * SECS_PER_DAY + ref_bc.t_tdb_s) / SECS_PER_DAY;
        assert!(
            (bc_days.t_tdb_s - expected_tdb_days).abs() * SECS_PER_DAY < 1e-6,
            "TT days TDB mismatch: {} vs {}",
            bc_days.t_tdb_s,
            expected_tdb_days
        );

        // Equivalent instant in TAI seconds since MJD 55197.0
        let t_tai_s = (t0 + 25.0) + 36.0;
        let calc_tai = calc_utc.clone().with_time_frame(TimeFrame {
            mjdrefi: 55197,
            mjdreff: 0.0,
            timesys: InputTimeSys::Tai,
            timeunit: TimeUnit::Seconds,
        });
        let bc_tai = calc_tai.correct_time(t_tai_s).unwrap();
        assert!((bc_tai.t_tdb_s - ref_bc.t_tdb_s).abs() < 1e-8);

        // FITS file with quirky ISSDC-style TIMESYS='TT' + MJDREF=55197.0 (no MJDREFI/MJDREFF)
        let dir = tempdir().unwrap();
        let orb_path = dir.path().join("orb.fits");
        let meta = OgipMeta::default();
        write_fits(
            &orb_path,
            &mut [
                Hdu::empty_primary(),
                build_orbit_hdu(&times, &pos_km, &vel_kms, &meta).unwrap(),
            ],
            false,
        )
        .unwrap();

        let in_lc = dir.path().join("issdc_quirky.lc");
        let mut p0 = Hdu::empty_primary();
        p0.header.set_str("TIMESYS", "TT", "");
        p0.header.set_f64("MJDREF", 55197.0, "");
        let evt = BinTableBuilder::new("RATE")
            .add_f64("TIME", Some("s"), vec![t0 + 25.0])
            .add_f64("RATE", Some("count/s"), vec![100.0])
            .header_f64("MJDREF", 55197.0, "")
            .header_str("TIMEDEL", "1       ", "")
            .header_i64("TIMEPIXR", 0, "")
            .build()
            .unwrap();
        write_fits(&in_lc, &mut [p0, evt], false).unwrap();

        let out_tt = dir.path().join("out_tt.lc");
        let out_utc = dir.path().join("out_utc.lc");
        barycenter_fits_with_options(
            &in_lc,
            &out_tt,
            &orb_path,
            83.6331,
            22.0145,
            &BaryFitsOptions::default(),
            &BaryExtraOptions::default(),
        )
        .unwrap();
        barycenter_fits_with_options(
            &in_lc,
            &out_utc,
            &orb_path,
            83.6331,
            22.0145,
            &BaryFitsOptions::default(),
            &BaryExtraOptions {
                assume_utc: true,
                ..Default::default()
            },
        )
        .unwrap();

        let t_tt_out = FitsFile::open(&out_tt)
            .unwrap()
            .hdu(1)
            .unwrap()
            .as_bintable()
            .unwrap()
            .read_col_f64("TIME")
            .unwrap()[0];
        let t_utc_out = FitsFile::open(&out_utc)
            .unwrap()
            .hdu(1)
            .unwrap()
            .as_bintable()
            .unwrap()
            .read_col_f64("TIME")
            .unwrap()[0];
        // Difference between treating timestamp as TT vs UTC is ~68.184 s!
        assert!(
            ((t_utc_out - t_tt_out) - (36.0 + TT_MINUS_TAI)).abs() < 0.05,
            "assume_utc vs TT diff unexpected: {}",
            t_utc_out - t_tt_out
        );
        // With TIMEPIXR=0 and TIMEDEL='1       ', TSTART = t_utc_out and TSTOP = t_utc_out + 1.0
        // (FITS 16-sig-fig header card precision at ~1.9e8 s is < 1e-7 s).
        let r_hdr = FitsFile::open(&out_utc).unwrap();
        let h1 = r_hdr.hdu(1).unwrap().header();
        assert!((h1.get_f64("TSTART").unwrap() - t_utc_out).abs() < 1e-7);
        assert!((h1.get_f64("TSTOP").unwrap() - (t_utc_out + 1.0)).abs() < 1e-7);
        assert_eq!(header_f64_lenient(h1, "TIMEDEL"), Some(1.0));
        assert!((lightcurve_bin_center_offset(h1, Some(1.0)) - 0.5).abs() < 1e-12);

        // Already-TDB file MUST still be rejected even with assume_utc = true.
        let out_fail = dir.path().join("fail.lc");
        assert!(barycenter_fits_with_options(
            &out_utc,
            &out_fail,
            &orb_path,
            83.6331,
            22.0145,
            &BaryFitsOptions::default(),
            &BaryExtraOptions {
                assume_utc: true,
                ..Default::default()
            },
        )
        .is_err());
    }

    #[test]
    fn auxiliary_hdu_timing_header_updates() {
        let t0 = mjd_utc_to_astrosat_utc(57394.0);
        let dir = tempdir().unwrap();
        let orb_path = dir.path().join("orb.fits");
        let meta = OgipMeta::default();
        let times = vec![t0, t0 + 20.0, t0 + 40.0];
        let pos = vec![[7000.0, 0.0, 0.0]; 3];
        let vel = vec![[0.0, 7.5, 0.0]; 3];
        write_fits(
            &orb_path,
            &mut [
                Hdu::empty_primary(),
                build_orbit_hdu(&times, &pos, &vel, &meta).unwrap(),
            ],
            false,
        )
        .unwrap();

        let in_fits = dir.path().join("aux.fits");
        let out_fits = dir.path().join("aux_bary.fits");
        let evt = BinTableBuilder::new("EVENTS")
            .add_f64("TIME", Some("s"), vec![t0 + 5.0, t0 + 15.0])
            .header_str("TIMESYS", "UTC", "")
            .header_i64("MJDREFI", 55197, "")
            .header_f64("MJDREFF", 0.0, "")
            .build()
            .unwrap();
        // Auxiliary extension with NO TIME/START/STOP columns, only TSTART/TSTOP/TIME-OBS/TIME-END headers.
        let aux = BinTableBuilder::new("VETO_STATS")
            .add_i32("COUNTS", None, vec![123, 456])
            .header_str("TIMESYS", "UTC", "")
            .header_f64("TSTART", t0 + 5.0, "")
            .header_f64("TSTOP", t0 + 15.0, "")
            .header_str("TIME-OBS", "00:00:05.000", "")
            .header_str("TIME-END", "00:00:15.000", "")
            .build()
            .unwrap();
        write_fits(&in_fits, &mut [Hdu::empty_primary(), evt, aux], false).unwrap();

        barycenter_fits(
            &in_fits,
            &out_fits,
            &orb_path,
            83.6331,
            22.0145,
            &BaryFitsOptions::default(),
        )
        .unwrap();

        let opened = FitsFile::open(&out_fits).unwrap();
        let veto_hdr = opened.hdu_by_name("VETO_STATS").unwrap().header();
        assert_eq!(veto_hdr.get_str("TIMESYS"), Some("TDB"));
        assert_eq!(veto_hdr.get_str("TIMEREF"), Some("SOLARSYSTEM"));
        assert_eq!(veto_hdr.get_str("TREFPOS"), Some("BARYCENTER"));
        assert!(veto_hdr.get_f64("TSTART").unwrap() > t0 + 400.0);
        assert!(veto_hdr.get_f64("TSTOP").unwrap() > t0 + 400.0);
        assert!(veto_hdr.get_str("TIME-OBS").unwrap() != "00:00:05.000");
        assert!(veto_hdr.get_f64("TIERRELA").is_some());
        assert!(veto_hdr.get_f64("TIERABSO").is_some());
    }

    #[test]
    fn leapsec_and_clock_corrections() {
        // 1. Test LeapSecondTable::from_tai_utc_str (pre-1972 drift + post-1972 step).
        let sample_tai = "\
 1968 FEB  1 =JD 2439887.5  TAI-UTC=   4.2131700 S + (MJD - 39126.) X 0.002592 S
 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S
 2017 JAN  1 =JD 2457754.5  TAI-UTC=  37.0       S + (MJD - 41317.) X 0.0      S
 2028 JAN  1 =JD 2461771.5  TAI-UTC=  38.0       S + (MJD - 41317.) X 0.0      S
";
        let ls = LeapSecondTable::from_tai_utc_str(sample_tai).unwrap();
        assert_eq!(ls.entries().len(), 4);
        assert!(
            (ls.tai_minus_utc_mjd(40000.0) - (4.21317 + (40000.0 - 39126.0) * 0.002592)).abs()
                < 1e-12
        );
        assert_eq!(ls.tai_minus_utc_mjd(57754.0), 37.0);
        assert_eq!(ls.tai_minus_utc_mjd(62000.0), 38.0);

        // 2. Test synthetic FITS leapsec.fits (no EXTNAME, incremental LEAPSECS column + 10.0 base).
        let dir = tempdir().unwrap();
        let ls_fits_path = dir.path().join("leapsec.fits");
        let ls_hdu = BinTableBuilder::new("")
            .add_f64("MJD", Some("d"), vec![41317.0, 41499.0, 57754.0])
            .add_f64("LEAPSECS", Some("s"), vec![0.0, 1.0, 1.0])
            .header_str("CCNM0001", "LEAPSECS", "")
            .build()
            .unwrap();
        write_fits(&ls_fits_path, &mut [Hdu::empty_primary(), ls_hdu], false).unwrap();
        let ls_fits = LeapSecondTable::from_file(&ls_fits_path).unwrap();
        assert_eq!(ls_fits.tai_minus_utc_mjd(41317.0), 10.0);
        assert_eq!(ls_fits.tai_minus_utc_mjd(41499.0), 11.0);
        assert_eq!(ls_fits.tai_minus_utc_mjd(57754.0), 12.0);

        // 3. Test clock_offset_s and FITS NuSTAR-style clock_file (C0 in us -> 1e-6 s, CLOCKAPP=T).
        let t0 = mjd_utc_to_astrosat_utc(57394.0);
        let orb_path = dir.path().join("orb.fits");
        let meta = OgipMeta::default();
        write_fits(
            &orb_path,
            &mut [
                Hdu::empty_primary(),
                build_orbit_hdu(
                    &[t0, t0 + 20.0, t0 + 40.0],
                    &[[7000.0, 0.0, 0.0]; 3],
                    &[[0.0, 7.5, 0.0]; 3],
                    &meta,
                )
                .unwrap(),
            ],
            false,
        )
        .unwrap();

        let in_evt = dir.path().join("evt.fits");
        let evt = BinTableBuilder::new("EVENTS")
            .add_f64("TIME", Some("s"), vec![t0 + 10.0])
            .header_str("TIMESYS", "UTC", "")
            .header_i64("MJDREFI", 55197, "")
            .header_f64("MJDREFF", 0.0, "")
            .build()
            .unwrap();
        write_fits(&in_evt, &mut [Hdu::empty_primary(), evt], false).unwrap();

        let clk_fits_path = dir.path().join("clock.fits");
        let clk_hdu = BinTableBuilder::new("CLOCK")
            .add_f64("TSTART", Some("s"), vec![t0])
            .add_f64("TSTOP", Some("s"), vec![t0 + 100.0])
            .add_f64("TIMEZERO", Some("s"), vec![0.0])
            .add_f64("C0", Some("us"), vec![500_000.0]) // +0.5 s
            .add_f64("C1", Some("us/d"), vec![0.0])
            .add_f64("C2", Some("us/d2"), vec![0.0])
            .header_f64("TIERABSO", 0.002, "")
            .header_f64("TIERRELA", 1e-7, "")
            .build()
            .unwrap();
        write_fits(&clk_fits_path, &mut [Hdu::empty_primary(), clk_hdu], false).unwrap();

        let out_base = dir.path().join("out_base.fits");
        let out_clk = dir.path().join("out_clk.fits");
        barycenter_fits(
            &in_evt,
            &out_base,
            &orb_path,
            83.6331,
            22.0145,
            &BaryFitsOptions::default(),
        )
        .unwrap();
        barycenter_fits_with_options(
            &in_evt,
            &out_clk,
            &orb_path,
            83.6331,
            22.0145,
            &BaryFitsOptions::default(),
            &BaryExtraOptions {
                clock_offset_s: Some(1.0),
                clock_file: Some(clk_fits_path),
                ..Default::default()
            },
        )
        .unwrap();

        let t_base = FitsFile::open(&out_base)
            .unwrap()
            .hdu(1)
            .unwrap()
            .as_bintable()
            .unwrap()
            .read_col_f64("TIME")
            .unwrap()[0];
        let f_clk = FitsFile::open(&out_clk).unwrap();
        let h1_clk = f_clk.hdu(1).unwrap();
        let t_clk = h1_clk.as_bintable().unwrap().read_col_f64("TIME").unwrap()[0];
        assert!(
            ((t_clk - t_base) - 1.5).abs() < 1e-3,
            "expected +1.5 s clock shift, got {}",
            t_clk - t_base
        );
        assert_eq!(h1_clk.header().get_bool("CLOCKAPP"), Some(true));
        assert_eq!(h1_clk.header().get_f64("TIERABSO"), Some(0.002));
        assert_eq!(h1_clk.header().get_f64("TIERRELA"), Some(1e-7));
    }

    #[test]
    fn real_issdc_lc_tai_utc_and_leapsec_fits_parity() {
        let Some(data_root) = test_data_root() else {
            eprintln!("Skipping real ISSDC lc/leapsec parity test (ASTROSAT_TEST_DATA not set)");
            return;
        };

        let tai_utc = data_root.join("ref_src/as1bary/as1bary/as1bary/tai-utc.dat");
        let leapsec_fits = data_root.join("ref_src/as1bary/as1bary/as1bary/leapsec.fits");
        if tai_utc.is_file() && leapsec_fits.is_file() {
            let t_asc = LeapSecondTable::from_file(&tai_utc).expect("parse real tai-utc.dat");
            let t_fit = LeapSecondTable::from_file(&leapsec_fits).expect("parse real leapsec.fits");
            let t_emb = LeapSecondTable::embedded();
            for &mjd in &[
                41317.0, 55197.0, 56109.0, 57204.0, 57394.0, 57754.0, 60000.0,
            ] {
                assert_eq!(t_asc.tai_minus_utc_mjd(mjd), t_emb.tai_minus_utc_mjd(mjd));
                assert_eq!(t_fit.tai_minus_utc_mjd(mjd), t_emb.tai_minus_utc_mjd(mjd));
            }
        }

        let lc_path = data_root.join(
            "sample/laxpc_l2/20160107_G02_010T01_9000000252_level2/laxpc/01509/lxp2/modeEA/AS1G02_010T01_9000000252lxp2EA_level2.lc",
        );
        let orb_path = data_root.join(
            "sample/laxpc_l1/20160107_G02_010T01_9000000252_level1/laxpc/01509/aux/aux1/AS1G02_010T01_9000000252lxp_level1.orb",
        );
        let jpl405 = data_root.join("ephem/JPLEPH.405");
        if lc_path.is_file() && orb_path.is_file() && jpl405.is_file() {
            let dir = tempdir().unwrap();
            let out_lc = dir.path().join("real_bary.lc");
            let opts = BaryFitsOptions {
                frame: CoordFrame::Icrs,
                ephemeris: EphemerisKind::JplDe(jpl405),
                write_checksums: true,
            };
            let extra = BaryExtraOptions {
                assume_utc: true,
                leapsec_path: if leapsec_fits.is_file() {
                    Some(leapsec_fits)
                } else {
                    None
                },
                ..Default::default()
            };
            let summary = barycenter_fits_with_options(
                &lc_path, &out_lc, &orb_path, 83.6331, 22.0145, &opts, &extra,
            )
            .expect("barycenter real ISSDC .lc");
            assert!(summary.events_corrected > 5000);
            let opened = FitsFile::open(&out_lc).unwrap();
            let h1 = opened.hdu(1).unwrap();
            assert_eq!(h1.header().get_str("TIMESYS"), Some("TDB"));
            assert_eq!(h1.verify_checksum(), (true, true));
            let times = h1.as_bintable().unwrap().read_col_f64("TIME").unwrap();
            assert!(
                (h1.header().get_f64("TSTART").unwrap() - times[0]).abs() < 1e-6,
                "TIMEPIXR=0 TSTART should match first bin start"
            );
            assert!(
                (h1.header().get_f64("TSTOP").unwrap() - (times[times.len() - 1] + 1.0)).abs()
                    < 1e-6,
                "TIMEPIXR=0 + TIMEDEL='1' TSTOP should be last bin start + 1.0"
            );
        }
    }

    #[test]
    fn out_of_orbit_aux_hdu_never_mislabeled_tdb() {
        let t0 = mjd_utc_to_astrosat_utc(57394.0);
        let dir = tempdir().unwrap();
        let orb_path = dir.path().join("orb.fits");
        let meta = OgipMeta::default();
        let times = vec![t0, t0 + 20.0, t0 + 40.0];
        let pos = vec![[7000.0, 0.0, 0.0]; 3];
        let vel = vec![[0.0, 7.5, 0.0]; 3];
        write_fits(
            &orb_path,
            &mut [
                Hdu::empty_primary(),
                build_orbit_hdu(&times, &pos, &vel, &meta).unwrap(),
            ],
            false,
        )
        .unwrap();

        let in_fits = dir.path().join("aux_oob.fits");
        let out_fits = dir.path().join("aux_oob_bary.fits");
        let out_fits_clk = dir.path().join("aux_oob_clk_bary.fits");
        let evt = BinTableBuilder::new("EVENTS")
            .add_f64("TIME", Some("s"), vec![t0 + 5.0, t0 + 15.0])
            .header_str("TIMESYS", "UTC", "")
            .header_i64("MJDREFI", 55197, "")
            .header_f64("MJDREFF", 0.0, "")
            .build()
            .unwrap();
        // Out-of-orbit auxiliary extension (5000 s before/after orbit coverage).
        let aux_oob = BinTableBuilder::new("AUX_OOB")
            .add_i32("COUNTS", None, vec![10, 20])
            .header_str("TIMESYS", "UTC", "")
            .header_f64("TSTART", t0 - 5000.0, "")
            .header_f64("TSTOP", t0 + 5000.0, "")
            .header_str("DATE-OBS", "2016-01-07T00:00:00.000", "")
            .build()
            .unwrap();
        write_fits(&in_fits, &mut [Hdu::empty_primary(), evt, aux_oob], false).unwrap();

        // Without clock file: must succeed on EVENTS while NOT relabeling AUX_OOB as TIMESYS='TDB'.
        barycenter_fits(
            &in_fits,
            &out_fits,
            &orb_path,
            83.6331,
            22.0145,
            &BaryFitsOptions::default(),
        )
        .unwrap();
        let opened = FitsFile::open(&out_fits).unwrap();
        assert_eq!(
            opened
                .hdu_by_name("EVENTS")
                .unwrap()
                .header()
                .get_str("TIMESYS"),
            Some("TDB")
        );
        let oob_hdr = opened.hdu_by_name("AUX_OOB").unwrap().header();
        assert_eq!(oob_hdr.get_str("TIMESYS"), Some("UTC"));
        assert!((oob_hdr.get_f64("TSTART").unwrap() - (t0 - 5000.0)).abs() < 1e-6);
        assert!((oob_hdr.get_f64("TSTOP").unwrap() - (t0 + 5000.0)).abs() < 1e-6);
        assert_eq!(oob_hdr.get_str("DATE-OBS"), Some("2016-01-07T00:00:00.000"));

        // With clock file covering only [t0, t0+100]: must also skip AUX_OOB without aborting.
        let clk_path = dir.path().join("clk.txt");
        std::fs::write(&clk_path, format!("{} {} 0.25\n", t0, t0 + 100.0)).unwrap();
        barycenter_fits_with_options(
            &in_fits,
            &out_fits_clk,
            &orb_path,
            83.6331,
            22.0145,
            &BaryFitsOptions::default(),
            &BaryExtraOptions {
                clock_file: Some(clk_path),
                ..Default::default()
            },
        )
        .unwrap();
        let opened_clk = FitsFile::open(&out_fits_clk).unwrap();
        assert_eq!(
            opened_clk
                .hdu_by_name("EVENTS")
                .unwrap()
                .header()
                .get_str("TIMESYS"),
            Some("TDB")
        );
        assert_eq!(
            opened_clk
                .hdu_by_name("AUX_OOB")
                .unwrap()
                .header()
                .get_str("TIMESYS"),
            Some("UTC")
        );
    }

    #[test]
    fn jpl_de405_ncon_le_400_with_space_padding_succeeds() {
        let jd_start = 2_457_388.5;
        let jd_end = 2_457_420.5;
        let span_days = 32.0;
        let ncon = 156i32; // <= 400 (DE405)
        let ncoeff = 1018usize;
        let rec_bytes = ncoeff * 8;
        let mut buf = vec![0u8; rec_bytes * 3];

        // Fill unused header tail bytes 2856..rec_bytes with ASCII spaces (0x20), mimicking Fortran/asc2eph.
        buf[2856..rec_bytes].fill(b' ');

        let write_f64 = |b: &mut [u8], off: usize, v: f64| {
            b[off..off + 8].copy_from_slice(&v.to_le_bytes());
        };
        let write_i32 = |b: &mut [u8], off: usize, v: i32| {
            b[off..off + 4].copy_from_slice(&v.to_le_bytes());
        };
        let write_ipt = |b: &mut [u8], base_off: usize, s: i32, c: i32, n: i32| {
            b[base_off..base_off + 4].copy_from_slice(&s.to_le_bytes());
            b[base_off + 4..base_off + 8].copy_from_slice(&c.to_le_bytes());
            b[base_off + 8..base_off + 12].copy_from_slice(&n.to_le_bytes());
        };

        write_f64(&mut buf, 2652, jd_start);
        write_f64(&mut buf, 2660, jd_end);
        write_f64(&mut buf, 2668, span_days);
        write_i32(&mut buf, 2676, ncon);
        write_f64(&mut buf, 2680, 149_597_870.691);
        write_f64(&mut buf, 2688, 81.30056);
        write_i32(&mut buf, 2840, 405);
        write_ipt(&mut buf, 2696 + 2 * 12, 3, 2, 1);
        write_ipt(&mut buf, 2696 + 9 * 12, 9, 2, 1);
        write_ipt(&mut buf, 2696 + 10 * 12, 1013, 2, 1);

        let d0 = 2 * rec_bytes;
        write_f64(&mut buf, d0, jd_start);
        write_f64(&mut buf, d0 + 8, jd_end);
        write_f64(&mut buf, d0 + (3 - 1) * 8, 1.4e8);
        write_f64(&mut buf, d0 + (1013 - 1) * 8, 4.0e5);

        let dir = tempdir().unwrap();
        let eph_path = dir.path().join("synth_405_spaces.eph");
        std::fs::write(&eph_path, &buf).unwrap();

        let de = JplDeEphemeris::open(&eph_path).expect("open space-padded DE405");
        assert_eq!(de.numde, 405);
        let st = de.earth_and_sun_state(jd_start + 5.0, 0.0).unwrap();
        assert!((st.earth_pos_m[0] - 1.4e11).abs() < 1.0);
        assert!((st.sun_pos_m[0] - 4.0e8).abs() < 1.0);
    }

    #[test]
    fn unsorted_leapsec_fits_and_clock_tier_precedence_and_timeunit_days() {
        let dir = tempdir().unwrap();

        // 1. Unsorted incremental leapsec.fits (reverse MJD order: first row is 1.0, earliest row 41317 is 0.0).
        let ls_inc_path = dir.path().join("leapsec_unsorted_inc.fits");
        let ls_inc_hdu = BinTableBuilder::new("LEAPSECS")
            .add_f64("MJD", Some("d"), vec![57754.0, 41499.0, 41317.0])
            .add_f64("LEAPSECS", Some("s"), vec![1.0, 1.0, 0.0])
            .build()
            .unwrap();
        write_fits(&ls_inc_path, &mut [Hdu::empty_primary(), ls_inc_hdu], false).unwrap();
        let ls_inc = LeapSecondTable::from_file(&ls_inc_path).unwrap();
        assert_eq!(ls_inc.tai_minus_utc_mjd(41317.0), 10.0);
        assert_eq!(ls_inc.tai_minus_utc_mjd(41499.0), 11.0);
        assert_eq!(ls_inc.tai_minus_utc_mjd(57754.0), 12.0);

        // Unsorted absolute LEAPSECS column (reverse MJD order: 37.0, 11.0, 10.0).
        let ls_abs_path = dir.path().join("leapsec_unsorted_abs.fits");
        let ls_abs_hdu = BinTableBuilder::new("LEAPSECS")
            .add_f64("MJD", Some("d"), vec![57754.0, 41499.0, 41317.0])
            .add_f64("LEAPSECS", Some("s"), vec![37.0, 11.0, 10.0])
            .build()
            .unwrap();
        write_fits(&ls_abs_path, &mut [Hdu::empty_primary(), ls_abs_hdu], false).unwrap();
        let ls_abs = LeapSecondTable::from_file(&ls_abs_path).unwrap();
        assert_eq!(ls_abs.tai_minus_utc_mjd(41317.0), 10.0);
        assert_eq!(ls_abs.tai_minus_utc_mjd(41499.0), 11.0);
        assert_eq!(ls_abs.tai_minus_utc_mjd(57754.0), 37.0);

        // 2. ClockTable TIERABSO / TIERRELA precedence over stale input HDU values.
        let t0 = mjd_utc_to_astrosat_utc(57394.0);
        let orb_path = dir.path().join("orb.fits");
        let meta = OgipMeta::default();
        write_fits(
            &orb_path,
            &mut [
                Hdu::empty_primary(),
                build_orbit_hdu(
                    &[t0, t0 + 20.0, t0 + 40.0],
                    &[[7000.0, 0.0, 0.0]; 3],
                    &[[0.0, 7.5, 0.0]; 3],
                    &meta,
                )
                .unwrap(),
            ],
            false,
        )
        .unwrap();

        let in_stale = dir.path().join("evt_stale_tier.fits");
        let evt_stale = BinTableBuilder::new("EVENTS")
            .add_f64("TIME", Some("s"), vec![t0 + 10.0])
            .header_str("TIMESYS", "UTC", "")
            .header_i64("MJDREFI", 55197, "")
            .header_f64("MJDREFF", 0.0, "")
            .header_f64("TIERABSO", 4.0, "")
            .header_f64("TIERRELA", 1e-4, "")
            .build()
            .unwrap();
        write_fits(&in_stale, &mut [Hdu::empty_primary(), evt_stale], false).unwrap();

        let clk_fits_path = dir.path().join("clk_prec.fits");
        let clk_hdu = BinTableBuilder::new("CLOCK")
            .add_f64("TSTART", Some("s"), vec![t0])
            .add_f64("TSTOP", Some("s"), vec![t0 + 100.0])
            .add_f64("C0", Some("us"), vec![250_000.0])
            .header_f64("TIERABSO", 0.002, "")
            .header_f64("TIERRELA", 1e-7, "")
            .build()
            .unwrap();
        write_fits(&clk_fits_path, &mut [Hdu::empty_primary(), clk_hdu], false).unwrap();

        let out_prec = dir.path().join("out_prec.fits");
        barycenter_fits_with_options(
            &in_stale,
            &out_prec,
            &orb_path,
            83.6331,
            22.0145,
            &BaryFitsOptions::default(),
            &BaryExtraOptions {
                clock_file: Some(clk_fits_path.clone()),
                ..Default::default()
            },
        )
        .unwrap();
        let prec_hdr = FitsFile::open(&out_prec)
            .unwrap()
            .hdu(1)
            .unwrap()
            .header()
            .clone();
        assert_eq!(prec_hdr.get_f64("TIERABSO"), Some(0.002));
        assert_eq!(prec_hdr.get_f64("TIERRELA"), Some(1e-7));

        // 3. ASCII 3-column and 5-column clock files.
        let out_base = dir.path().join("out_base_s.fits");
        barycenter_fits(
            &in_stale,
            &out_base,
            &orb_path,
            83.6331,
            22.0145,
            &BaryFitsOptions::default(),
        )
        .unwrap();
        let t_base = FitsFile::open(&out_base)
            .unwrap()
            .hdu(1)
            .unwrap()
            .as_bintable()
            .unwrap()
            .read_col_f64("TIME")
            .unwrap()[0];

        let clk_3col = dir.path().join("clk_3col.txt");
        std::fs::write(
            &clk_3col,
            format!("# 3-col clock\n{} {} 0.75\n", t0, t0 + 100.0),
        )
        .unwrap();
        let out_3col = dir.path().join("out_3col.fits");
        barycenter_fits_with_options(
            &in_stale,
            &out_3col,
            &orb_path,
            83.6331,
            22.0145,
            &BaryFitsOptions::default(),
            &BaryExtraOptions {
                clock_file: Some(clk_3col),
                ..Default::default()
            },
        )
        .unwrap();
        let t_3col = FitsFile::open(&out_3col)
            .unwrap()
            .hdu(1)
            .unwrap()
            .as_bintable()
            .unwrap()
            .read_col_f64("TIME")
            .unwrap()[0];
        assert!(((t_3col - t_base) - 0.75).abs() < 1e-3);

        // 5-col: tstart tstop c0 c1 c2; at t0 + 10, t1 = 10 / 86400; c0=0.5, c1=8640.0 => +0.5 + 1.0 = +1.5 s
        let clk_5col = dir.path().join("clk_5col.txt");
        std::fs::write(&clk_5col, format!("{} {} 0.5 8640.0 0.0\n", t0, t0 + 100.0)).unwrap();
        let out_5col = dir.path().join("out_5col.fits");
        barycenter_fits_with_options(
            &in_stale,
            &out_5col,
            &orb_path,
            83.6331,
            22.0145,
            &BaryFitsOptions::default(),
            &BaryExtraOptions {
                clock_file: Some(clk_5col),
                ..Default::default()
            },
        )
        .unwrap();
        let t_5col = FitsFile::open(&out_5col)
            .unwrap()
            .hdu(1)
            .unwrap()
            .as_bintable()
            .unwrap()
            .read_col_f64("TIME")
            .unwrap()[0];
        assert!(((t_5col - t_base) - 1.5).abs() < 1e-3);

        // 4. TIMEUNIT='d' combined with clock_file in barycenter_fits_with_options.
        let in_days = dir.path().join("evt_days.fits");
        let evt_days = BinTableBuilder::new("EVENTS")
            .add_f64("TIME", Some("d"), vec![(t0 + 10.0) / SECS_PER_DAY])
            .header_str("TIMESYS", "UTC", "")
            .header_str("TIMEUNIT", "d", "")
            .header_i64("MJDREFI", 55197, "")
            .header_f64("MJDREFF", 0.0, "")
            .build()
            .unwrap();
        write_fits(&in_days, &mut [Hdu::empty_primary(), evt_days], false).unwrap();

        let out_days_base = dir.path().join("out_days_base.fits");
        let out_days_clk = dir.path().join("out_days_clk.fits");
        barycenter_fits(
            &in_days,
            &out_days_base,
            &orb_path,
            83.6331,
            22.0145,
            &BaryFitsOptions::default(),
        )
        .unwrap();
        barycenter_fits_with_options(
            &in_days,
            &out_days_clk,
            &orb_path,
            83.6331,
            22.0145,
            &BaryFitsOptions::default(),
            &BaryExtraOptions {
                clock_file: Some(clk_fits_path),
                ..Default::default()
            },
        )
        .unwrap();
        let t_days_base = FitsFile::open(&out_days_base)
            .unwrap()
            .hdu(1)
            .unwrap()
            .as_bintable()
            .unwrap()
            .read_col_f64("TIME")
            .unwrap()[0];
        let t_days_clk = FitsFile::open(&out_days_clk)
            .unwrap()
            .hdu(1)
            .unwrap()
            .as_bintable()
            .unwrap()
            .read_col_f64("TIME")
            .unwrap()[0];
        assert!(
            ((t_days_clk - t_days_base) * SECS_PER_DAY - 0.25).abs() < 1e-3,
            "TIMEUNIT='d' + clock_file shift mismatch: {} s",
            (t_days_clk - t_days_base) * SECS_PER_DAY
        );
    }

    #[test]
    fn icrs_fk5_roundtrip_and_inplace_barycenter_overwrite() {
        let v = source_unit_vector_icrs(83.6331, 22.0145, CoordFrame::Icrs);
        let rt1 = fk5_to_icrs(icrs_to_fk5(v));
        let rt2 = icrs_to_fk5(fk5_to_icrs(v));
        for k in 0..3 {
            assert!(
                (rt1[k] - v[k]).abs() < 1e-13,
                "fk5_to_icrs(icrs_to_fk5) drift: {}",
                (rt1[k] - v[k]).abs()
            );
            assert!(
                (rt2[k] - v[k]).abs() < 1e-13,
                "icrs_to_fk5(fk5_to_icrs) drift: {}",
                (rt2[k] - v[k]).abs()
            );
        }

        // Verify same-path in-place barycenter overwrite drops the input Mmap cleanly before writing.
        let dir = tempfile::tempdir().unwrap();
        let orb_path = dir.path().join("sat.orb");
        let evt_path = dir.path().join("inplace.evt");
        let t0 = 190_000_000.0;
        let orb_hdu = astrosat_fits::build_orbit_hdu(
            &[t0, t0 + 100.0],
            &[[7_000_000.0, 0.0, 0.0], [7_000_000.0, 0.0, 0.0]],
            &[[0.0, 7500.0, 0.0], [0.0, 7500.0, 0.0]],
            &OgipMeta::default(),
        )
        .unwrap();
        write_fits(&orb_path, &mut [Hdu::empty_primary(), orb_hdu], false).unwrap();

        let evt_hdu = BinTableBuilder::new("EVENTS")
            .add_f64("TIME", Some("s"), vec![t0 + 10.0, t0 + 20.0])
            .header_str("TIMESYS", "UTC", "")
            .header_str("TIMEUNIT", "s", "")
            .header_i64("MJDREFI", 55197, "")
            .header_f64("MJDREFF", 0.0, "")
            .header_f64("TSTART", t0 + 10.0, "")
            .header_f64("TSTOP", t0 + 20.0, "")
            .build()
            .unwrap();
        write_fits(&evt_path, &mut [Hdu::empty_primary(), evt_hdu], false).unwrap();

        let summary = barycenter_fits(
            &evt_path,
            &evt_path,
            &orb_path,
            83.6331,
            22.0145,
            &BaryFitsOptions::default(),
        )
        .unwrap();
        assert_eq!(summary.events_corrected, 2);

        let reread = FitsFile::open(&evt_path).unwrap();
        let h1 = reread.hdu(1).unwrap();
        assert_eq!(h1.header().get_str("TIMESYS"), Some("TDB"));
        let times = h1.as_bintable().unwrap().read_col_f64("TIME").unwrap();
        assert_eq!(times.len(), 2);
        assert!((times[0] - (t0 + 10.0)).abs() > 1.0);
    }
}
