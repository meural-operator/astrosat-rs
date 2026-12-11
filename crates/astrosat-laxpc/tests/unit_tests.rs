//! Unit tests covering every stage of the AstroSat LAXPC Level-1 -> Level-2 pipeline.

use astrosat_core::gti::{GtiInterval, GtiSet};
use astrosat_core::mkf::MkfTable;
use astrosat_core::tct::{LaxpcTct, TctTable};
use astrosat_fits::{validate_ogip, write_fits, BinTableBuilder, FitsFile, Hdu, OgipMeta};
use astrosat_laxpc::*;
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::str::FromStr;
use tempfile::tempdir;

fn test_data_dir() -> Option<PathBuf> {
    let raw = std::env::var_os("ASTROSAT_TEST_DATA")?;
    if raw.is_empty() {
        return None;
    }
    let p = PathBuf::from(raw);
    p.is_dir().then_some(p)
}

/// Helper to construct a valid synthetic 2242-byte EA frame with configurable header & payload words.
fn make_ea_frame(
    l1_time: f64,
    unit_id: u8,
    frame_counter: u16,
    stbg_40: u64,
    ie1: i16,
    words: &[[u8; 5]],
    add_eof: bool,
) -> Vec<u8> {
    let mut raw = vec![0u8; L1_FRAME_SIZE];
    raw[0..8].copy_from_slice(&l1_time.to_be_bytes());
    raw[44] = FRAME_SYNC_BYTE;
    raw[45] = unit_id;
    raw[46] = MODE_EA_BYTE;
    let s40_be = stbg_40.to_be_bytes();
    raw[49..54].copy_from_slice(&s40_be[3..8]);
    raw[57] = 0; // valid status flag
    raw[58..60].copy_from_slice(&frame_counter.to_be_bytes());

    let mut pos = 60;
    for w in words {
        raw[pos..pos + 5].copy_from_slice(w);
        pos += 5;
    }
    if add_eof && pos < 2092 {
        raw[pos] = END_OF_FRAME_MARKER;
    }
    raw[2092..2094].copy_from_slice(&ie1.to_be_bytes());
    raw
}

/// Helper to encode a 5-byte EA event word matching `RawEaWord::unpack`.
fn encode_ea_word(fine_ticks: u8, ia1: u8, ia2: u8, ic1: u16, ic2: u16, k1: u8, k2: u8) -> [u8; 5] {
    let b0 = (ia1 & 0x0F) | ((ia2 & 0x0F) << 4);
    let b1 = fine_ticks.wrapping_add(2);
    let b2 = ((ic1 >> 2) & 0xFF) as u8;
    let b3 = ((ic2 >> 2) & 0xFF) as u8;
    let l1 = (ic1 & 0x03) as u8;
    let l2 = (ic2 & 0x03) as u8;
    let b4 = (k1 & 0x01) | (l1 << 2) | ((k2 & 0x01) << 4) | (l2 << 6);
    [b0, b1, b2, b3, b4]
}

#[test]
fn stage1_frame_sorting_rollover_dedup_stray_and_gaps() {
    // Out-of-order frames crossing 16-bit wrap + duplicate + stray + corrupted header + gap
    // Valid frames: 100, 102 (out of order), 101, 102 (duplicate), 20000 (stray!), 103, 105 (gap at 104)
    let mut frames_raw = vec![
        make_ea_frame(1000.0, 1, 100, 1_000_000, 0, &[], true),
        make_ea_frame(1002.0, 1, 102, 1_020_000, 0, &[], true),
        make_ea_frame(1001.0, 1, 101, 1_010_000, 0, &[], true),
        make_ea_frame(1002.01, 1, 102, 1_020_000, 0, &[], true), // duplicate replacement
        make_ea_frame(1002.5, 1, 20_000, 1_025_000, 0, &[], true), // stray jump
        make_ea_frame(1003.0, 1, 103, 1_030_000, 0, &[], true),
        make_ea_frame(1005.0, 1, 105, 1_050_000, 0, &[], true), // missing 104
    ];

    // Corrupted header (wrong sync)
    let mut bad_sync = make_ea_frame(1006.0, 1, 106, 1_060_000, 0, &[], true);
    bad_sync[44] = 0xAA;
    frames_raw.push(bad_sync);

    // Corrupted RS error flag (ie1 = 2 > 1)
    frames_raw.push(make_ea_frame(1006.0, 1, 106, 1_060_000, 2, &[], true));

    // Wrong unit (unit 2 when requesting unit 1)
    frames_raw.push(make_ea_frame(1006.0, 2, 106, 1_060_000, 0, &[], true));

    let slices: Vec<&[u8]> = frames_raw.iter().map(|v| v.as_slice()).collect();
    let (ordered, diag) =
        sort_and_dedup_frames(slices, Some(LaxpcUnit::Lxp10), Some(FrameMode::Ea)).unwrap();

    let counters: Vec<u16> = ordered.iter().map(|f| f.header.frame_counter).collect();
    assert_eq!(counters, vec![100, 101, 102, 103, 105]);
    assert_eq!(diag.rejected_header, 3);
    assert_eq!(diag.rejected_stray, 1);
    assert_eq!(diag.duplicates_replaced, 1);
    assert_eq!(diag.single_frame_gaps, 1);
    assert_eq!(diag.total_missing_frames, 1);
    assert_eq!(diag.gaps.len(), 1);
    assert_eq!(diag.gaps[0].prev_counter, 103);
    assert_eq!(diag.gaps[0].next_counter, 105);
}

#[test]
fn stage2_ea_5byte_unpacking_and_double_event_logic() {
    // 1. Single event (ic2 = 0)
    let w_single = encode_ea_word(42, 3, 0, 250, 0, 0, 0);
    let raw = RawEaWord::unpack(w_single);
    assert_eq!(raw.fine_ticks, 42);
    assert_eq!(raw.ia1, 3);
    assert_eq!(raw.ic1, 250);
    assert_eq!(raw.ic2, 0);
    assert_eq!(raw.resolve(), Some((250, 3, EventKind::Single)));

    // 2. Xe K-escape double event: k1=1, ic1 <= ic2 -> assigns ia2
    let w_dbl1 = encode_ea_word(10, 1, 4, 240, 310, 1, 0);
    assert_eq!(
        RawEaWord::unpack(w_dbl1).resolve(),
        Some((550, 4, EventKind::Double))
    );

    // 3. Xe K-escape double event: k1=1, k2=0, ic1 > ic2 > 1 -> assigns ia2 (`laxpcl1.f:2312-2313`)
    let w_dbl2 = encode_ea_word(11, 2, 5, 300, 100, 1, 0);
    assert_eq!(
        RawEaWord::unpack(w_dbl2).resolve(),
        Some((400, 5, EventKind::Double))
    );

    // 4. Xe K-escape double event: k1=0, k2=1 -> assigns ia1
    let w_dbl3 = encode_ea_word(12, 2, 5, 400, 240, 0, 1);
    assert_eq!(
        RawEaWord::unpack(w_dbl3).resolve(),
        Some((640, 2, EventKind::Double))
    );

    // 5. Double event PHA saturation clamped at 1023
    let w_sat = encode_ea_word(13, 1, 2, 700, 500, 0, 1);
    assert_eq!(
        RawEaWord::unpack(w_sat).resolve(),
        Some((1023, 1, EventKind::Double))
    );

    // 6. Non-K double event (k1=0, k2=0, ic2>0) -> rejected
    let w_non_k = encode_ea_word(14, 1, 2, 200, 150, 0, 0);
    assert_eq!(RawEaWord::unpack(w_non_k).resolve(), None);

    // 7. Veto double event (ia2 = 8 >= 8) -> rejected even with k1=1
    let w_veto = encode_ea_word(15, 1, 8, 240, 200, 1, 0);
    assert_eq!(RawEaWord::unpack(w_veto).resolve(), None);
}

#[test]
fn stage2_ea_frame_decode_coarse_markers_and_gaps() {
    // Build 2 consecutive frames with a 0.25 s gap between them
    let stbg1: u64 = 10_000_000; // 100.0 s in 100 kHz ticks
    let l1_t1 = 1.8121823219164e8 + stbg1 as f64 / STBG_CLOCK_HZ;

    // Coarse marker at 10_000_000 >> 8 = 39062 -> m4=0, m3=152, m2=150
    let c1 = (stbg1 >> 8) as u32;
    let ef1 = [
        COARSE_TIME_MARKER,
        ((c1 >> 16) & 0xFF) as u8,
        ((c1 >> 8) & 0xFF) as u8,
        (c1 & 0xFF) as u8,
        0,
    ];
    let w1 = encode_ea_word(10, 1, 0, 120, 0, 0, 0);
    let w2 = encode_ea_word(50, 2, 0, 220, 0, 0, 0);
    let w3 = encode_ea_word(90, 3, 0, 320, 0, 0, 0);

    let f1_raw = make_ea_frame(l1_t1, 1, 1, stbg1, 0, &[ef1, w1, w2, w3], false);

    // Second frame 0.25 s later (+25,000 ticks)
    let stbg2: u64 = stbg1 + 25_000;
    let l1_t2 = 1.8121823219164e8 + stbg2 as f64 / STBG_CLOCK_HZ;
    let c2 = (stbg2 >> 8) as u32;
    let ef2 = [
        COARSE_TIME_MARKER,
        ((c2 >> 16) & 0xFF) as u8,
        ((c2 >> 8) & 0xFF) as u8,
        (c2 & 0xFF) as u8,
        0,
    ];
    let w4 = encode_ea_word(20, 1, 0, 150, 0, 0, 0);
    let f2_raw = make_ea_frame(l1_t2, 1, 2, stbg2, 0, &[ef2, w4], false);

    let (ordered, _) = sort_and_dedup_frames(
        [f1_raw.as_slice(), f2_raw.as_slice()],
        Some(LaxpcUnit::Lxp10),
        Some(FrameMode::Ea),
    )
    .unwrap();

    let stream = decode_ea_orbits(&[ordered], LaxpcUnit::Lxp10);
    assert_eq!(stream.events.len(), 4);
    assert_eq!(stream.events[0].pha, 120);
    assert_eq!(stream.events[1].pha, 220);
    assert_eq!(stream.events[2].pha, 320);
    assert_eq!(stream.events[3].pha, 150);
    // Internal frame gap >= 50 ms should be detected
    assert_eq!(stream.frame_gaps.len(), 1);
    let gap_dur = stream.frame_gaps[0].1 - stream.frame_gaps[0].0;
    assert!(
        (gap_dur - 0.25).abs() < 0.01,
        "expected ~0.25 s gap, got {gap_dur}"
    );
}

#[test]
fn stage3_bbc_subframe_decoding_and_quartiles() {
    let mut raw = vec![0u8; L1_FRAME_SIZE];
    raw[44] = FRAME_SYNC_BYTE;
    raw[45] = 1;
    raw[46] = MODE_BB_BYTE;

    // Populate 31 subframes with 128 ms cadence starting at t_ins = 200_000.0 s
    let t0_ticks: u64 = 20_000_000_000;
    for j in 1..=31usize {
        let base = j * 64;
        let ticks = t0_ticks + ((j - 1) as u64) * 12_800; // 0.128 s per subframe
        let tb = ticks.to_be_bytes();
        raw[base + 47..base + 54].copy_from_slice(&tb[1..8]);
        // LLD=500, JAN=300, LDU=110 (220 per pair -> ~859 cps -> quartile 2), IGE=40
        raw[base + 56..base + 58].copy_from_slice(&500i16.to_be_bytes());
        raw[base + 58..base + 60].copy_from_slice(&300i16.to_be_bytes());
        raw[base + 60..base + 62].copy_from_slice(&110i16.to_be_bytes());
        raw[base + 64..base + 66].copy_from_slice(&40i16.to_be_bytes());
    }

    let recs = decode_bb_frame(&raw).unwrap();
    assert_eq!(recs.len(), 16);
    // First odd subframe (j=1): single subframe counts
    assert_eq!(recs[0].lld, 500);
    assert_eq!(recs[0].jan, 300);
    assert_eq!(recs[0].ldu, 110);
    assert_eq!(recs[0].ige, 40);
    assert_eq!(recs[0].total_rate_counts, 300 + 110 + 40);
    // Subsequent odd subframes (j=3, 5, ...): paired sums
    assert_eq!(recs[1].lld, 1000);
    assert_eq!(recs[1].jan, 600);
    assert_eq!(recs[1].ldu, 220);
    assert_eq!(recs[1].ige, 80);

    // Check quartile classification for LAXPC10 (bounds 750..1050, dul=75)
    assert_eq!(BbcSeries::uld_quartile_index(LaxpcUnit::Lxp10, 700.0), 0);
    assert_eq!(BbcSeries::uld_quartile_index(LaxpcUnit::Lxp10, 780.0), 1);
    assert_eq!(BbcSeries::uld_quartile_index(LaxpcUnit::Lxp10, 860.0), 2);
    assert_eq!(BbcSeries::uld_quartile_index(LaxpcUnit::Lxp10, 950.0), 3);
    assert_eq!(BbcSeries::uld_quartile_index(LaxpcUnit::Lxp10, 1020.0), 4);
    assert_eq!(BbcSeries::uld_quartile_index(LaxpcUnit::Lxp10, 1200.0), 5);
}

#[test]
fn stage4_tct_roundtrip_and_standard_gti_elv_saa_merge_drop() {
    // Construct synthetic TCT with 1 glitch row (ratio 1.05 > 1.001) and normal ratio 1.0002
    let ins = vec![1000.0, 1016.0, 1032.0, 1048.0, 1064.0, 1200.0];
    let sps = vec![
        189_900_000.0,
        189_900_016.003_2,
        189_900_033.5, // glitch! dt_sps/dt_ins = 1.093 -> rejected
        189_900_048.009_6,
        189_900_064.012_8,
        189_900_200.040_0,
    ];
    let tct = LaxpcTct::new(TctTable::from_pairs(sps, ins).unwrap()).unwrap();
    assert_eq!(tct.rejected_glitch_count(), 1);

    let t_utc = tct.interpolate(1080.5);
    let t_ins_back = utc_to_ins(&tct, t_utc);
    assert!(
        (t_ins_back - 1080.5).abs() < 1e-6,
        "utc_to_ins roundtrip error: got {t_ins_back}"
    );

    // Build 100 s of 1-s bins:
    // 0..30s: good (ELV=30, LON=100, rate=500)
    // 30..45s: Earth occulted (ELV=-5)
    // 45..48s: 3s short good island (< 5 s -> dropped!)
    // 48..65s: SAA (LON=270 > 249)
    // 65..100s: good (ELV=25, LON=80, rate=500)
    let n = 100;
    let t0_ins = 1000.0;
    let mut mkf_t = Vec::with_capacity(n);
    let mut elv = Vec::with_capacity(n);
    let mut lon = Vec::with_capacity(n);
    let mut lat = Vec::with_capacity(n);
    let coall = vec![500.0; n];

    for i in 0..n {
        let tc = t0_ins + i as f64 + 0.5;
        mkf_t.push(tct.interpolate(tc));
        lat.push(0.0);
        if (30..45).contains(&i) {
            elv.push(-5.0);
            lon.push(100.0);
        } else if (48..65).contains(&i) {
            elv.push(25.0);
            lon.push(270.0);
        } else {
            elv.push(30.0);
            lon.push(100.0);
        }
    }
    // Add a 0.2s internal frame gap inside first good interval
    let frame_gaps = vec![(1010.0, 1010.2)];

    let mut cols = HashMap::new();
    cols.insert("ELV".into(), elv);
    cols.insert("EARTHLON".into(), lon);
    cols.insert("EARTHLAT".into(), lat);
    let mkf = MkfTable::from_columns(mkf_t, cols).unwrap();

    let raw = RawBinnedCounts {
        t0_ins,
        tbin: 1.0,
        selected_counts: coall.clone(),
        all_main_counts: coall,
    };

    let cfg = GtiConfig {
        enable_diurnal_saa_extension: false,
        ..Default::default()
    };
    let res = generate_standard_gti(
        LaxpcUnit::Lxp10,
        &raw,
        &tct,
        &mkf,
        None,
        &frame_gaps,
        &cfg,
        None,
    )
    .unwrap();

    // Expect exactly 2 intervals: [1000..1030] (30s) and [1065..1100] (35s); 3s island dropped!
    assert_eq!(
        res.gti_ins.len(),
        2,
        "got intervals: {:?}",
        res.gti_ins.intervals()
    );
    assert!((res.gross_exposure_sec - 65.0).abs() < 1.5);
    assert!((res.frame_gap_loss_sec - 0.2).abs() < 1e-6);
    assert!((res.net_exposure_sec - (res.gross_exposure_sec - 0.2)).abs() < 1e-6);

    // User GTI intersection restricts to [t(1005), t(1020)] -> 15 s
    let user_gti = GtiSet::new(vec![GtiInterval::new(
        tct.interpolate(1005.0),
        tct.interpolate(1020.0),
    )]);
    let res_user = generate_standard_gti(
        LaxpcUnit::Lxp10,
        &raw,
        &tct,
        &mkf,
        None,
        &frame_gaps,
        &cfg,
        Some(&user_gti),
    )
    .unwrap();
    assert_eq!(res_user.gti_ins.len(), 1);
    assert!((res_user.gross_exposure_sec - 15.0).abs() < 1e-4);
}

#[test]
fn stage5_deadtime_math_smoothing_and_ogip_fits_roundtrip() {
    // Non-paralyzable deadtime at 43 us and 42 us
    let r43 = deadtime_correct_rate(2000.0, 2000.0, 43.0e-6);
    assert!((r43 - 2000.0 / (1.0 - 0.086)).abs() < 1e-9);
    let r42 = deadtime_correct_rate(2000.0, 2000.0, 42.0e-6);
    assert!((r42 - 2000.0 / (1.0 - 0.084)).abs() < 1e-9);

    // Singularity guard at >= 23000 cps returns uncorrected rate (no Inf/NaN/negative)
    let r_guard = deadtime_correct_rate(25_000.0, 25_000.0, 43.0e-6);
    assert_eq!(r_guard, 25_000.0);

    // Running 1-s mean smoothing when tbin = 0.05 s (< 0.2 s)
    let mut coall = vec![10.0; 100];
    coall[50] = 220.0; // single spike
    let smoothed = smooth_all_counts_for_deadtime(&coall, 0.05);
    assert!(smoothed[50] < 30.0 && smoothed[50] > 15.0);
    // No smoothing when tbin >= 0.2 s
    let unsmoothed = smooth_all_counts_for_deadtime(&coall, 0.5);
    assert_eq!(unsmoothed[50], 220.0);

    // OGIP Format B & Format A FITS roundtrip + validator check
    let dir = tempdir().unwrap();
    let meta = OgipMeta {
        instrume: "LAXPC".into(),
        detnam: Some("LX10".into()),
        object: Some("CRAB".into()),
        obs_id: Some("9000000252".into()),
        ra_obj: Some(83.6331),
        dec_obj: Some(22.0145),
        tstart: 189_907_200.0,
        tstop: 189_907_300.0,
        exposure: 100.0,
        ..Default::default()
    };

    let evs = vec![
        CalibratedEvent {
            time_utc: 189_907_201.5,
            channel: 45,
            anode_id: 1,
            layer: 1,
            detector_id: 1,
        },
        CalibratedEvent {
            time_utc: 189_907_202.25,
            channel: 120,
            anode_id: 3,
            layer: 2,
            detector_id: 2,
        },
    ];
    let gti_utc = vec![(189_907_200.0, 189_907_300.0)];

    let p_evn = dir.path().join("lxp1level2.evn");
    write_format_b_event_fits(
        &p_evn,
        &evs,
        &gti_utc,
        LaxpcUnit::Lxp10,
        &EventFilter::default(),
        512,
        &meta,
    )
    .unwrap();
    let f_evn = FitsFile::open(&p_evn).unwrap();
    assert!(validate_ogip(&f_evn).is_empty());
    assert_eq!(
        f_evn
            .hdu_by_name("LAXPC_MODE_EA")
            .unwrap()
            .as_bintable()
            .unwrap()
            .nrows(),
        2
    );

    let p_fa = dir.path().join("level2.event.fits");
    write_format_a_event_fits(&p_fa, &evs, &gti_utc, &meta).unwrap();
    let f_fa = FitsFile::open(&p_fa).unwrap();
    assert!(validate_ogip(&f_fa).is_empty());
    let fa_hdu = f_fa.hdu_by_name("LAXPC_EVENTS").unwrap();
    assert_eq!(fa_hdu.header().get_i64("MJDREFI"), Some(55197));
    assert_eq!(fa_hdu.header().get_str("TIMESYS"), Some("UTC"));
    let fa_bt = fa_hdu.as_bintable().unwrap();
    assert_eq!(fa_bt.read_col_u8("LAXPC_No").unwrap(), vec![1, 2]);
    assert_eq!(fa_bt.read_col_u8("Layer").unwrap(), vec![1, 2]);

    let p_spec = dir.path().join("lxp2level2.spec");
    let rates = vec![1.5; 256];
    let errs = vec![0.1; 256];
    write_spectrum_fits(
        &p_spec,
        LaxpcUnit::Lxp20,
        &rates,
        &errs,
        100.0,
        43e-6,
        &EventFilter::default(),
        "lx20v1.0.rmf",
        "NONE",
        &meta,
    )
    .unwrap();
    let f_spec = FitsFile::open(&p_spec).unwrap();
    assert!(validate_ogip(&f_spec).is_empty());
}

#[test]
fn stage6_gain_alignment_hv_jumps_rmf_and_2d_background_model() {
    let Some(ref_dir) = test_data_dir()
        .map(|d| d.join("ref_src/laxpc"))
        .filter(|p| p.is_dir())
    else {
        return;
    };

    let gt = GainTable::from_file(&ref_dir.join("gaina8.dat")).unwrap();
    let hv = HvJumpTable::from_file(&ref_dir.join("lxhv.dat")).unwrap();
    assert!(gt.entries.len() > 1000);
    assert!(!hv.jumps_by_unit[0].is_empty());

    // Crab ObsID 9000000252 was observed on 2016-01-07 -> mission day ~101
    let sol10 = compute_gain_shift(
        LaxpcUnit::Lxp10,
        101.0,
        100.0,
        Some(237.3),
        &gt,
        Some(&hv),
        false,
        false,
    )
    .unwrap();
    assert!((sol10.source_peak_ch - 238.2).abs() < 3.0);
    assert!(sol10.crossed_hv_jumps.is_empty());
    assert!(sol10.recommended_rmf.starts_with("lx10"));
    assert!(sol10.recommended_rmf.ends_with(".rmf"));

    // Crossing an HV jump on LAXPC10 (day 96) between day 90 and day 101 must be flagged
    let sol_jump = compute_gain_shift(
        LaxpcUnit::Lxp10,
        101.0,
        90.0,
        None,
        &gt,
        Some(&hv),
        false,
        false,
    )
    .unwrap();
    assert!(sol_jump.crossed_hv_jumps.contains(&96.0));

    // ChannelMap energy-to-channel selection
    let cmap10 = ChannelMap::from_file(&ref_dir.join("lxp10.channel")).unwrap();
    assert_eq!(cmap10.len(), 512);
    let (p_lo, p_hi) = cmap10.energy_to_pha_1024(3.0, 80.0);
    assert!(p_lo < p_hi && p_lo > 10 && p_hi <= 1023);

    // Background spectrum gain shifting preserves total flux within ~2% for small shift
    let bkg_pha = BackgroundPha::from_file(&ref_dir.join("backlxp10jan16.pha")).unwrap();
    assert_eq!(bkg_pha.rates.len(), 512);
    let shifted =
        shift_background_spectrum(LaxpcUnit::Lxp10, 1.5, 1.0, 101.0, &cmap10, &bkg_pha.rates)
            .unwrap();
    let sum_orig: f64 = bkg_pha.rates.iter().map(|r| r[10]).sum();
    let sum_sh: f64 = shifted.iter().map(|r| r[10]).sum();
    assert!(
        ((sum_sh - sum_orig) / sum_orig).abs() < 0.03,
        "flux drift too large: orig={sum_orig:.2}, shifted={sum_sh:.2}"
    );

    // Real 2D B-spline + 5-harmonic diurnal background model (`backfit.lxp10mar16`)
    let model = BackgroundModel2D::from_file(&ref_dir.join("backfit.lxp10mar16")).unwrap();
    assert_eq!(model.lon_knots.len(), 40);
    assert_eq!(model.lat_knots.len(), 10);
    let r1 = model.evaluate(100.0, 0.0, 189_910_000.0);
    let r2 = model.evaluate(100.0, 0.0, 189_910_000.0 + 21_124.0); // quarter diurnal period later
    assert!(r1 > 150.0 && r1 < 350.0, "unexpected 2D bkg rate: {r1}");
    assert!(
        (r1 - r2).abs() > 0.01,
        "expected diurnal modulation between {r1} and {r2}"
    );

    // RMF recommendations across units and epochs
    assert_eq!(
        recommend_rmf(LaxpcUnit::Lxp10, 101.0, 239.1, false, false),
        "lx10v1.1.rmf"
    );
    assert_eq!(
        recommend_rmf(LaxpcUnit::Lxp20, 101.0, 224.1, true, true),
        "lx20L1SEv1.0.rmf"
    );
    assert!(recommend_rmf(LaxpcUnit::Lxp30, 400.0, 240.0, false, false).contains("rho"));
}

#[test]
fn audit_regressions_safety_math_and_edge_cases() {
    // 1. Corrupt negative Fortran backfit dimensions must return Err (never panic/OOM)
    let mut corrupt = Vec::new();
    let rec0: [u8; 32] = {
        let mut b = [0u8; 32];
        b[0..4].copy_from_slice(&(-5i32).to_le_bytes());
        b[4..8].copy_from_slice(&10i32.to_le_bytes());
        b[8..12].copy_from_slice(&42i32.to_le_bytes());
        b[12..16].copy_from_slice(&514i32.to_le_bytes());
        b
    };
    corrupt.extend_from_slice(&32u32.to_le_bytes());
    corrupt.extend_from_slice(&rec0);
    corrupt.extend_from_slice(&32u32.to_le_bytes());
    for _ in 0..3 {
        corrupt.extend_from_slice(&8u32.to_le_bytes());
        corrupt.extend_from_slice(&0.0f64.to_le_bytes());
        corrupt.extend_from_slice(&8u32.to_le_bytes());
    }
    assert!(BackgroundModel2D::from_fortran_bytes(&corrupt).is_err());

    // 2. Degenerate B-spline inputs must not panic
    let (l0, b0) = eval_bspline_basis(&[1.0], 4, 1.0);
    assert_eq!(l0, 0);
    assert_eq!(b0, vec![0.0; 4]);
    let (l1, b1) = eval_bspline_basis(&[0.0, 1.0], 0, 0.5);
    assert_eq!(l1, 0);
    assert!(b1.is_empty());

    // 3. Unbounded BBC span / NaN bin_sec must not OOM/panic
    let crazy_rec = BbcRecord {
        time_ins: 1.0e15,
        lld: 1,
        jan: 1,
        ldu: 1,
        ige: 1,
        total_rate_counts: 3,
    };
    let s_crazy = BbcSeries::from_records(&[crazy_rec], 0.0, 32.768);
    assert!(s_crazy.bin_times_ins.is_empty());
    let s_nan = BbcSeries::from_records(&[crazy_rec], 0.0, f64::NAN);
    assert!(s_nan.bin_times_ins.is_empty());

    // 4. Corrupt MKF huge span in write_orbit_from_mkf must return Err (no OOM)
    let dir = tempdir().unwrap();
    let mut cols = HashMap::new();
    for k in ["POSX", "POSY", "POSZ", "VELX", "VELY", "VELZ"] {
        cols.insert(k.to_string(), vec![7000.0, 7000.0]);
    }
    let bad_mkf = MkfTable::from_columns(vec![1.0e8, 2.0e8], cols).unwrap();
    assert!(
        write_orbit_from_mkf(&dir.path().join("bad.orb"), &bad_mkf, &OgipMeta::default()).is_err()
    );

    // 5. interp_lon_deg guards 359 -> 1 deg wrap discontinuity (does not return ~180 deg)
    let lon_wrap = interp_lon_deg(&[0.0, 10.0], &[359.0, 1.0], 5.0);
    assert!((lon_wrap - 359.0).abs() < 1e-9);

    // 6. Empty auto-GTI intersected with non-empty user_gti must remain empty (∅ ∩ U = ∅)
    let tct = LaxpcTct::new(
        TctTable::from_pairs(vec![189_900_000.0, 189_900_100.02], vec![1000.0, 1100.0]).unwrap(),
    )
    .unwrap();
    let mut mkf_cols = HashMap::new();
    mkf_cols.insert("ELV".into(), vec![-20.0, -20.0]); // 100% occulted -> empty auto-GTI
    mkf_cols.insert("EARTHLON".into(), vec![100.0, 100.0]);
    let mkf_occ = MkfTable::from_columns(vec![189_900_000.0, 189_900_100.0], mkf_cols).unwrap();
    let raw_occ = RawBinnedCounts {
        t0_ins: 1000.0,
        tbin: 1.0,
        selected_counts: vec![500.0; 20],
        all_main_counts: vec![500.0; 20],
    };
    let user_gti = GtiSet::new(vec![GtiInterval::new(189_900_000.0, 189_900_050.0)]);
    let gti_empty = generate_standard_gti(
        LaxpcUnit::Lxp10,
        &raw_occ,
        &tct,
        &mkf_occ,
        None,
        &[],
        &GtiConfig::default(),
        Some(&user_gti),
    )
    .unwrap();
    assert!(gti_empty.gti_utc.is_empty());
    assert!(gti_empty.gti_ins.is_empty());

    // 7. LAXPC20 paired vs unpaired > 550 / > 2977 gain drift (`backshiftv3.f:298-307`)
    let gt = GainTable {
        entries: vec![
            GainEntry {
                day: 100.0,
                peak_30kev: [240.0, 224.0, 245.0],
                fwhm_30kev: [15.0; 3],
                peak_60kev: [470.0; 3],
                fwhm_60kev: [15.0; 3],
            },
            GainEntry {
                day: 600.0,
                peak_30kev: [235.0, 220.0, 240.0],
                fwhm_30kev: [15.0; 3],
                peak_60kev: [460.0; 3],
                fwhm_60kev: [15.0; 3],
            },
            GainEntry {
                day: 3000.0,
                peak_30kev: [230.0, 215.0, 0.0],
                fwhm_30kev: [15.0; 3],
                peak_60kev: [450.0; 3],
                fwhm_60kev: [15.0; 3],
            },
        ],
    };
    // Single-epoch query uses gaina8.dat verbatim (220.0, NOT 230.1 - 0.00571*600 = 226.674)
    assert!((gt.peak_30kev_at(LaxpcUnit::Lxp20, 600.0, None).unwrap() - 220.0).abs() < 1e-9);
    // Unpaired (source=600, bkg=100) uses gaina8.dat (220.0 vs 224.0)
    let sol_unpaired = compute_gain_shift(
        LaxpcUnit::Lxp20,
        600.0,
        100.0,
        None,
        &gt,
        None,
        false,
        false,
    )
    .unwrap();
    assert!((sol_unpaired.source_peak_ch - 220.0).abs() < 1e-9);
    assert!((sol_unpaired.background_peak_ch - 224.0).abs() < 1e-9);
    // Paired (> 550) uses linear drift fit (230.1 - 0.00571*day)
    let sol_paired = compute_gain_shift(
        LaxpcUnit::Lxp20,
        700.0,
        600.0,
        None,
        &gt,
        None,
        false,
        false,
    )
    .unwrap();
    assert!((sol_paired.source_peak_ch - (230.1 - 0.00571 * 700.0)).abs() < 1e-9);
    assert!((sol_paired.background_peak_ch - (230.1 - 0.00571 * 600.0)).abs() < 1e-9);
    // Paired (> 2977) uses post-HV-reset linear drift fit
    let sol_post = compute_gain_shift(
        LaxpcUnit::Lxp20,
        3050.0,
        3000.0,
        None,
        &gt,
        None,
        false,
        false,
    )
    .unwrap();
    assert!((sol_post.source_peak_ch - (228.2 - 0.00571 * (3050.0 - 2977.0))).abs() < 1e-9);
    assert!((sol_post.background_peak_ch - (228.2 - 0.00571 * (3000.0 - 2977.0))).abs() < 1e-9);

    // 8. BackgroundCatalog resolves exact HV-jump background peaks (aug17 LX30 & apr18 LX10)
    let cat_builtin = BackgroundCatalog::builtin();
    assert_eq!(
        cat_builtin.lookup_peak_30kev(
            LaxpcUnit::Lxp30,
            Some(Path::new("backlxp30aug17.pha")),
            694.0
        ),
        Some(213.0)
    );
    assert_eq!(
        cat_builtin.lookup_peak_30kev(
            LaxpcUnit::Lxp10,
            Some(Path::new("backlxp10apr18.pha")),
            917.0
        ),
        Some(157.8)
    );
    // Day-only fallback (renamed file like `lxp3level2back.pha`) still matches `|ndayb - ndy| < 2`
    assert_eq!(
        cat_builtin.lookup_peak_30kev(
            LaxpcUnit::Lxp30,
            Some(Path::new("lxp3level2back.pha")),
            694.0
        ),
        Some(213.0)
    );
    if let Some(ref_dir) = test_data_dir()
        .map(|d| d.join("ref_src/laxpc"))
        .filter(|p| p.is_dir())
    {
        let ref_dir = ref_dir.as_path();
        let cat_file = BackgroundCatalog::load_or_builtin(&[Some(ref_dir)]);
        let gt_real = GainTable::from_file(&ref_dir.join("gaina8.dat")).unwrap();
        let hv_real = HvJumpTable::from_file(&ref_dir.join("lxhv.dat")).unwrap();

        let p_aug17 = ref_dir.join("backlxp30aug17.pha");
        let chb_aug17 = cat_file.lookup_peak_30kev(LaxpcUnit::Lxp30, Some(&p_aug17), 694.0);
        assert_eq!(chb_aug17, Some(213.0));
        let sol_aug17 = compute_gain_shift(
            LaxpcUnit::Lxp30,
            700.0,
            694.0,
            chb_aug17,
            &gt_real,
            Some(&hv_real),
            false,
            false,
        )
        .unwrap();
        assert!(
            (sol_aug17.delta_ch_30kev - 29.8).abs() < 1.0,
            "expected delta_ch ~ +29.8 for LX30 aug17->d700, got {}",
            sol_aug17.delta_ch_30kev
        );

        let p_apr18 = ref_dir.join("backlxp10apr18.pha");
        let chb_apr18 = cat_file.lookup_peak_30kev(LaxpcUnit::Lxp10, Some(&p_apr18), 917.0);
        assert_eq!(chb_apr18, Some(157.8));
        let sol_apr18 = compute_gain_shift(
            LaxpcUnit::Lxp10,
            950.0,
            917.0,
            chb_apr18,
            &gt_real,
            Some(&hv_real),
            false,
            false,
        )
        .unwrap();
        assert!(
            (sol_apr18.delta_ch_30kev - (-55.3)).abs() < 2.0,
            "expected delta_ch ~ -55.3 for LX10 apr18->d950, got {}",
            sol_apr18.delta_ch_30kev
        );

        // 9. Post-day-917 LAXPC10 shifted .channel map selection (`backshiftv3.f:334-346`)
        assert_eq!(
            ChannelMap::filename_for_day(LaxpcUnit::Lxp10, 900.0),
            "lxp10.channel"
        );
        assert_eq!(
            ChannelMap::filename_for_day(LaxpcUnit::Lxp10, 950.0),
            "lxp10cshm141v2.2.channel"
        );
        assert_eq!(
            ChannelMap::filename_for_day(LaxpcUnit::Lxp10, 1000.0),
            "lxp10cshm175v2.2.channel"
        );
        assert_eq!(
            ChannelMap::filename_for_day(LaxpcUnit::Lxp10, 1050.0),
            "lxp10cshm197v2.2.channel"
        );
        assert_eq!(
            ChannelMap::filename_for_day(LaxpcUnit::Lxp10, 1200.0),
            "lxp10cshm212v2.2.channel"
        );
        let cmap_950 = ChannelMap::from_caldb_for_day(ref_dir, LaxpcUnit::Lxp10, 950.0).unwrap();
        let pha_apr18 = BackgroundPha::from_file(&p_apr18).unwrap();
        let sh_apr18 = shift_background_spectrum(
            LaxpcUnit::Lxp10,
            sol_apr18.delta_ch_30kev,
            sol_apr18.secular_scale,
            950.0,
            &cmap_950,
            &pha_apr18.rates,
        )
        .unwrap();
        let (_cdel, fshbk) = background_lightcurve_shift_fraction(
            &pha_apr18.rates,
            &sh_apr18,
            &AnodeSelection::AllMain,
            0,
            511,
        );
        assert!(
            (fshbk - 0.550028).abs() < 1e-4,
            "expected fshbk ~ 0.550028 with lxp10cshm141v2.2.channel, got {fshbk}"
        );
    }
}

fn write_synthetic_mkf_fits(
    path: &Path,
    times: &[f64],
    roll_ra: &[f64],
    elv: &[f64],
    lon: &[f64],
    lat: &[f64],
    posx: &[f64],
) {
    let n = times.len();
    let p0 = vec![7000.0_f64; n];
    let v0 = vec![7.5_f64; n];
    let ang_off = vec![0.02_f64; n];
    let mkf_hdu = BinTableBuilder::new("MKF")
        .add_f64("TIME", Some("s"), times.to_vec())
        .add_f64("ROLL_RA", Some("deg"), roll_ra.to_vec())
        .add_f64("ELV", Some("deg"), elv.to_vec())
        .add_f64("EARTHLON", Some("deg"), lon.to_vec())
        .add_f64("EARTHLAT", Some("deg"), lat.to_vec())
        .add_f64("ANG_OFFSET", Some("deg"), ang_off)
        .add_f64("POSX", Some("km"), posx.to_vec())
        .add_f64("POSY", Some("km"), p0.clone())
        .add_f64("POSZ", Some("km"), p0)
        .add_f64("VELX", Some("km/s"), v0.clone())
        .add_f64("VELY", Some("km/s"), v0.clone())
        .add_f64("VELZ", Some("km/s"), v0)
        .build()
        .unwrap();
    let mut primary = Hdu::empty_primary();
    primary
        .header
        .set_str("OBJECT", "SYNTH", "synthetic target");
    primary.header.set_str("OBS_ID", "9000009999", "obs id");
    write_fits(path, &mut [primary, mkf_hdu], false).unwrap();
}

fn write_synthetic_tct_fits(path: &Path, sps_start: f64, ins_start: f64, duration: f64) {
    let sps = vec![sps_start, sps_start + duration * 1.0001];
    let ins = vec![ins_start, ins_start + duration];
    let tct_hdu = BinTableBuilder::new("TCT")
        .add_f64("SPS_TIME", Some("s"), sps)
        .add_f64("INSTRUMENT_TIME", Some("s"), ins)
        .build()
        .unwrap();
    write_fits(path, &mut [Hdu::empty_primary(), tct_hdu], false).unwrap();
}

fn write_synthetic_ea_fits(
    path: &Path,
    unit_id: u8,
    ins_start: f64,
    _utc_start: f64,
    n_secs: usize,
    phas_per_sec: &[u16],
) {
    const STBG_EPOCH_OFFSET_SEC: f64 = 1.8121823219164e8;
    // Emit 25 frames per ~1.024 s (every 4096 ticks = 40.96 ms < 50 ms frame-gap threshold)
    // with 6 events per frame (EOF truncation keeps 5 -> ~122 cps >= 80 cps threshold).
    let frames_per_sec = 25usize;
    let events_per_frame = 6usize;
    let total_frames = n_secs * frames_per_sec;
    let base_stbg = (((ins_start * STBG_CLOCK_HZ) as u64) / 256) * 256;
    let mut rows: Vec<Vec<u8>> = Vec::with_capacity(total_frames);

    for f_idx in 0..total_frames {
        let stbg = base_stbg + (f_idx as u64) * 4096;
        let t_ins = stbg as f64 / STBG_CLOCK_HZ;
        let coarse = (stbg >> 8) as u32;
        let mut frame_words = Vec::with_capacity(1 + events_per_frame);
        frame_words.push([
            COARSE_TIME_MARKER,
            ((coarse >> 16) & 0xFF) as u8,
            ((coarse >> 8) & 0xFF) as u8,
            (coarse & 0xFF) as u8,
            0,
        ]);
        for e_idx in 0..events_per_frame {
            let pha = phas_per_sec[(f_idx * events_per_frame + e_idx) % phas_per_sec.len()];
            let fine = ((e_idx + 1) * 20) as u8;
            let anode = ((e_idx % 2) + 1) as u8; // A1 or A2 (Layer 1)
            frame_words.push(encode_ea_word(fine, anode, 0, pha, 0, 0, 0));
        }
        rows.push(make_ea_frame(
            STBG_EPOCH_OFFSET_SEC + t_ins,
            unit_id,
            (f_idx + 1) as u16,
            stbg,
            0,
            &frame_words,
            true,
        ));
    }
    let flat: Vec<u8> = rows.into_iter().flatten().collect();
    let ea_hdu = BinTableBuilder::new("LAXPC_MODEEA")
        .add_vec_u8("FRAME", None, L1_FRAME_SIZE, flat)
        .build()
        .unwrap();
    write_fits(path, &mut [Hdu::empty_primary(), ea_hdu], false).unwrap();
}

#[test]
fn mkf_single_and_multi_orbit_glitch_filtering_and_merge() {
    let dir = tempdir().unwrap();
    let mkf1 = dir.path().join("orb1.mkf");
    // Row 0: t <= 1e5 (glitch)
    // Row 1: valid 189900000.0
    // Row 2: dt < 10 ms (189900000.005) (glitch)
    // Row 3: ROLL_RA = NaN (glitch)
    // Row 4: ROLL_RA = 500.0 (glitch)
    // Row 5: POSX = NaN (glitch)
    // Row 6: valid 189900001.0
    let times = vec![
        50_000.0,
        189_900_000.0,
        189_900_000.005,
        189_900_000.5,
        189_900_000.8,
        189_900_000.9,
        189_900_001.0,
    ];
    let roll_ra = vec![83.0, 83.0, 83.0, f64::NAN, 500.0, 83.0, 83.5];
    let elv = vec![30.0; 7];
    let lon = vec![100.0; 7];
    let lat = vec![0.0; 7];
    let posx = vec![7000.0, 7000.0, 7000.0, 7000.0, 7000.0, f64::NAN, 7001.0];
    write_synthetic_mkf_fits(&mkf1, &times, &roll_ra, &elv, &lon, &lat, &posx);

    // Single-file MKF must NOT bypass glitch filtering!
    let filtered = load_merged_mkf_files(&[&mkf1]).unwrap();
    assert_eq!(filtered.times(), &[189_900_000.0, 189_900_001.0]);
    assert_eq!(filtered.column("ROLL_RA").unwrap(), &[83.0, 83.5]);

    // Merge across two disjoint/overlapping MKF tables
    let mkf2 = dir.path().join("orb2.mkf");
    write_synthetic_mkf_fits(
        &mkf2,
        &[189_900_001.002, 189_900_002.0],
        &[83.5, 84.0],
        &[30.0, 30.0],
        &[100.0, 100.0],
        &[0.0, 0.0],
        &[7001.0, 7002.0],
    );
    let f2 = load_merged_mkf_files(&[&mkf2]).unwrap();
    let merged = merge_mkf_tables(&[&filtered, &f2]).unwrap();
    assert_eq!(
        merged.times(),
        &[189_900_000.0, 189_900_001.0, 189_900_002.0]
    );
}

#[test]
fn pipeline_post2018_missing_units_and_epoch_channel_map_and_warnings() {
    let dir = tempdir().unwrap();
    let orb_dir = dir.path().join("01509");
    let lxp2_ea_dir = orb_dir.join("lxp2").join("modeEA");
    std::fs::create_dir_all(&lxp2_ea_dir).unwrap();

    // Mission day 950 -> UTC ~ (950 + 2096) * 86400 = 263_174_400.0
    let t_utc0 = (950.0 + 2096.0) * 86_400.0;
    let n_secs = 20usize;
    let times: Vec<f64> = (0..=n_secs).map(|i| t_utc0 + i as f64).collect();
    let roll_ra = vec![83.0; times.len()];
    let elv = vec![30.0; times.len()];
    let lon = vec![100.0; times.len()];
    let lat = vec![0.0; times.len()];
    let posx = vec![7000.0; times.len()];
    write_synthetic_mkf_fits(
        &orb_dir.join("synth.mkf"),
        &times,
        &roll_ra,
        &elv,
        &lon,
        &lat,
        &posx,
    );
    write_synthetic_tct_fits(&orb_dir.join("synth.tct"), t_utc0 - 1.0, 1000.0, 40.0);
    // Emit 100 events/sec (>= 80 cps threshold) at PHA=120
    let phas = vec![120u16; 100];
    write_synthetic_ea_fits(
        &lxp2_ea_dir.join("synth_lxp2EA_level1.fits"),
        2,
        1001.0,
        t_utc0,
        n_secs,
        &phas,
    );

    // 1. Default units=ALL on Lxp20-only archive skips Lxp10 & Lxp30 gracefully with MissingUnitSkipped warnings
    let out_all = dir.path().join("out_all");
    let res_all = run_pipeline(&PipelineConfig {
        input_dir: Some(dir.path().to_path_buf()),
        output_dir: out_all,
        ..Default::default()
    })
    .unwrap();
    assert_eq!(res_all.unit_results.len(), 1);
    assert_eq!(res_all.unit_results[0].unit, LaxpcUnit::Lxp20);
    let skipped_units: Vec<_> = res_all
        .warnings
        .iter()
        .filter(|w| w.kind == LaxpcWarningKind::MissingUnitSkipped)
        .filter_map(|w| w.unit)
        .collect();
    assert_eq!(skipped_units, vec![LaxpcUnit::Lxp10, LaxpcUnit::Lxp30]);

    // 2. Explicit missing unit fails
    let err_explicit = run_pipeline(&PipelineConfig {
        input_dir: Some(dir.path().to_path_buf()),
        output_dir: dir.path().join("out_exp"),
        units: vec![LaxpcUnit::Lxp10],
        ..Default::default()
    })
    .unwrap_err();
    assert!(matches!(err_explicit, LaxpcError::MissingInput(_)));

    // 3. allow_missing_units: Some(false) with units=ALL fails
    let err_strict = run_pipeline(&PipelineConfig {
        input_dir: Some(dir.path().to_path_buf()),
        output_dir: dir.path().join("out_strict"),
        allow_missing_units: Some(false),
        ..Default::default()
    })
    .unwrap_err();
    assert!(matches!(err_strict, LaxpcError::MissingInput(_)));

    // 4. Empty directory (0 units found) fails even when allow_missing_units=true
    let empty_dir = dir.path().join("empty_obs");
    std::fs::create_dir_all(&empty_dir).unwrap();
    let err_zero = run_pipeline(&PipelineConfig {
        input_dir: Some(empty_dir),
        output_dir: dir.path().join("out_zero"),
        allow_missing_units: Some(true),
        ..Default::default()
    })
    .unwrap_err();
    assert!(matches!(err_zero, LaxpcError::MissingInput(_)));

    // 5. Epoch-shifted ChannelMap for energy_range_kev on Lxp10 at day 950
    let lxp1_ea_dir = orb_dir.join("lxp1").join("modeEA");
    std::fs::create_dir_all(&lxp1_ea_dir).unwrap();
    write_synthetic_ea_fits(
        &lxp1_ea_dir.join("synth_lxp1EA_level1.fits"),
        1,
        1001.0,
        t_utc0,
        n_secs,
        &phas,
    );
    let caldb = dir.path().join("caldb");
    std::fs::create_dir_all(&caldb).unwrap();
    // Nominal lxp10.channel: ch i -> [i*0.5, (i+1)*0.5]
    let mut nom_txt = String::new();
    let mut sh_txt = String::new();
    for i in 0..512 {
        nom_txt.push_str(&format!(
            "{:.3} {:.3}\n",
            i as f64 * 0.5,
            (i + 1) as f64 * 0.5
        ));
        // Shifted map at day 950: 10..20 keV maps to much higher channels!
        sh_txt.push_str(&format!(
            "{:.3} {:.3}\n",
            i as f64 * 0.2,
            (i + 1) as f64 * 0.2
        ));
    }
    std::fs::write(caldb.join("lxp10.channel"), nom_txt).unwrap();
    std::fs::write(caldb.join("lxp10cshm141v2.2.channel"), sh_txt).unwrap();

    let (p_lo, p_hi, _) =
        resolve_energy_range_for_day(&caldb, LaxpcUnit::Lxp10, 950.0, 10.0, 20.0).unwrap();
    assert!(
        p_lo > 80 && p_hi <= 201,
        "expected shifted channels, got {p_lo}..{p_hi}"
    );

    let res_er = run_pipeline(&PipelineConfig {
        input_dir: Some(dir.path().to_path_buf()),
        output_dir: dir.path().join("out_er"),
        units: vec![LaxpcUnit::Lxp10],
        caldb_dir: Some(caldb.clone()),
        filter: EventFilter {
            energy_range_kev: Some((10.0, 20.0)),
            ..Default::default()
        },
        ..Default::default()
    })
    .unwrap();
    let lc_file = FitsFile::open(&res_er.unit_results[0].lightcurve_fits_path).unwrap();
    let chanrang = lc_file
        .hdu_by_name("RATE")
        .unwrap()
        .header()
        .get_str("CHANRANG")
        .unwrap();
    assert_eq!(chanrang.trim(), format!("{p_lo} - {p_hi}"));

    // 6. Missing channel map warning when bkg_pha + gaina8.dat are present without .channel
    let caldb_no_ch = dir.path().join("caldb_noch");
    std::fs::create_dir_all(&caldb_no_ch).unwrap();
    std::fs::write(
        caldb_no_ch.join("gaina8.dat"),
        "900.0 240.0 15.0 470.0 15.0 220.0 15.0 450.0 15.0\n1000.0 240.0 15.0 470.0 15.0 220.0 15.0 450.0 15.0\n",
    )
    .unwrap();
    let mut bkg_pha_txt =
        String::from("#  Exposure = 1000.0  lxp2  Channels: 0 255  day: 950  rate: 100.0\n");
    for ch in 0..256 {
        bkg_pha_txt.push_str(&format!("{ch:5}"));
        for _ in 0..10 {
            bkg_pha_txt.push_str("  0.1000E+00");
        }
        bkg_pha_txt.push_str("  0.7000E+00\n");
    }
    let bkg_pha_path = dir.path().join("backlxp20synth.pha");
    std::fs::write(&bkg_pha_path, bkg_pha_txt).unwrap();

    let res_noch = run_pipeline(&PipelineConfig {
        input_dir: Some(dir.path().to_path_buf()),
        output_dir: dir.path().join("out_noch"),
        units: vec![LaxpcUnit::Lxp20],
        caldb_dir: Some(caldb_no_ch),
        background_pha_path: Some(bkg_pha_path),
        ..Default::default()
    })
    .unwrap();
    assert!(res_noch.unit_results[0]
        .warnings
        .iter()
        .any(|w| w.kind == LaxpcWarningKind::MissingChannelMap));
}

#[test]
fn recommend_rmf_nul_minus_2_anodes_bad_mkf_and_format_a_options() {
    // 1. recommend_rmf fixes lx10*SEv1.0.rmf while preserving L1SEv1.1.rmf and v2.2
    assert_eq!(
        recommend_rmf(LaxpcUnit::Lxp10, 101.0, 239.1, false, true),
        "lx10SEv1.0.rmf"
    );
    assert_eq!(
        recommend_rmf(LaxpcUnit::Lxp10, 101.0, 241.1, false, true),
        "lx10cshp02SEv1.0.rmf"
    );
    assert_eq!(
        recommend_rmf(LaxpcUnit::Lxp10, 101.0, 237.1, false, true),
        "lx10cshm02SEv1.0.rmf"
    );
    assert_eq!(
        recommend_rmf(LaxpcUnit::Lxp10, 101.0, 239.1, true, true),
        "lx10L1SEv1.1.rmf"
    );
    assert_eq!(
        recommend_rmf(LaxpcUnit::Lxp10, 101.0, 239.1, true, false),
        "lx10L1v1.1.rmf"
    );
    assert_eq!(
        recommend_rmf(LaxpcUnit::Lxp10, 101.0, 239.1, false, false),
        "lx10v1.1.rmf"
    );
    assert_eq!(
        recommend_rmf(LaxpcUnit::Lxp10, 1200.0, 27.0, false, true),
        "lx10cshm212SEv2.2.rmf"
    );
    assert_eq!(
        recommend_rmf(LaxpcUnit::Lxp10, 3000.0, 35.0, false, true),
        "lx10cshm220SEv2.2.rmf"
    );
    assert_eq!(
        recommend_rmf(LaxpcUnit::Lxp20, 101.0, 224.1, false, true),
        "lx20SEv1.0.rmf"
    );

    // 2. nul=-2 cutoff & Layer-1 <20 keV rate sum
    assert_eq!(layer1_low_energy_cutoff_1024(LaxpcUnit::Lxp10, 2.0e8), 200);
    assert_eq!(layer1_low_energy_cutoff_1024(LaxpcUnit::Lxp10, 2.7e8), 100);
    assert_eq!(layer1_low_energy_cutoff_1024(LaxpcUnit::Lxp20, 2.7e8), 200);

    let mut rates_512 = vec![[0.0; 11]; 512];
    for (i, row) in rates_512.iter_mut().enumerate() {
        row[0] = 1.0; // A1
        row[1] = 2.0; // A2
        row[10] = if i < 200 { 10.0 } else { 1.0 };
    }
    let pha512 = BackgroundPha {
        exposure: 1000.0,
        mission_day: 100.0,
        rates: rates_512,
    };
    // ncf = 2 -> (i + 1) * 2 <= 200 => 100 channels * (1+2) = 300
    assert!((pha512.layer1_low_energy_rate(LaxpcUnit::Lxp10, 2.0e8) - 300.0).abs() < 1e-9);
    // post-2.59736e8 on Lxp10: ncl = 100 -> 50 channels * (1+2) = 150
    assert!((pha512.layer1_low_energy_rate(LaxpcUnit::Lxp10, 2.7e8) - 150.0).abs() < 1e-9);

    // 3. AnodeSelection FromStr
    assert_eq!(
        AnodeSelection::from_str("all").unwrap(),
        AnodeSelection::AllMain
    );
    assert_eq!(
        AnodeSelection::from_str("l1").unwrap(),
        AnodeSelection::Layer1
    );
    assert_eq!(
        AnodeSelection::from_str("layer2").unwrap(),
        AnodeSelection::Layer2
    );
    assert_eq!(
        AnodeSelection::from_str("a5").unwrap(),
        AnodeSelection::SingleAnode(5)
    );
    assert_eq!(
        AnodeSelection::from_str("1,a2,3").unwrap(),
        AnodeSelection::Custom(vec![1, 2, 3])
    );
    assert!(AnodeSelection::from_str("11").is_err());

    // 4. BackgroundCatalog nearest_active_entry skips 999.0 sentinels
    let cat = BackgroundCatalog::builtin();
    let nearest_lxp30 = cat.nearest_active_entry(LaxpcUnit::Lxp30, 1000.0).unwrap();
    assert_eq!(nearest_lxp30.short_name, "feb18");

    // 5. 4 bad-MKF UTC intervals
    assert_eq!(
        overlapping_bad_mkf_intervals(2.6530e8, 2.6537e8),
        vec![(2.6536e8, 2.6544e8)]
    );
    assert_eq!(
        overlapping_bad_mkf_intervals(3.1755e8, 3.1760e8),
        vec![(3.1752e8, 3.1763e8)]
    );
    assert_eq!(
        overlapping_bad_mkf_intervals(3.3760e8, 3.3762e8),
        vec![(3.3756e8, 3.3765e8)]
    );
    assert_eq!(
        overlapping_bad_mkf_intervals(3.4890e8, 3.4892e8),
        vec![(3.4888e8, 3.4896e8)]
    );
    assert!(overlapping_bad_mkf_intervals(1.8990e8, 1.8995e8).is_empty());

    // 6. Format-A configurable EVENTS HDU name + earth_occultation/anodes wrappers
    let dir = tempdir().unwrap();
    let p_fa = dir.path().join("events_named.fits");
    let evs = vec![CalibratedEvent {
        time_utc: 189_907_201.5,
        channel: 45,
        anode_id: 1,
        layer: 1,
        detector_id: 1,
    }];
    let meta = OgipMeta {
        instrume: "LAXPC".into(),
        tstart: 189_907_200.0,
        tstop: 189_907_300.0,
        exposure: 100.0,
        ..Default::default()
    };
    write_format_a_event_fits_with_options(
        &p_fa,
        &evs,
        &[(189_907_200.0, 189_907_300.0)],
        1024,
        "EVENTS",
        &meta,
    )
    .unwrap();
    let f_fa = FitsFile::open(&p_fa).unwrap();
    assert!(validate_ogip(&f_fa).is_empty());
    assert!(f_fa.hdu_by_name("EVENTS").is_ok());

    // 7. extract_lightcurve & extract_spectrum with earth_occultation (je = -1) & Layer1 anodes
    let mkf_p = dir.path().join("occ.mkf");
    let tct_p = dir.path().join("occ.tct");
    let ea_p = dir.path().join("occ_lxp1EA_level1.fits");
    let t_utc0 = 2.6537e8; // overlaps bad-MKF interval 1
    let n_secs = 20usize;
    let times: Vec<f64> = (0..=n_secs).map(|i| t_utc0 + i as f64).collect();
    // First 10s Earth-occulted (ELV=-15), next 10s on-source (ELV=+30)
    let elv: Vec<f64> = (0..=n_secs)
        .map(|i| if i < 10 { -15.0 } else { 30.0 })
        .collect();
    write_synthetic_mkf_fits(
        &mkf_p,
        &times,
        &vec![83.0; times.len()],
        &elv,
        &vec![100.0; times.len()],
        &vec![0.0; times.len()],
        &vec![7000.0; times.len()],
    );
    write_synthetic_tct_fits(&tct_p, t_utc0 - 1.0, 1000.0, 40.0);
    write_synthetic_ea_fits(&ea_p, 1, 1001.0, t_utc0, n_secs, &[120u16; 100]);

    let lc_res = extract_lightcurve(&LightcurveConfig {
        unit: Some(LaxpcUnit::Lxp10),
        ea_paths: vec![ea_p.clone()],
        mkf_paths: vec![mkf_p.clone()],
        tct_paths: vec![tct_p.clone()],
        output_path: dir.path().join("occ.lcurv"),
        filter: EventFilter {
            anodes: AnodeSelection::Layer1,
            ..Default::default()
        },
        gti_config: GtiConfig {
            earth_occultation: true,
            ..Default::default()
        },
        ..Default::default()
    })
    .unwrap();
    assert!(lc_res.exposure_sec >= 8.0 && lc_res.exposure_sec <= 11.0);
    assert!(lc_res
        .warnings
        .iter()
        .any(|w| w.kind == LaxpcWarningKind::BadMkfInterval));

    let sp_res = extract_spectrum(&SpectrumConfig {
        unit: Some(LaxpcUnit::Lxp10),
        ea_paths: vec![ea_p],
        mkf_paths: vec![mkf_p],
        tct_paths: vec![tct_p],
        output_path: dir.path().join("occ.spec"),
        filter: EventFilter {
            anodes: AnodeSelection::Layer1,
            ..Default::default()
        },
        gti_config: GtiConfig {
            earth_occultation: true,
            ..Default::default()
        },
        ..Default::default()
    })
    .unwrap();
    assert!(sp_res.exposure_sec >= 8.0 && sp_res.exposure_sec <= 11.0);
}

fn make_synthetic_backfit_bytes(cav: f64) -> Vec<u8> {
    let mut out = Vec::new();
    let push_rec = |buf: &mut Vec<u8>, payload: &[u8]| {
        let len = payload.len() as u32;
        buf.extend_from_slice(&len.to_le_bytes());
        buf.extend_from_slice(payload);
        buf.extend_from_slice(&len.to_le_bytes());
    };
    let mut r0 = Vec::with_capacity(32);
    r0.extend_from_slice(&4i32.to_le_bytes()); // no
    r0.extend_from_slice(&4i32.to_le_bytes()); // na
    r0.extend_from_slice(&6i32.to_le_bytes()); // iw
    r0.extend_from_slice(&36i32.to_le_bytes()); // mbk = (4+2)*(4+2)
    r0.extend_from_slice(&cav.to_le_bytes());
    r0.extend_from_slice(&84494.9f64.to_le_bytes());
    push_rec(&mut out, &r0);

    let mut r1 = Vec::new();
    for k in [0.0f64, 90.0, 180.0, 360.0] {
        r1.extend_from_slice(&k.to_le_bytes());
    }
    push_rec(&mut out, &r1);

    let mut r2 = Vec::new();
    for k in [-6.0f64, -2.0, 2.0, 6.0] {
        r2.extend_from_slice(&k.to_le_bytes());
    }
    push_rec(&mut out, &r2);

    let mut r3 = Vec::new();
    for _ in 0..36 {
        r3.extend_from_slice(&cav.to_le_bytes());
    }
    push_rec(&mut out, &r3);
    out
}

#[test]
fn format_a_gti_intersection_disjoint_fallback_and_nul_minus_2_corr_lcsr() {
    let dir = tempdir().unwrap();
    let orb_dir = dir.path().join("01509");
    let l1_dir = orb_dir.join("lxp1").join("modeEA");
    let l2_dir = orb_dir.join("lxp2").join("modeEA");
    std::fs::create_dir_all(&l1_dir).unwrap();
    std::fs::create_dir_all(&l2_dir).unwrap();

    // Common MKF & TCT covering 30 s
    let t_utc0 = 189_900_000.0; // day ~102
    let n_secs = 30usize;
    let times: Vec<f64> = (0..=n_secs).map(|i| t_utc0 + i as f64).collect();
    // Lxp1 active at 0..20s (ELV=30), Lxp2 active at 10..30s -> overlap 10..20s
    write_synthetic_mkf_fits(
        &orb_dir.join("common.mkf"),
        &times,
        &vec![83.0; times.len()],
        &vec![30.0; times.len()],
        &vec![100.0; times.len()],
        &vec![0.0; times.len()],
        &vec![7000.0; times.len()],
    );
    write_synthetic_tct_fits(&orb_dir.join("common.tct"), t_utc0 - 1.0, 1000.0, 60.0);
    // Unit 1 has events in 0..20s (1000..1020), Unit 2 has events in 10..30s (1010..1030)
    write_synthetic_ea_fits(
        &l1_dir.join("obs_lxp1EA_level1.fits"),
        1,
        1001.0,
        t_utc0,
        20,
        &[120u16; 100],
    );
    write_synthetic_ea_fits(
        &l2_dir.join("obs_lxp2EA_level1.fits"),
        2,
        1011.0,
        t_utc0 + 10.0,
        20,
        &[120u16; 100],
    );

    // 1. Overlapping GTIs: Format-A GTI must be the intersection (~10 s, NOT ~30 s union!)
    let caldb = dir.path().join("caldb");
    std::fs::create_dir_all(&caldb).unwrap();
    let mut ch10 = String::new();
    for i in 0..512 {
        ch10.push_str(&format!(
            "{:.3} {:.3}\n",
            i as f64 * 0.2,
            (i + 1) as f64 * 0.2
        ));
    }
    std::fs::write(caldb.join("lxp10.channel"), &ch10).unwrap();
    std::fs::write(
        caldb.join("gaina8.dat"),
        "90.0 239.1 15.0 470.0 15.0 224.1 15.0 450.0 15.0\n120.0 239.1 15.0 470.0 15.0 224.1 15.0 450.0 15.0\n",
    )
    .unwrap();
    std::fs::write(
        caldb.join("backfitL1.lxp10jan16"),
        make_synthetic_backfit_bytes(40.0),
    )
    .unwrap();
    let mut se_pha_txt =
        String::from("#  Exposure = 1000.0  lxp1  Channels: 0 511  day: 100  rate: 100.0\n");
    for ch in 0..512 {
        // Put counts in A1+A2 in low channels (< 100 -> 200 1024-scale) and above
        se_pha_txt.push_str(&format!("{ch:5}"));
        for a in 0..10 {
            let v = if a < 2 && ch < 100 { 0.2 } else { 0.05 };
            se_pha_txt.push_str(&format!("  {v:10.4E}"));
        }
        se_pha_txt.push_str("  0.5000E+00\n");
    }
    std::fs::write(caldb.join("backlxp10jan16SE.pha"), &se_pha_txt).unwrap();
    std::fs::write(caldb.join("backlxp10jan16.pha"), &se_pha_txt).unwrap();

    let res_overlap = run_pipeline(&PipelineConfig {
        input_dir: Some(dir.path().to_path_buf()),
        output_dir: dir.path().join("out_overlap"),
        units: vec![LaxpcUnit::Lxp10, LaxpcUnit::Lxp20],
        caldb_dir: Some(caldb.clone()),
        background_model_path: Some(caldb.join("backfit.lxp10jan16")),
        background_pha_path: Some(caldb.join("backlxp10jan16.pha")),
        background_method: BackgroundMethod::Layer1LowEnergy2D,
        filter: EventFilter {
            single_only: true,
            ..Default::default()
        },
        write_format_a_combined: true,
        ..Default::default()
    })
    .unwrap();

    let fa_path = res_overlap.format_a_event_fits_path.as_ref().unwrap();
    let f_fa = FitsFile::open(fa_path).unwrap();
    let gti_hdu = f_fa.hdu_by_name("GTI").unwrap();
    let gti_exp = gti_hdu.header().get_f64("EXPOSURE").unwrap();
    assert!(
        gti_exp > 5.0 && gti_exp < 15.0,
        "expected intersected Format-A GTI ~10s, got {gti_exp:.2}s"
    );
    // Unit 1 must have produced lxp1level2_corr.lcsr with BACKAPP=T and HDUCLAS2=NET
    let corr_p = res_overlap.unit_results[0]
        .corr_lightcurve_fits_path
        .as_ref()
        .expect("expected corr_lightcurve_fits_path");
    let f_corr = FitsFile::open(corr_p).unwrap();
    assert!(validate_ogip(&f_corr).is_empty());
    let rate_hdr = f_corr.hdu_by_name("RATE").unwrap().header();
    assert_eq!(rate_hdr.get_bool("BACKAPP"), Some(true));
    assert_eq!(rate_hdr.get_str("HDUCLAS2"), Some("NET"));

    // 2. Disjoint GTIs: rewrite Lxp2 EA to start at 1025s (after Lxp1 ends at 1021s) -> DisjointFormatAGti warning
    write_synthetic_ea_fits(
        &l2_dir.join("obs_lxp2EA_level1.fits"),
        2,
        1025.0,
        t_utc0 + 24.0,
        10,
        &[120u16; 100],
    );
    let res_disjoint = run_pipeline(&PipelineConfig {
        input_dir: Some(dir.path().to_path_buf()),
        output_dir: dir.path().join("out_disjoint"),
        units: vec![LaxpcUnit::Lxp10, LaxpcUnit::Lxp20],
        write_format_a_combined: true,
        ..Default::default()
    })
    .unwrap();
    assert!(res_disjoint
        .warnings
        .iter()
        .any(|w| w.kind == LaxpcWarningKind::DisjointFormatAGti));
    assert!(res_disjoint.format_a_total_events > 0);
}

#[test]
fn deadtime_dynamic_saturation_guard_and_ogip_quality_flags() {
    // 1. Dynamic threshold scales with active deadtime constant tau
    assert!((deadtime_saturation_rate_cps(43.0e-6) - 23_000.0).abs() < 1e-9);
    assert!((deadtime_saturation_rate_cps(20.0e-6) - 49_450.0).abs() < 1e-6);
    assert!((deadtime_saturation_rate_cps(100.0e-6) - 9_890.0).abs() < 1e-6);
    assert!(deadtime_saturation_rate_cps(0.0).is_infinite());

    // At tau = 20 us, 25,000 cps is 50% load (not saturated: factor = 2.0)
    let (f_20, sat_20) = deadtime_factor_checked(25_000.0, 20.0e-6);
    assert!(!sat_20);
    assert!((f_20 - 2.0).abs() < 1e-12);
    // At tau = 100 us, 10,000 cps exceeds 0.989 load -> saturated
    let (f_100, sat_100) = deadtime_factor_checked(10_000.0, 100.0e-6);
    assert!(sat_100);
    assert_eq!(f_100, 1.0);

    // 2. Saturated spectrum flags `deadtime_saturated` and writes QUALITY=2, DEADAPP=F
    let mut events = Vec::with_capacity(200);
    for i in 0..200 {
        events.push(EaEvent {
            time_ins: 100.0 + (i as f64) * 0.0005,
            pha: 100,
            anode: 1,
            kind: EventKind::Single,
            unit_id: 1,
        });
    }
    // 200 counts in 0.1 s -> 2,000 cps; with custom tau = 500 us, tau*R = 1.0 >= 0.989 -> saturated
    let spec = build_spectrum(
        &events,
        &[(100.0, 100.1)],
        &[],
        LaxpcUnit::Lxp10,
        &EventFilter::default(),
        256,
        500.0e-6,
    )
    .unwrap();
    assert!(spec.deadtime_saturated);

    let dir = tempdir().unwrap();
    let spec_path = dir.path().join("sat.spec");
    let meta = OgipMeta {
        instrume: "LAXPC".into(),
        tstart: 100.0,
        tstop: 100.1,
        exposure: 0.1,
        ..Default::default()
    };
    write_spectrum_fits_with_quality(
        &spec_path,
        LaxpcUnit::Lxp10,
        &spec.selected_rate,
        &spec.selected_stat_err,
        spec.exposure_sec,
        500.0e-6,
        &EventFilter::default(),
        "NONE",
        "NONE",
        &meta,
        spec.deadtime_saturated,
    )
    .unwrap();
    let f_spec = FitsFile::open(&spec_path).unwrap();
    assert!(validate_ogip(&f_spec).is_empty());
    let spec_hdr = f_spec.hdu_by_name("SPECTRUM").unwrap().header();
    assert_eq!(spec_hdr.get_i64("QUALITY"), Some(2));
    assert_eq!(spec_hdr.get_bool("DEADAPP"), Some(false));

    // 3. Light curve with one normal bin + one saturated bin masks saturated bin as NaN + QUALITY=2
    let raw = RawBinnedCounts {
        t0_ins: 100.0,
        tbin: 1.0,
        selected_counts: vec![500.0, 12_000.0],
        all_main_counts: vec![500.0, 12_000.0],
    };
    let lc = build_lightcurve(
        &raw,
        &[(99.0, 103.0)],
        &[],
        LaxpcUnit::Lxp10,
        100.0e-6,
        |t| t + 1000.0,
        None,
    );
    assert_eq!(lc.saturated_bins, 1);
    assert_eq!(lc.bin_saturated, vec![false, true]);
    assert!(lc.rate_cps[0].is_finite() && lc.rate_cps[0] > 500.0);
    assert!(lc.rate_cps[1].is_nan());
    assert!(lc.error_cps[1].is_nan());
    assert!((lc.mean_rate_cps - lc.rate_cps[0]).abs() < 1e-9);

    let lc_path = dir.path().join("sat.lcurv");
    write_lightcurve_fits(
        &lc_path,
        &lc,
        &lc.rate_cps,
        &lc.error_cps,
        &[(1100.0, 1102.0)],
        &EventFilter::default(),
        100.0e-6,
        false,
        &meta,
    )
    .unwrap();
    let f_lc = FitsFile::open(&lc_path).unwrap();
    assert!(validate_ogip(&f_lc).is_empty());
    let bt = f_lc.hdu_by_name("RATE").unwrap().as_bintable().unwrap();
    assert_eq!(bt.read_col_i16("QUALITY").unwrap(), vec![0, 2]);
    let rates = bt.read_col_f64("RATE").unwrap();
    assert!(rates[0].is_finite());
    assert!(rates[1].is_nan());
}
