//! Unit and real-data integration tests for `astrosat-czti`.

use std::path::Path;

use astrosat_czti::bindata::*;
use astrosat_czti::bunchclean::*;
use astrosat_czti::datasel::*;
use astrosat_czti::evtclean::*;
use astrosat_czti::evtencor::*;
use astrosat_czti::fits_io::*;
use astrosat_czti::gaas::*;
use astrosat_czti::gtigen::*;
use astrosat_czti::image::*;
use astrosat_czti::noiseclean::*;
use astrosat_czti::pha2energy::*;
use astrosat_czti::pipeline::*;
use astrosat_czti::pixclean::*;
use astrosat_czti::science2event::*;
use astrosat_czti::stages::*;
use astrosat_czti::types::*;
use astrosat_fits::{validate_ogip, FitsFile};
use tempfile::tempdir;

/// Helper: encode 1024 words into a 2048-byte big-endian CZTI packet.
fn words_to_be_packet(words: &[u16; PACKET_WORDS]) -> [u8; PACKET_SIZE_BYTES] {
    let mut out = [0u8; PACKET_SIZE_BYTES];
    for (i, &w) in words.iter().enumerate() {
        let b = w.to_be_bytes();
        out[2 * i] = b[0];
        out[2 * i + 1] = b[1];
    }
    out
}

#[test]
fn detxy_mapping_and_inverse_all_quadrants() {
    for q in 0..4u8 {
        for det in 0..16u8 {
            for pix in 0..=255u8 {
                let (detx, dety) = detid_pixid_to_detxy(q, det, pix);
                assert!(detx < 64 && dety < 64);
                let (d2, p2) = detxy_to_detid_pixid(q, detx, dety);
                assert_eq!(
                    (d2, p2),
                    (det, pix),
                    "roundtrip failed for q={q}, det={det}, pix={pix}"
                );

                let (lx, ly) = detxy_to_locxy(q, detx, dety);
                assert!(lx < 128 && ly < 128);
            }
        }
    }
    // Check explicit flip rules: Q0 flips dety, Q1 flips detx
    assert_eq!(detid_pixid_to_detxy(0, 0, 0), (0, 63));
    assert_eq!(detid_pixid_to_detxy(3, 0, 0), (0, 63));
    assert_eq!(detid_pixid_to_detxy(1, 0, 0), (63, 0));
    assert_eq!(detid_pixid_to_detxy(2, 0, 0), (63, 0));
}

#[test]
fn science2event_normal_reduced_and_onboard_bunch_decoding() {
    // 1. Construct a Mode 0 (3-word normal event + VetoSpec) packet 0 with 2 normal events + 1 onboard bunch
    let mut w = [0u16; PACKET_WORDS];
    w[0] = SYNC1;
    w[1] = SYNC2;
    // mml=0, dataID=0 (Q0), pktNo=0, modeID=0
    w[2] = 0x0000;
    // 12 frame header words + 240 feb+veto + 5*3 event words (2 normal + 3-record onboard bunch)
    w[3] = 12 + 240 + 15;
    w[4] = 42; // frameNo
    w[10] = 0x0001; // secondcount hi
    w[11] = 0x86A0; // secondcount lo -> 0x000186A0 = 100000 s
    w[15] = (2 << 14) | 100; // bootpageno = 2 (onboard bunch enabled), dcnt = 100

    // FEB header at word 16: EventReadMode=1 (bit 5), VetoSpecRange=0
    w[16] = 1 << 5;
    // Veto spectrum starts at word 16 + 8 = 24
    w[24] = 777;

    // Event records start at word 16 + 240 = 256
    // Event 1: normal, ntick=500 (0.01 s), pha=321, detid=5, pixid=42, veto=3, alpha=0
    w[256] = 500;
    w[257] = ((321 << 2) << 4) | 5;
    w[258] = (42 << 8) | (3 << 1);

    // Event 2: normal, ntick=1000 (0.02 s), pha=600, detid=7, pixid=100, veto=0, alpha=1
    w[259] = 1000;
    w[260] = ((600 << 2) << 4) | 7;
    w[261] = (100 << 8) | 1;

    // Event 3..5: onboard bunch (bunch_sync=7 in top 3 bits of word 0)
    // num_bunchevents = 4 (5 events), time_dsl = 3 (60 us), time_dfs = 1 (20 us)
    w[262] = (7 << 13) | (4 << 7) | (3 << 1) | 1;
    w[263] = ((150 << 2) << 4) | 2; // detid=2, pha=150
    w[264] = 11 << 8; // pixid=11
                      // Second record of bunch: ntick=2000
    w[265] = 2000;
    w[266] = ((160 << 2) << 4) | 2;
    w[267] = 12 << 8;
    // Third record of bunch: detid1..4 = (2, 3, 2, 4)
    w[268] = 2 | (3 << 4) | (2 << 8) | (4 << 12);
    w[269] = ((170 << 2) << 4) | 3;
    w[270] = 13 << 8;

    let raw = words_to_be_packet(&w);
    let stream = decode_quad_packets(0, &raw, &Science2EventConfig::default(), |t| t + 1000.0);

    assert_eq!(stream.total_packets, 1);
    assert_eq!(stream.valid_packets, 1);
    assert_eq!(stream.events.len(), 5);
    assert_eq!(stream.events.pha[0], 321);
    assert_eq!(stream.events.detid[0], 5);
    assert_eq!(stream.events.pixid[0], 42);
    assert_eq!(stream.events.veto[0], 3);
    assert_eq!(stream.events.alpha[0], 0);
    assert!((stream.events.cztseccnt[0] - 100_000.01).abs() < 1e-9);
    assert!((stream.events.time[0] - 101_000.01).abs() < 1e-9);

    assert_eq!(stream.events.pha[1], 600);
    assert_eq!(stream.events.alpha[1], 1);

    // Onboard bunch checks
    assert_eq!(stream.bunches.len(), 1);
    assert_eq!(stream.bunches.row_num[0], 2);
    assert_eq!(stream.bunches.num_event[0], 4);
    assert_eq!(stream.bunches.time_dfs[0], 1);
    assert_eq!(stream.bunches.time_dsl[0], 3);
    assert_eq!(stream.bunches.detid1[0], 2);
    assert_eq!(stream.bunches.detid2[0], 3);
    assert_eq!(stream.bunches.detid4[0], 4);

    // VetoSpec check (vetoSpecRange == 0 -> offset 24)
    assert_eq!(stream.veto_spec.veto_spec.len(), 1);
    assert_eq!(stream.veto_spec.veto_spec[0][24], 777);

    // 2. Test reduced mode (modeID=3, 2-word events, feb_veto_size=8)
    let mut wr = [0u16; PACKET_WORDS];
    wr[0] = SYNC1;
    wr[1] = SYNC2;
    wr[2] = (1 << 8) | 3; // dataID=1 (Q1), pktNo=0, modeID=3
    wr[3] = 12 + 8 + 2; // 1 reduced event
    wr[11] = 500;
    wr[16] = 1 << 5; // EventReadMode=1
                     // Reduced event at word 16 + 8 = 24: ntick=100 (9 bits << 7), pha_hi=25 (7 bits)
                     // word 25: pha_lo=2 (2 bits << 14), pixid=88 (8 bits << 6), veto=1 (bit 5), alpha=0 (bit 4), detid=9
    wr[24] = (100 << 7) | 25;
    wr[25] = (2 << 14) | (88 << 6) | (1 << 5) | 9;
    let raw_r = words_to_be_packet(&wr);
    let stream_r = decode_quad_packets(1, &raw_r, &Science2EventConfig::default(), |t| t);
    assert_eq!(stream_r.events.len(), 1);
    assert_eq!(stream_r.events.cztntick[0], 100);
    assert_eq!(stream_r.events.pha[0], ((25 << 2) | 2) << 1);
    assert_eq!(stream_r.events.detid[0], 9);
    assert_eq!(stream_r.events.pixid[0], 88);
    assert_eq!(stream_r.events.veto[0], 1);
}

#[test]
fn bunchclean_removes_bunches_100s_ticks_and_post_bunch_deadtime() {
    let mut ev = QuadEvents::new(0);
    let push = |ev: &mut QuadEvents, t: f64, czt: f64, det: u8, pix: u8| {
        let (dx, dy) = detid_pixid_to_detxy(0, det, pix);
        ev.time.push(t);
        ev.cztseccnt.push(czt);
        ev.cztntick.push(0);
        ev.pha.push(100);
        ev.detid.push(det);
        ev.pixid.push(pix);
        ev.detx.push(dx);
        ev.dety.push(dy);
        ev.veto.push(0);
        ev.alpha.push(0);
    };

    // Event 0: inside first 400 ms of 100s CZT clock tick (100.10 s) -> MUST be rejected!
    push(&mut ev, 1000.10, 100.10, 1, 10);
    // Event 1: clean single at 1001.00 s -> kept
    push(&mut ev, 1001.00, 101.00, 1, 10);
    // Events 2,3: clean double (20 us apart) at 1002.00 s -> both kept
    push(&mut ev, 1_002.000_000, 102.000_000, 2, 20);
    push(&mut ev, 1_002.000_020, 102.000_020, 2, 21);
    // Events 4..7: 4-event cosmic-ray bunch (20 us apart, dominant det=3) -> all removed
    push(&mut ev, 1_003.000_000, 103.000_000, 3, 1);
    push(&mut ev, 1_003.000_020, 103.000_020, 3, 2);
    push(&mut ev, 1_003.000_040, 103.000_040, 3, 3);
    push(&mut ev, 1_003.000_060, 103.000_060, 4, 4);
    // Event 8: 0.5 ms after bunch in SAME dominant det=3 (< skipT2=1ms) -> rejected!
    push(&mut ev, 1_003.000_560, 103.000_560, 3, 5);
    // Event 9: 0.5 ms after bunch in DIFFERENT det=5 (skipT1=0) -> kept!
    push(&mut ev, 1_003.000_600, 103.000_600, 5, 6);
    // Event 10: sentinel event at 1005.0 s (loop stops at nrows-1 in cztbunchcleanv2)
    push(&mut ev, 1_005.000_000, 105.000_000, 6, 7);

    let res = bunchclean_quad(
        &ev,
        &BunchTable::new(0),
        &[(1000.0, 1006.0)],
        &BunchCleanConfig::default(),
    );
    assert_eq!(res.out_bunches.len(), 1);
    assert_eq!(res.out_bunches.num_event[0], 3); // 4 - 1
    assert_eq!(res.events.len(), 4); // ev 1, 2, 3, 9
    assert_eq!(res.events.detid, vec![1, 2, 2, 5]);
    // Dominant module 3 suffered 1 ms deadtime + 60 us bunch -> lower exposure than module 5
    assert!(res.pixel_exposure[3 * 256] < res.pixel_exposure[5 * 256]);
}

#[test]
fn pha2energy_5_temp_bins_and_ebounds() {
    let mut ev = QuadEvents::new(0);
    // 5 events at different times spanning temperatures 0, 5, 10, 15, 20 C, plus PHA==0
    for (i, t) in [0.0, 10.0, 20.0, 30.0, 40.0, 50.0].iter().enumerate() {
        ev.time.push(*t);
        ev.cztseccnt.push(*t);
        ev.cztntick.push(0);
        ev.pha.push(if i == 5 { 0 } else { 100 });
        ev.detid.push(0);
        ev.pixid.push(0);
        ev.detx.push(0);
        ev.dety.push(63);
        ev.veto.push(0);
        ev.alpha.push(0);
    }

    let mut temp_tbl = TempTable::default();
    for (t, tc) in [
        (0.0, 1.0f32),
        (10.0, 5.0),
        (20.0, 10.0),
        (30.0, 15.0),
        (40.0, 20.0),
    ] {
        temp_tbl.time.push(t);
        temp_tbl.cztseccnt.push(t);
        temp_tbl.temperature.push([tc; 16]);
        temp_tbl.quad_flag.push(0);
    }
    let tseries = QuadTempSeries::from_temp_table(&temp_tbl, 0);

    let mut go = QuadGainOffset::default();
    for b in 0..5 {
        go.gain[b][0] = 0.2 + 0.1 * (b as f32);
        go.offset[b][0] = 5.0;
    }
    let ebounds = EboundsTable::default();

    pha2energy_quad(&mut ev, &tseries, &go, &ebounds);
    assert!((ev.energy[0] - 25.0).abs() < 1e-4);
    assert!((ev.energy[1] - 35.0).abs() < 1e-4);
    assert!((ev.energy[2] - 45.0).abs() < 1e-4);
    assert!((ev.energy[3] - 55.0).abs() < 1e-4);
    assert!((ev.energy[4] - 65.0).abs() < 1e-4);
    assert_eq!(ev.energy[5], 0.0);
    assert_eq!(ev.pi[0], 40); // (25 - 5) / 0.5 = 40
    assert_eq!(ev.pi[5], 0);
}

#[test]
fn gtigen_gaas_datasel_pixclean_noiseclean_evtencor_evtclean() {
    // 1. gtigen
    let rules = parse_mkf_threshold_text("ELV 1 5 -\nANG_OFFSET 1 - 0.03\nMOON_ANGLE 0 - -\n");
    assert_eq!(rules.len(), 2);
    let gtis = generate_czti_gtis(
        &[(0.0, 100.0)],
        &[(10.0, 10.5), (20.0, 80.0)],
        &[
            vec![(20.0, 80.0)],
            vec![(20.0, 80.0)],
            vec![(20.0, 80.0)],
            vec![(20.0, 80.0)],
        ],
        Some(&[(40.0, 45.0)]),
        Some(&[(15.0, 70.0)]),
        1.05,
    )
    .unwrap();
    // [10, 10.5] dropped (< 1.05s); [20, 80] - [40, 45] & [15, 70] -> [20, 40], [45, 70]
    assert_eq!(gtis.common, vec![(20.0, 40.0), (45.0, 70.0)]);

    // 2. gaas: identity alignment + satellite yaw=X, roll=Y, pitch=Z -> pointing (0,0,1) => pitch axis (0,0,1) => DEC=90
    let rpy = vec![RpySampleRad {
        time: 20.0,
        yaw_ra: 0.0,
        yaw_dec: 0.0,
        roll_ra: std::f64::consts::FRAC_PI_2,
        roll_dec: 0.0,
        pitch_ra: 0.0,
        pitch_dec: std::f64::consts::FRAC_PI_2,
    }];
    let asp = compute_quad_aspect(
        0,
        "test.teldef".into(),
        &TeldefMatrix::default(),
        &rpy,
        20.0,
        25.0,
        None,
    );
    assert!((asp.dec_deg - 90.0).abs() < 1e-3, "got dec={}", asp.dec_deg);

    // 3. evtencor secular gain drift & idempotency
    let drift_at_epoch = secular_gain_drift_factor(GAIN_DRIFT_EPOCH_SEC, true);
    assert!((drift_at_epoch - 0.994).abs() < 1e-6);
    let drift_1yr = secular_gain_drift_factor(GAIN_DRIFT_EPOCH_SEC + 365.0 * 86400.0, true);
    assert!(drift_1yr > drift_at_epoch);

    let mut ev = QuadEvents::new(0);
    for i in 0..10 {
        ev.time.push(25.0 + (i as f64));
        ev.cztseccnt.push(25.0 + (i as f64));
        ev.cztntick.push(0);
        ev.pha.push(200);
        ev.detid.push(0);
        ev.pixid.push(i as u8);
        ev.detx.push(i as u8);
        ev.dety.push(63);
        ev.veto.push(if i == 8 { 5 } else { 0 });
        ev.alpha.push(if i == 9 { 1 } else { 0 });
        ev.pi.push(100);
        ev.energy.push(55.0);
    }
    let ds = datasel_quad(&ev, &gtis.common);
    assert_eq!(ds.len(), 10);

    let mut gc = QuadGainCorCaldb::default();
    gc.lld[0] = 120; // pixel 0 should be cut by LLD!
    let ec1 = evtencor_quad(
        &ds,
        &gc,
        GAIN_DRIFT_EPOCH_SEC,
        false,
        &EvtEnCorConfig::default(),
    );
    assert_eq!(ec1.removed_by_lld_uld, 1);
    assert_eq!(ec1.events.len(), 9);
    // Idempotency: running again with already_gain_corrected=true does NOTHING
    let ec2 = evtencor_quad(
        &ec1.events,
        &gc,
        GAIN_DRIFT_EPOCH_SEC,
        true,
        &EvtEnCorConfig::default(),
    );
    assert!(ec2.skipped_already_corrected);
    assert_eq!(ec2.events.pi, ec1.events.pi);

    // 4. evtclean drops alpha != 0 (i=9) and veto != 0 (i=8)
    let cleaned = evtclean_quad(&ec1.events, &EvtCleanConfig::default());
    assert_eq!(cleaned.len(), 7);

    // 5. eventsep separates a 35 us double from singles
    let mut ev_sep = QuadEvents::new(0);
    for (i, &t) in [1.0, 2.0, 2.000_035, 3.0].iter().enumerate() {
        ev_sep.time.push(t);
        ev_sep.cztseccnt.push(t);
        ev_sep.cztntick.push(0);
        ev_sep.pha.push(100);
        ev_sep.detid.push(0);
        ev_sep.pixid.push(i as u8);
        ev_sep.detx.push(i as u8);
        ev_sep.dety.push(63);
        ev_sep.veto.push(0);
        ev_sep.alpha.push(0);
    }
    let (singles, doubles) = eventsep_quad(&ev_sep, 40e-6);
    assert_eq!(singles.len(), 2);
    assert_eq!(doubles.len(), 2);

    // 6. pixclean 5-sigma iterative clipping flags a hot pixel
    let mut dph = [10u64; PIXELS_PER_QUAD];
    dph[42] = 5000;
    dph[99] = 0;
    let mut flags = [pix_flag::GOOD; PIXELS_PER_QUAD];
    find_bad_pixels(&dph, &mut flags, 5.0);
    assert_eq!(flags[42], pix_flag::NOISY);
    assert_eq!(flags[99], pix_flag::DEAD);
    assert_eq!(flags[0], pix_flag::GOOD);
}

#[test]
fn radec2czti_mask_weight_normalization_imaging_and_ogip_outputs() {
    // 1. On-axis source at Roll=(83.63, 22.01, rot=0) -> tx=0, ty=0
    let (tx0, ty0) = radec_to_czti_tx_ty(83.63, 22.01, 0.0, 83.63, 22.01);
    assert!(tx0.abs() < 1e-6 && ty0.abs() < 1e-6, "got ({tx0}, {ty0})");
    assert!(validate_fov(tx0, ty0).is_ok());

    // Off-axis source 10 deg away -> rejected by FOV check (> 5.8 deg)
    let (tx_far, ty_far) = radec_to_czti_tx_ty(83.63, 22.01, 0.0, 94.0, 22.01);
    assert!(validate_fov(tx_far, ty_far).is_err());

    // 2. Coded-mask weight renormalization: uniform background must cancel to ZERO!
    let mut mask64 = vec![vec![0.0f32; QUAD_DIM]; QUAD_DIM];
    let mut rng_state: u64 = 0x5DEECE66D1234567;
    for row in mask64.iter_mut() {
        for cell in row.iter_mut() {
            // Deterministic aperiodic xorshift64 coded mask (~50% open)
            rng_state ^= rng_state << 13;
            rng_state ^= rng_state >> 7;
            rng_state ^= rng_state << 17;
            *cell = if (rng_state & 1) == 0 { 1.0 } else { 0.0 };
        }
    }
    let (open_frac, raw_w) = raytrace_quad_shadow_simple(0.0, 0.0, &mask64);
    let bp = BadpixTable::default();
    let bkgscal = vec![1.0f32; PIXELS_PER_QUAD * PI_CHANNELS];
    let lld_map = [[0i16; QUAD_DIM]; QUAD_DIM];
    let uld_map = [[511i16; QUAD_DIM]; QUAD_DIM];
    let pix_exp = [1.0f64; PIXELS_PER_QUAD];
    let mw = calculate_renormalized_weights(
        0, &open_frac, &raw_w, &bp, 0, &bkgscal, &lld_map, &uld_map, &pix_exp, 100,
    );
    // Sum of renormalized weights * BKGSCAL * pix_exp across a module MUST be ~0 (exact background cancellation!)
    let mut bkg_sum = 0.0f64;
    for dety in 0..16 {
        for detx in 0..16 {
            bkg_sum += mw.weight(detx, dety, 100) as f64;
        }
    }
    assert!(
        bkg_sum.abs() < 1e-4,
        "renormalized weights failed background cancellation: sum={bkg_sum}"
    );

    // 3. Sky imaging (`balcc` and `fft`) recovers on-axis source at center
    let mut dpi = vec![vec![0.0f32; QUAD_DIM]; QUAD_DIM];
    for y in 0..QUAD_DIM {
        for x in 0..QUAD_DIM {
            dpi[y][x] = 10.0 + 50.0 * mask64[y][x];
        }
    }
    let asp = QuadAspect {
        quad_id: 0,
        ra_deg: 83.63,
        dec_deg: 22.01,
        twist_deg: 0.0,
        ..Default::default()
    };
    let img_balcc = balanced_cross_correlation_from_mask(&dpi, &mask64, 5, &asp);
    let (px, py, pv) = img_balcc.peak().unwrap();
    assert_eq!(
        (px, py),
        (5, 5),
        "balcc peak should be centered at (5,5), got ({px},{py})"
    );
    assert!(
        (pv - 50.0).abs() < 1.0,
        "balcc amplitude expected ~50, got {pv}"
    );

    let img_fft = fft_cross_correlation(&dpi, &mask64, 1, &asp);
    let (fx, fy, _) = img_fft.peak().unwrap();
    assert_eq!((fx, fy), (img_fft.width / 2, img_fft.height / 2));

    // 3b. Off-axis FFT sign convention & Q2/Q3 yshift axis verification:
    // A source at (+tx, -ty) casts a mask shadow shifted on the detector by (-dx, +dy)
    // (i.e. `dpi[y][x] = mask[y - dy][x + dx]` with dx=4, dy=3).
    // Legacy `fft.h` places the sky peak at `(center + dx, center - dy)` (NOT 180-deg inverted!).
    let mut dpi_off = vec![vec![0.0f32; QUAD_DIM]; QUAD_DIM];
    for (y, row) in dpi_off.iter_mut().enumerate() {
        for (x, cell) in row.iter_mut().enumerate() {
            let sx = x as isize + 4;
            let sy = y as isize - 3;
            let m = if sx >= 0 && sx < QUAD_DIM as isize && sy >= 0 && sy < QUAD_DIM as isize {
                mask64[sy as usize][sx as usize]
            } else {
                0.0
            };
            *cell = 10.0 + 50.0 * m;
        }
    }
    let img_fft_off = fft_cross_correlation_with_shift(&dpi_off, &mask64, 1, 0.0, 0.0, &asp);
    let (ofx, ofy, _) = img_fft_off.peak().unwrap();
    let cx = img_fft_off.width / 2;
    let cy = img_fft_off.height / 2;
    assert_eq!(
        (ofx, ofy),
        (cx + 4, cy - 3),
        "FFT off-axis source sign should be (+4, -3), got ({}, {})",
        ofx as isize - cx as isize,
        ofy as isize - cy as isize
    );

    // Passing `yshift = 1.0` (as for Q2/Q3) must shift the peak along Y (not X!) by -1*ov.
    let img_fft_ysh = fft_cross_correlation_with_shift(&dpi, &mask64, 2, 0.0, 1.0, &asp);
    let (yx, yy, _) = img_fft_ysh.peak().unwrap();
    assert_eq!(
        (yx, yy),
        (img_fft_ysh.width / 2, img_fft_ysh.height / 2 - 2),
        "FFT yshift=1.0 (ov=2) should shift Y by -2 and leave X centered, got ({yx},{yy})"
    );

    // 3c. SHADOWLIB `balanced_cross_correlation` layout (ThetaX outer, ThetaY inner) + 0.10 deg WCS
    let grid_dim = 61usize;
    let target_tx_i = 54usize; // +2.40 deg
    let target_ty_i = 12usize; // -1.80 deg
    let mut synth_shadows: Vec<Vec<f32>> = vec![vec![0.5f32; PIXELS_PER_QUAD]; grid_dim * grid_dim];
    let mut flat_mask = vec![0.0f32; PIXELS_PER_QUAD];
    for (y, row) in mask64.iter().enumerate() {
        for (x, &v) in row.iter().enumerate() {
            flat_mask[y * QUAD_DIM + x] = v;
        }
    }
    // SHADOWLIB row index = tx_i * grid_dim + ty_i
    synth_shadows[target_tx_i * grid_dim + target_ty_i] = flat_mask;
    let shadow_refs: Vec<&[f32]> = synth_shadows.iter().map(|v| v.as_slice()).collect();
    let img_sl = balanced_cross_correlation(&dpi, &shadow_refs, grid_dim, &asp);
    let (slx, sly, _) = img_sl.peak().unwrap();
    assert_eq!(
        (slx, sly),
        (target_tx_i, target_ty_i),
        "SHADOWLIB balcc peak should be at (tx_i={target_tx_i}, ty_i={target_ty_i}), got ({slx},{sly})"
    );
    assert!(
        (img_sl.wcs.cdelt1 - 0.10).abs() < 1e-12 && (img_sl.wcs.cdelt2 - 0.10).abs() < 1e-12,
        "SHADOWLIB balcc WCS scale should be 0.10 deg/pix, got ({}, {})",
        img_sl.wcs.cdelt1,
        img_sl.wcs.cdelt2
    );
    let tx_wcs = (slx as f64 + 1.0 - img_sl.wcs.crpix1b) * img_sl.wcs.cdelt1b;
    let ty_wcs = (sly as f64 + 1.0 - img_sl.wcs.crpix2b) * img_sl.wcs.cdelt2b;
    assert!(
        (tx_wcs - 2.40).abs() < 1e-9 && (ty_wcs + 1.80).abs() < 1e-9,
        "SHADOWLIB WCS (TX, TY) expected (+2.40, -1.80), got ({tx_wcs}, {ty_wcs})"
    );

    // 3d. Legacy `.pha` QUALITY & SNR-based logarithmic GROUPING parity (`level2validation.cpp`)
    let mut test_cnt = vec![0.0f32; PI_CHANNELS];
    let mut test_err = vec![0.0f32; PI_CHANNELS];
    for ch in 10..=450 {
        test_cnt[ch] = 100.0;
        test_err[ch] = 10.0;
    }
    let (q_flags, grp_flags) = compute_spectrum_quality_and_grouping(&test_cnt, &test_err, true);
    assert!(
        q_flags[0..34].iter().all(|&q| q == 5),
        "channels < 34 must have QUALITY=5"
    );
    assert!(
        q_flags[34..=390].iter().all(|&q| q == 0),
        "good channels 34..=390 must have QUALITY=0"
    );
    assert!(
        q_flags[391..PI_CHANNELS].iter().all(|&q| q == 5),
        "channels > 390 must have QUALITY=5"
    );
    assert!(
        grp_flags[0..34].iter().all(|&g| g == 1),
        "ungrouped low channels must be 1"
    );
    assert!(
        grp_flags[34..=390].contains(&-1),
        "SNR-based logarithmic grouping should group high-E bins"
    );
    assert!(
        grp_flags[391..PI_CHANNELS].iter().all(|&g| g == 1),
        "ungrouped high channels must be 1"
    );
    let (q_zero, grp_zero) = compute_spectrum_quality_and_grouping(
        &vec![0.0; PI_CHANNELS],
        &vec![0.0; PI_CHANNELS],
        true,
    );
    assert!(
        q_zero.iter().all(|&q| q == 0),
        "zero-count spectrum keeps QUALITY=0"
    );
    assert!(
        grp_zero.iter().all(|&g| g == 1),
        "zero-count spectrum keeps GROUPING=1"
    );

    // 4. Tantalum absorption sanity check (K-edge jump at 67.42 keV)
    assert!(absco_ta(70.0) > absco_ta(60.0));
    assert!(ta_mask_transmission(30.0) < 0.01);
    assert!(ta_mask_transmission(200.0) > 0.3);

    // 5. OGIP .pha, .lc, .rsp write & validate_ogip
    let dir = tempdir().unwrap();
    let meta = CztiObsMeta {
        obs_id: Some("9000000406".into()),
        object: Some("TEST_SRC".into()),
        tstart: 197_000_000.0,
        tstop: 197_000_100.0,
        ..Default::default()
    };
    let spec = CztiSpectrum {
        quad_id: Some(0),
        channel: (0..512).collect(),
        counts: vec![10.0; 512],
        stat_err: vec![3.16; 512],
        sys_err: vec![0.02; 512],
        quality: vec![0; 512],
        grouping: vec![1; 512],
        exposure: 100.0,
        thetax_deg: 0.0,
        thetay_deg: 0.0,
        mask_weighted: true,
        badpix_threshold: 0,
        gti_type: GtiType::Quad,
        respfile: "test.rsp".into(),
        tstart: meta.tstart,
        tstop: meta.tstop,
    };
    let pha_path = dir.path().join("test.pha");
    write_spectrum_file(&pha_path, &meta, &spec).unwrap();
    let pha_fits = FitsFile::open(&pha_path).unwrap();
    let pha_issues = validate_ogip(&pha_fits);
    assert!(pha_issues.is_empty(), "PHA OGIP issues: {pha_issues:?}");

    let lc = CztiLightCurve {
        quad_id: Some(0),
        time: vec![197_000_005.0, 197_000_015.0],
        rate: vec![12.0, 11.5],
        error: vec![1.1, 1.0],
        fracexp: vec![0.95, 0.90],
        timedel: 10.0,
        tstart: meta.tstart,
        tstop: meta.tstop,
        emin_kev: 20.0,
        emax_kev: 100.0,
        thetax_deg: 0.0,
        thetay_deg: 0.0,
        mask_weighted: true,
        badpix_threshold: 0,
    };
    let lc_path = dir.path().join("test.lc");
    write_lightcurve_file(&lc_path, &meta, &lc).unwrap();
    let lc_fits = FitsFile::open(&lc_path).unwrap();
    let lc_issues = validate_ogip(&lc_fits);
    assert!(lc_issues.is_empty(), "LC OGIP issues: {lc_issues:?}");

    let ebounds = EboundsTable::default();
    let rsp = CztiResponse {
        quad_id: Some(0),
        n_ebins: 4,
        n_pibins: 512,
        energ_lo: vec![10.0, 20.0, 30.0, 40.0],
        energ_hi: vec![20.0, 30.0, 40.0, 50.0],
        matrix: {
            let mut m = vec![0.0f32; 4 * 512];
            m[20] = 100.0;
            m[512 + 40] = 120.0;
            m[2 * 512 + 60] = 110.0;
            m[3 * 512 + 80] = 90.0;
            m
        },
        ebounds_channel: ebounds.channel,
        ebounds_emin: ebounds.e_min,
        ebounds_emax: ebounds.e_max,
    };
    let rsp_path = dir.path().join("test.rsp");
    write_response_file(&rsp_path, &meta, &rsp).unwrap();
    let rsp_fits = FitsFile::open(&rsp_path).unwrap();
    let rsp_issues = validate_ogip(&rsp_fits);
    assert!(rsp_issues.is_empty(), "RSP OGIP issues: {rsp_issues:?}");
}

fn test_data_root() -> Option<std::path::PathBuf> {
    std::env::var_os("ASTROSAT_TEST_DATA")
        .filter(|s| !s.is_empty())
        .map(std::path::PathBuf::from)
}

fn fitsverify_bin() -> Option<std::path::PathBuf> {
    std::env::var_os("FITSVERIFY_BIN")
        .filter(|s| !s.is_empty())
        .map(std::path::PathBuf::from)
}

#[test]
fn real_obsid_9000000406_end_to_end_pipeline_and_reference_parity() {
    let Some(data_root) = test_data_root() else {
        eprintln!("Skipping real ObsID 9000000406 test (ASTROSAT_TEST_DATA not set)");
        return;
    };
    let base = data_root.join("sample/czti/czti_sample_data/20160331_T01_112T01_9000000406_level1");
    let ref_l2 =
        data_root.join("sample/czti/czti_sample_data/20160331_T01_112T01_9000000406_level2/modeM0");
    let caldb_dir = data_root.join("caldb/czti");
    if !base.exists() || !caldb_dir.exists() {
        eprintln!("Skipping real ObsID 9000000406 test (sample data not present)");
        return;
    }

    let out_dir = tempdir().unwrap();
    let mut cfg = CztiPipelineConfig::new(
        base.join("modeM0/AS1T01_112T01_9000000406cztM0_level1.fits"),
        Some(base.join("modeSS/AS1T01_112T01_9000000406cztSS_level1.fits")),
        base.join("aux/AS1T01_112T01_9000000406czt_level1.tct"),
        base.join("AS1T01_112T01_9000000406czt_level2.mkf"),
        &caldb_dir,
        out_dir.path(),
    );
    cfg.mkf_threshold_file = Some(base.join("mkfThresholds.txt"));
    // Run full 3 stages including mask-weighted spectrum, lightcurve, and response!
    cfg.bindata.time_binsize = 10.0;
    cfg.bindata.quads = vec![0, 1, 2, 3];
    cfg.image.algorithm = ImageAlgorithm::BalCC;

    let summary = run_pipeline(&cfg).expect("full CZTI L1->L2 pipeline should succeed");

    // Verify all 4 quadrants produced events, GTIs, aspects, DPH/DPI, images, spectra, LCs, RSPs
    for q in 0..4 {
        assert!(
            summary.stage1_raw_events[q] > 10_000,
            "Q{q} expected >10k raw events, got {}",
            summary.stage1_raw_events[q]
        );
        assert!(
            summary.stage1_bunchclean_events[q] > 5_000
                && summary.stage1_bunchclean_events[q] <= summary.stage1_raw_events[q],
            "Q{q} bunchclean events out of range: {}",
            summary.stage1_bunchclean_events[q]
        );
        assert!(
            summary.stage2_clean_events[q] > 1_000,
            "Q{q} clean events too low: {}",
            summary.stage2_clean_events[q]
        );
        assert!(
            summary.quad_exposures_sec[q] > 100.0,
            "Q{q} exposure too low: {}",
            summary.quad_exposures_sec[q]
        );
    }

    assert_eq!(summary.aspect_paths.len(), 4);
    assert_eq!(summary.image_paths.len(), 4);
    assert_eq!(summary.spectrum_paths.len(), 4);
    assert_eq!(summary.lightcurve_paths.len(), 4);
    assert_eq!(summary.response_paths.len(), 4);

    // Cross-check CHECKSUM/DATASUM & OGIP conformance on generated products
    for p in summary
        .spectrum_paths
        .iter()
        .chain(summary.lightcurve_paths.iter())
        .chain(summary.response_paths.iter())
    {
        let fits = FitsFile::open(p).unwrap();
        for h in fits.iter_hdus() {
            assert_eq!(
                h.verify_checksum(),
                (true, true),
                "bad checksum in {}",
                p.display()
            );
        }
        let issues = validate_ogip(&fits);
        assert!(
            issues.is_empty(),
            "OGIP issues in {}: {issues:?}",
            p.display()
        );
    }

    // Cross-check against official reference Level-2 outputs!
    if ref_l2.exists() {
        let ref_bc =
            FitsFile::open(ref_l2.join("AS1T01_112T01_9000000406cztM0_level2_bc.evt")).unwrap();
        let ref_clean =
            FitsFile::open(ref_l2.join("AS1T01_112T01_9000000406czt_level2_quad_clean.evt"))
                .unwrap();
        for q in 0..4 {
            let ref_bc_rows = ref_bc
                .hdu_by_name(&format!("Q{q}"))
                .unwrap()
                .as_bintable()
                .unwrap()
                .nrows();
            let our_bc_rows = summary.stage1_bunchclean_events[q];
            let rel_bc =
                ((our_bc_rows as f64) - (ref_bc_rows as f64)).abs() / (ref_bc_rows.max(1) as f64);
            eprintln!(
                "Q{q} bc.evt: ours={our_bc_rows}, ref={ref_bc_rows} (rel diff {:.3}%)",
                rel_bc * 100.0
            );
            assert!(
                rel_bc < 0.05,
                "Q{q} bc.evt row count diverged >5%: ours={our_bc_rows}, ref={ref_bc_rows}"
            );

            let ref_clean_hdu = ref_clean.hdu_by_name(&format!("Q{q}")).unwrap();
            let ref_clean_rows = ref_clean_hdu.as_bintable().unwrap().nrows();
            let ref_exp = ref_clean_hdu.header().get_f64("EXPOSURE").unwrap_or(0.0);
            let our_clean_rows = summary.stage2_clean_events[q];
            let our_exp = summary.quad_exposures_sec[q];
            eprintln!(
                "Q{q} clean.evt: ours={our_clean_rows} (exp={our_exp:.2}s), ref={ref_clean_rows} (exp={ref_exp:.2}s)"
            );
            let rel_exp = (our_exp - ref_exp).abs() / ref_exp.max(1.0);
            assert!(
                rel_exp < 0.05,
                "Q{q} exposure diverged >5%: ours={our_exp}, ref={ref_exp}"
            );

            // Check aspect RA/DEC/TWIST parity against official aspect_Q{q}
            // Note: official v1.0 reference averages over all 1297 s (including pre-GTI slew),
            // while our GTI-filtered GAAS averages over the 365 s on-Crab GTI (RA=83.633, DEC=22.014).
            let ref_asp_path =
                ref_l2.join(format!("AS1T01_112T01_9000000406cztM0_level2.aspect_Q{q}"));
            if ref_asp_path.exists() {
                let ref_asp = FitsFile::open(&ref_asp_path).unwrap();
                let h = ref_asp.hdu_by_name("ASPECT").unwrap().header();
                let ref_ra = h.get_f64("RA").unwrap();
                let ref_dec = h.get_f64("DEC").unwrap();
                let ref_tw = h.get_f64("TWIST").unwrap();
                let (our_ra, our_dec, our_tw) = summary.quad_aspect_deg[q];
                eprintln!(
                    "Q{q} aspect (GTI): ours=({our_ra:.4}, {our_dec:.4}, {our_tw:.4}), ref(all-time)=({ref_ra:.4}, {ref_dec:.4}, {ref_tw:.4})"
                );
                assert!(
                    (our_ra - ref_ra).abs() < 0.25,
                    "Q{q} RA mismatch: ours={our_ra}, ref={ref_ra}"
                );
                assert!(
                    (our_dec - ref_dec).abs() < 0.25,
                    "Q{q} DEC mismatch: ours={our_dec}, ref={ref_dec}"
                );
                assert!(
                    (our_tw - ref_tw).abs() < 0.5,
                    "Q{q} TWIST mismatch: ours={our_tw}, ref={ref_tw}"
                );
            }
        }
    }

    // Also verify Generalized v3.0 noise-cleaning algorithm runs cleanly through Stage 2 on real data!
    let gen_dir = tempdir().unwrap();
    let mut gen_cfg = CztiPipelineConfig::new(
        base.join("modeM0/AS1T01_112T01_9000000406cztM0_level1.fits"),
        Some(base.join("modeSS/AS1T01_112T01_9000000406cztSS_level1.fits")),
        base.join("aux/AS1T01_112T01_9000000406czt_level1.tct"),
        base.join("AS1T01_112T01_9000000406czt_level2.mkf"),
        caldb_dir,
        gen_dir.path(),
    );
    gen_cfg.mkf_threshold_file = Some(base.join("mkfThresholds.txt"));
    gen_cfg.evt_sel_algo = EventSelectionAlgo::Generalized;
    gen_cfg.exit_stage = 2;
    let gen_sum = run_pipeline(&gen_cfg).expect("Generalized v3.0 pipeline should succeed");
    for (q, &cnt) in gen_sum.stage2_clean_events.iter().enumerate() {
        assert!(cnt > 1_000, "Generalized Q{q} clean events too low: {cnt}");
    }
    eprintln!(
        "Generalized v3.0 clean events: {:?}",
        gen_sum.stage2_clean_events
    );

    // Run NASA HEASARC fitsverify on ALL generated Level-2 FITS products if FITSVERIFY_BIN is set
    if let Some(fitsverify) = fitsverify_bin().filter(|p| p.exists()) {
        let mut all_products = Vec::new();
        for p in [
            &summary.bc_evt_path,
            &summary.clean_evt_path,
            &summary.gti_path,
            &summary.badpix_path,
            &summary.livetime_path,
            &summary.dph_path,
            &summary.dpi_path,
        ]
        .into_iter()
        .flatten()
        {
            all_products.push(p.clone());
        }
        all_products.extend(summary.aspect_paths.iter().cloned());
        all_products.extend(summary.image_paths.iter().cloned());
        all_products.extend(summary.spectrum_paths.iter().cloned());
        all_products.extend(summary.lightcurve_paths.iter().cloned());
        all_products.extend(summary.response_paths.iter().cloned());

        for p in &all_products {
            let out = std::process::Command::new(&fitsverify)
                .arg("-e")
                .arg(p)
                .output()
                .expect("failed to invoke fitsverify");
            let stdout = String::from_utf8_lossy(&out.stdout);
            let stderr = String::from_utf8_lossy(&out.stderr);
            assert!(
                out.status.success(),
                "fitsverify failed on {}:\nSTDOUT:\n{stdout}\nSTDERR:\n{stderr}",
                p.display()
            );
        }
        eprintln!(
            "fitsverify: 0 errors across all {} generated CZTI L2 FITS products!",
            all_products.len()
        );
    }
}

#[test]
fn audit_integrity_and_legacy_parity_regression_suite() {
    // 1. Mid-bunch frame truncation must NEVER desynchronize event columns across frames
    let mut f1 = [0u16; PACKET_WORDS];
    f1[0] = SYNC1;
    f1[1] = SYNC2;
    f1[2] = 0x0000;
    f1[3] = 12 + 240 + 6; // 1 normal event + ONLY 1 record of a 3-record onboard bunch!
    f1[4] = 1;
    f1[11] = 100;
    f1[15] = (2 << 14) | 10;
    f1[16] = 1 << 5;
    f1[256] = 50;
    f1[257] = ((111 << 2) << 4) | 1;
    f1[258] = 10 << 8;
    // Partial bunch record 0 only:
    f1[259] = (7 << 13) | (4 << 7) | (2 << 1) | 1;
    f1[260] = ((222 << 2) << 4) | 2;
    f1[261] = 20 << 8;

    let mut f2 = [0u16; PACKET_WORDS];
    f2[0] = SYNC1;
    f2[1] = SYNC2;
    f2[2] = 0x0000;
    f2[3] = 12 + 240 + 3; // 1 normal event in frame 2
    f2[4] = 2;
    f2[11] = 101;
    f2[15] = (2 << 14) | 10;
    f2[16] = 1 << 5;
    f2[256] = 60;
    f2[257] = ((333 << 2) << 4) | 3;
    f2[258] = 30 << 8;

    let mut raw = Vec::new();
    raw.extend_from_slice(&words_to_be_packet(&f1));
    raw.extend_from_slice(&words_to_be_packet(&f2));
    let stream = decode_quad_packets(0, &raw, &Science2EventConfig::default(), |t| t);
    assert_eq!(stream.events.len(), 2);
    assert_eq!(stream.events.pha, vec![111, 333]);
    assert_eq!(stream.events.detid, vec![1, 3]);
    assert_eq!(stream.bunches.len(), 0);

    // 2. Wichmann-Hill PRNG exact legacy modulus 30319
    let mut rng = WichmannHillRng::new(5, 11, 17);
    let u0 = rng.next_f64();
    let expected = (855.0 / 30269.0 + 1892.0 / 30307.0 + 2890.0 / 30319.0_f64).fract();
    assert!(
        (u0 - expected).abs() < 1e-12,
        "u0={u0}, expected={expected}"
    );

    // 3. ADDITIONAL_LLD clamping
    let mut lld_q1 = vec![20i16; PIXELS_PER_QUAD];
    apply_additional_lld(1, &mut lld_q1);
    assert_eq!(lld_q1[0], 20);
    assert_eq!(lld_q1[7 * 256], 58);
    assert_eq!(lld_q1[11 * 256 + 10], 62);
    assert_eq!(lld_q1[15 * 256], 54);

    // 4. NaN FOV rejection, zero/negative binsize & min_fracexp safety, missing weights safety
    assert!(validate_fov(f64::NAN, 0.0).is_err());
    assert!(validate_fov(0.0, f64::INFINITY).is_err());
    let mut bcfg = BinDataConfig {
        time_binsize: 0.0,
        min_fracexp: -1.0,
        mask_weight: true,
        source_coords: Some((0.0, 0.0)),
        ..Default::default()
    };
    assert_eq!(bcfg.resolve_source_radec(83.63, 22.01), (0.0, 0.0));
    bcfg.source_coords = None;
    assert_eq!(bcfg.resolve_source_radec(83.63, 22.01), (83.63, 22.01));
    let mut ev1 = QuadEvents::new(0);
    ev1.time.push(100.0);
    ev1.cztseccnt.push(100.0);
    ev1.cztntick.push(0);
    ev1.pha.push(100);
    ev1.detid.push(0);
    ev1.pixid.push(0);
    ev1.detx.push(0);
    ev1.dety.push(0);
    ev1.veto.push(0);
    ev1.alpha.push(0);
    ev1.pi.push(100);
    ev1.energy.push(55.0);
    let (_s, lc, _w) = bindata_quad(
        &ev1,
        &BadpixTable::default(),
        &QuadLivetime::default(),
        None,
        &QuadGainCorCaldb::default(),
        true,
        &[0.0; 512],
        100.0,
        105.0,
        0.0,
        0.0,
        "NONE".into(),
        &bcfg,
    );
    assert!(lc.rate.iter().all(|v| v.is_finite()));

    let empty_rsp_caldb = QuadRspCaldb {
        n_ebins: 0,
        n_pibins: 0,
        emin: 1.0,
        emax: 301.0,
        pixresp_matrix: Vec::new(),
        resp_id: Vec::new(),
        eff_area: Vec::new(),
        eff_area_cor1: Vec::new(),
        eff_area_cor2: Vec::new(),
        lld: Vec::new(),
        uld: Vec::new(),
    };
    let empty_rsp = generate_quad_response(
        0,
        &empty_rsp_caldb,
        &BadpixTable::default(),
        0,
        &[],
        None,
        &[],
        Vec::new(),
        Vec::new(),
    );
    assert_eq!(empty_rsp.n_ebins, 0);

    // 5. eventsep drops 3+ event bursts from both singles & doubles; flickpix handles huge time gaps
    let mut ev_tri = QuadEvents::new(0);
    for (i, &t) in [1.0, 2.0, 2.000_010, 2.000_020, 3.0, 3.000_020, 1.0e11]
        .iter()
        .enumerate()
    {
        ev_tri.time.push(t);
        ev_tri.cztseccnt.push(t);
        ev_tri.cztntick.push(0);
        ev_tri.pha.push(100);
        ev_tri.detid.push(0);
        ev_tri.pixid.push(i as u8);
        ev_tri.detx.push(i as u8);
        ev_tri.dety.push(63);
        ev_tri.veto.push(0);
        ev_tri.alpha.push(0);
        ev_tri.pi.push(100);
        ev_tri.energy.push(55.0);
    }
    let (s_ev, d_ev) = eventsep_quad(&ev_tri, 30e-6);
    assert_eq!(s_ev.len(), 2, "3-event burst must be excluded from singles");
    assert_eq!(d_ev.len(), 2, "3-event burst must be excluded from doubles");
    let fp = flickpixclean_quad(
        &ev_tri,
        &vec![0u8; PIXELS_PER_QUAD],
        &vec![1.0; PIXELS_PER_QUAD],
        &NoiseCleanConfig::default(),
    );
    assert_eq!(fp.events.len(), ev_tri.len());
    assert!(pix_threshold_fix(100, 3500) >= 2);

    // 6. Undersized image arrays never panic & sky image WCS writes TX---TAN / TY---TAN
    let tiny = vec![vec![1.0f32; 4]; 4];
    let asp2 = QuadAspect {
        quad_id: 2,
        ..Default::default()
    };
    let img_b = balanced_cross_correlation_from_mask(&tiny, &tiny, 2, &asp2);
    let img_f = fft_cross_correlation(&tiny, &tiny, 1, &asp2);
    assert_eq!(img_b.width, 5);
    assert!(img_f.data.iter().all(|v| v.is_finite() && *v >= 0.0));
    let dir = tempdir().unwrap();
    let img_path = dir.path().join("wcs_test.img");
    write_sky_image_file(&img_path, "Q2", &CztiObsMeta::default(), &img_f).unwrap();
    let img_fits = FitsFile::open(&img_path).unwrap();
    let h = img_fits.hdu_by_name("Q2").unwrap().header();
    assert_eq!(h.get_str("CTYPE1B").map(str::trim), Some("TX---TAN"));
    assert_eq!(h.get_str("CTYPE2B").map(str::trim), Some("TY---TAN"));

    // 7. run_addspec (`cztaddspec`) spectrum + exposure-weighted RMF co-addition
    let meta = CztiObsMeta {
        tstart: 100.0,
        tstop: 200.0,
        ..Default::default()
    };
    let mk_spec = |exp: f64, c: f32| CztiSpectrum {
        quad_id: Some(0),
        channel: (0..512).collect(),
        counts: vec![c; 512],
        stat_err: vec![c.sqrt(); 512],
        sys_err: vec![0.02; 512],
        quality: vec![0; 512],
        grouping: vec![1; 512],
        exposure: exp,
        thetax_deg: 0.0,
        thetay_deg: 0.0,
        mask_weighted: true,
        badpix_threshold: 0,
        gti_type: GtiType::Quad,
        respfile: "r.rsp".into(),
        tstart: 100.0,
        tstop: 200.0,
    };
    let eb = EboundsTable::default();
    let mk_rsp = |val: f32| CztiResponse {
        quad_id: Some(0),
        n_ebins: 2,
        n_pibins: 512,
        energ_lo: vec![10.0, 20.0],
        energ_hi: vec![20.0, 30.0],
        matrix: {
            let mut m = vec![0.0f32; 2 * 512];
            m[10] = val;
            m[512 + 20] = val;
            m
        },
        ebounds_channel: eb.channel.clone(),
        ebounds_emin: eb.e_min.clone(),
        ebounds_emax: eb.e_max.clone(),
    };
    let p1 = dir.path().join("s1.pha");
    let p2 = dir.path().join("s2.pha");
    let r1 = dir.path().join("r1.rsp");
    let r2 = dir.path().join("r2.rsp");
    let po = dir.path().join("out.pha");
    let ro = dir.path().join("out.rsp");
    write_spectrum_file(&p1, &meta, &mk_spec(100.0, 10.0)).unwrap();
    write_spectrum_file(&p2, &meta, &mk_spec(300.0, 30.0)).unwrap();
    write_response_file(&r1, &meta, &mk_rsp(100.0)).unwrap();
    write_response_file(&r2, &meta, &mk_rsp(200.0)).unwrap();
    let (cs, cr) = astrosat_czti::run_addspec(&[p1, p2], &[r1, r2], &po, Some(&ro), true).unwrap();
    assert!((cs.exposure - 400.0).abs() < 1e-6);
    assert!((cs.counts[0] - 40.0).abs() < 1e-4);
    // Exposure-weighted response: (100*100 + 300*200) / 400 = 175.0
    assert!((cr.unwrap().matrix[10] - 175.0).abs() < 1e-3);

    // 8. Additional generalized-cleaning, livetime, and response bounds regressions:
    // 8a. flickpixclean temporal per-pixel sigma (steady bright pixel NOT flagged; transient spike FLAGGED; >=120ks uses 8-sigma)
    let mut ev_fp = QuadEvents::new(0);
    ev_fp.exposure = 5_000.0; // <20ks -> (5.0 sigma, 1 bin)
    for bin in 0..40usize {
        let tb = 1_000.0 + (bin as f64) * 100.0;
        // 10 steady background pixels (1 event each) + 1 steady bright Crab pixel (pix 0: 10 events EVERY bin)
        for p in 1..=10u8 {
            ev_fp.time.push(tb + 1.0 + (p as f64) * 0.5);
            ev_fp.cztseccnt.push(tb + 1.0);
            ev_fp.cztntick.push(0);
            ev_fp.pha.push(50);
            ev_fp.detid.push(0);
            ev_fp.pixid.push(p);
            ev_fp.detx.push(p);
            ev_fp.dety.push(63);
            ev_fp.veto.push(0);
            ev_fp.alpha.push(0);
            ev_fp.pi.push(40);
            ev_fp.energy.push(25.0);
        }
        for k in 0..10 {
            ev_fp.time.push(tb + 10.0 + (k as f64) * 5.0);
            ev_fp.cztseccnt.push(tb + 10.0);
            ev_fp.cztntick.push(0);
            ev_fp.pha.push(50);
            ev_fp.detid.push(0);
            ev_fp.pixid.push(0);
            ev_fp.detx.push(0);
            ev_fp.dety.push(63);
            ev_fp.veto.push(0);
            ev_fp.alpha.push(0);
            ev_fp.pi.push(40);
            ev_fp.energy.push(25.0);
        }
        // Flickering pixel (pix 42): 0 events in 39 bins, 20 events in bin 20 (>6 sigma temporal spike!)
        if bin == 20 {
            for k in 0..20 {
                ev_fp.time.push(tb + 60.0 + (k as f64) * 1.5);
                ev_fp.cztseccnt.push(tb + 60.0);
                ev_fp.cztntick.push(0);
                ev_fp.pha.push(50);
                ev_fp.detid.push(0);
                ev_fp.pixid.push(42);
                ev_fp.detx.push(10);
                ev_fp.dety.push(61);
                ev_fp.veto.push(0);
                ev_fp.alpha.push(0);
                ev_fp.pi.push(40);
                ev_fp.energy.push(25.0);
            }
        }
    }
    let bp_init = vec![pix_flag::GOOD; PIXELS_PER_QUAD];
    let pe_init = vec![1.0f64; PIXELS_PER_QUAD];
    let gti_fp = vec![(1_000.0, 5_000.0)];
    let fp_res = flickpixclean_quad_with_gti(
        &ev_fp,
        &bp_init,
        &pe_init,
        Some(&gti_fp),
        &NoiseCleanConfig::default(),
    );
    assert_eq!(
        fp_res.badpix_flags[0],
        pix_flag::GOOD,
        "steadily illuminated bright pixel must NOT be falsely flagged as flickering"
    );
    assert_eq!(
        fp_res.badpix_flags[42],
        pix_flag::FLICKERING,
        "temporally flickering pixel must be flagged as FLICKERING"
    );
    // For >=120 ks exposure, threshold rises to 8-sigma / 2 bins, so single-bin spike is NOT flagged
    let mut ev_fp_long = ev_fp.clone();
    ev_fp_long.exposure = 150_000.0;
    let fp_long = flickpixclean_quad_with_gti(
        &ev_fp_long,
        &bp_init,
        &pe_init,
        Some(&gti_fp),
        &NoiseCleanConfig::default(),
    );
    assert_eq!(
        fp_long.badpix_flags[42],
        pix_flag::GOOD,
        "single spike bin must not trigger >=120ks (8-sigma, 2-bin) threshold"
    );
    assert!(
        (NoiseCleanConfig::default().flicker_energy_thresh_kev - 50_000.0).abs() < 1e-3,
        "default flicker_energy_thresh_kev must match config/flickPixThreshold.txt (50000)"
    );
    // Verify gapped multi-orbit duty cycle uses numbin_100s mean denominator (preventing false
    // flickering flags on moderate Poisson fluctuations across orbital gaps)
    let mut ev_gap = QuadEvents::new(0);
    ev_gap.exposure = 4_000.0;
    let mut gti_gap = Vec::new();
    for orb in 0..4usize {
        let orb_start = 1_000.0 + (orb as f64) * 2_000.0;
        gti_gap.push((orb_start, orb_start + 1_000.0));
        for b in 0..10usize {
            let tb = orb_start + (b as f64) * 100.0;
            for p in 1..=10u8 {
                let mult = if p == 1 && b % 2 == 0 { 2 } else { 1 };
                for m in 0..mult {
                    ev_gap
                        .time
                        .push(tb + 1.0 + (p as f64) * 0.5 + (m as f64) * 0.01);
                    ev_gap.cztseccnt.push(tb + 1.0);
                    ev_gap.cztntick.push(0);
                    ev_gap.pha.push(50);
                    ev_gap.detid.push(0);
                    ev_gap.pixid.push(p);
                    ev_gap.detx.push(p);
                    ev_gap.dety.push(63);
                    ev_gap.veto.push(0);
                    ev_gap.alpha.push(0);
                    ev_gap.pi.push(40);
                    ev_gap.energy.push(25.0);
                }
            }
        }
    }
    let fp_gap = flickpixclean_quad_with_gti(
        &ev_gap,
        &bp_init,
        &pe_init,
        Some(&gti_gap),
        &NoiseCleanConfig::default(),
    );
    assert_eq!(
        fp_gap.badpix_flags[1],
        pix_flag::GOOD,
        "steady pixel with orbital gaps must not be flagged flickering by numbin_100s denominator"
    );

    // 8b. superbunchclean pairwise 3x3 neighborhood guard: adjacent mag==1 pairs (d=1.0) MUST count
    // on merged superbunches (`63 + 63 = 126 > super_bunch_size=100` within <= 30 us), while bunches
    // <= 100 or diffuse superbunches (allowable_hot <= 3.0) produce zero BTIs, and GTI livetime
    // masking zeroes bins outside GTI and scales overlap bins.
    let mut ev_sb = QuadEvents::new(0);
    // Create a dense 2x4 cluster of 8 single-count pixels (mag=1 each, adjacent d=1) inside 0.1s
    // after a merged superbunch at t=100.0s: allowable_hot = sum(cij)/8 >> 1.0 -> triggers BTI!
    for dx in 0..4u8 {
        for dy in 0..2u8 {
            let t = 100.01 + ((dx * 2 + dy) as f64) * 0.005;
            ev_sb.time.push(t);
            ev_sb.cztseccnt.push(t);
            ev_sb.cztntick.push(0);
            ev_sb.pha.push(50);
            ev_sb.detid.push(0);
            ev_sb.pixid.push(dx + dy * 16);
            ev_sb.detx.push(dx);
            ev_sb.dety.push(dy);
            ev_sb.veto.push(0);
            ev_sb.alpha.push(0);
        }
    }
    let mut b_sb = BunchTable::default();
    b_sb.time.push(100.0);
    b_sb.time_dfs.push(0);
    b_sb.time_dsl.push(0);
    b_sb.num_event.push(63);
    b_sb.detid1.push(0);
    b_sb.detid_fevt.push(0);
    b_sb.time.push(100.000010); // 10 us <= 30 us: merges with preceding 63 -> 126 > 100
    b_sb.time_dfs.push(0);
    b_sb.time_dsl.push(0);
    b_sb.num_event.push(63);
    b_sb.detid1.push(0);
    b_sb.detid_fevt.push(0);

    let lv_sb = QuadLivetime {
        quad_id: 0,
        time: (95..110).map(|s| s as f64 + 0.5).collect(),
        fracexp: vec![1.0; 15],
        binsize: 1.0,
    };
    let cfg_sb = NoiseCleanConfig {
        allowable_hot_thresh: 1.0,
        ..Default::default()
    };
    let sb_res = superbunchclean_quad(&ev_sb, &b_sb, &lv_sb, &cfg_sb);
    assert!(
        !sb_res.bti_intervals.is_empty(),
        "merged superbunch (>100) + adjacent mag==1 cluster must satisfy pairwise counter4>2 and generate BTI"
    );

    // 30-event bunch (<= 100) must produce zero BTIs even with concentrated events
    let mut b_small = BunchTable::default();
    b_small.time.push(100.0);
    b_small.time_dfs.push(0);
    b_small.time_dsl.push(0);
    b_small.num_event.push(30);
    b_small.detid1.push(0);
    b_small.detid_fevt.push(0);
    let sb_small = superbunchclean_quad(&ev_sb, &b_small, &lv_sb, &cfg_sb);
    assert!(
        sb_small.bti_intervals.is_empty(),
        "30-event bunch (<= 100) must produce zero BTIs"
    );

    // 126-event superbunch with diffuse (well-separated) events must yield allowable_hot <= 3.0 -> zero BTIs
    let mut ev_diff = QuadEvents::new(0);
    for (k, (px, py)) in [(0u8, 0u8), (60, 0), (0, 60), (60, 60)]
        .into_iter()
        .enumerate()
    {
        let t = 100.01 + (k as f64) * 0.01;
        ev_diff.time.push(t);
        ev_diff.cztseccnt.push(t);
        ev_diff.cztntick.push(0);
        ev_diff.pha.push(50);
        ev_diff.detid.push(0);
        ev_diff.pixid.push(0);
        ev_diff.detx.push(px);
        ev_diff.dety.push(py);
        ev_diff.veto.push(0);
        ev_diff.alpha.push(0);
    }
    let sb_diff = superbunchclean_quad(&ev_diff, &b_sb, &lv_sb, &NoiseCleanConfig::default());
    assert!(
        sb_diff.bti_intervals.is_empty(),
        "diffuse events after superbunch must yield allowable_hot <= 3.0 -> zero BTIs"
    );

    // GTI-aware livetime masking must zero outside-GTI bins and scale overlap bins accurately
    let sb_gti_res = astrosat_czti::superbunchclean_quad_with_gti(
        &ev_diff,
        &b_sb,
        &lv_sb,
        Some(&[(97.5, 102.0)]),
        &NoiseCleanConfig::default(),
    );
    assert!(sb_gti_res.bti_intervals.is_empty());
    // idx 0 (95..96) and idx 1 (96..97) outside GTI -> 0.0; idx 2 (97..98) 0.5 overlap -> 0.5;
    // idx 3..6 (98..102) inside GTI -> 1.0; idx 7+ (102..110) outside -> 0.0
    assert_eq!(sb_gti_res.livetime.fracexp[0], 0.0);
    assert!((sb_gti_res.livetime.fracexp[2] - 0.5).abs() < 1e-12);
    assert!((sb_gti_res.livetime.fracexp[3] - 1.0).abs() < 1e-12);
    assert_eq!(sb_gti_res.livetime.fracexp[8], 0.0);

    // 8c. bindata non-dyadic frac_binsize remainder wrap-around (`0.1 + 3e-8` with `time_binsize=1.0`)
    let mut ev_bd = QuadEvents::new(0);
    ev_bd.tstart = 200_000_000.0;
    ev_bd.tstop = 200_000_002.0;
    ev_bd.exposure = 1.0;
    for k in 0..10 {
        let t = 200_000_000.05 + (k as f64) * 0.1;
        ev_bd.time.push(t);
        ev_bd.cztseccnt.push(t);
        ev_bd.cztntick.push(0);
        ev_bd.pha.push(100);
        ev_bd.detid.push(0);
        ev_bd.pixid.push(0);
        ev_bd.detx.push(0);
        ev_bd.dety.push(63);
        ev_bd.veto.push(0);
        ev_bd.alpha.push(0);
        ev_bd.pi.push(100);
        ev_bd.energy.push(55.0);
    }
    let lv_nd = QuadLivetime {
        quad_id: 0,
        // 0.1 s bins with MET f64 ULP perturbation (~3e-8 s) where `1.0 % frac_binsize ≈ 0.0999997`
        time: (0..25)
            .map(|k| 200_000_000.05 + (k as f64) * (0.1 + 3e-8))
            .collect(),
        fracexp: vec![0.05; 25], // 50% livetime in each 0.1s bin -> 0.5 per 1.0s bin
        binsize: 0.1,
    };
    let bd_cfg = BinDataConfig {
        mask_weight: false,
        time_binsize: 1.0,
        ..Default::default()
    };
    let (_sp_nd, lc_nd, _) = bindata_quad(
        &ev_bd,
        &BadpixTable::default(),
        &lv_nd,
        None,
        &QuadGainCorCaldb::default(),
        false,
        &[0.0; PI_CHANNELS],
        200_000_000.0,
        200_000_002.0,
        0.0,
        0.0,
        "NONE".into(),
        &bd_cfg,
    );
    assert!(
        !lc_nd.fracexp.is_empty() && (lc_nd.fracexp[0] - 0.5).abs() < 0.05,
        "non-dyadic livetime wrap-around must apply FRACEXP ~0.5 (not fall back to 1.0), got {:?}",
        lc_nd.fracexp
    );

    // 8d. read_response_file rejects corrupt huge DETCHANS cleanly without OOM/panic
    let bad_rsp_path = dir.path().join("bad_detchans.rsp");
    let mut bad_rsp_hdu = astrosat_fits::BinTableBuilder::new("MATRIX")
        .add_f32("ENERG_LO", Some("keV"), vec![10.0, 20.0])
        .add_f32("ENERG_HI", Some("keV"), vec![20.0, 30.0])
        .build()
        .unwrap();
    bad_rsp_hdu
        .header
        .set_i64("DETCHANS", 500_000_000, "corrupt huge channel count");
    let mut bad_hdus = [astrosat_fits::Hdu::empty_primary(), bad_rsp_hdu];
    astrosat_fits::write_fits(&bad_rsp_path, &mut bad_hdus, true).unwrap();
    assert!(
        read_response_file(&bad_rsp_path).is_err(),
        "read_response_file must reject huge DETCHANS cleanly with Err"
    );
}

fn assert_fitsverify_clean(path: &Path) {
    let Some(fitsverify) = fitsverify_bin().filter(|p| p.exists()) else {
        return;
    };
    let out = std::process::Command::new(&fitsverify)
        .arg(path)
        .output()
        .expect("failed to invoke fitsverify");
    let stdout = String::from_utf8_lossy(&out.stdout);
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        out.status.success() && stdout.contains("0 warning(s) and 0 error(s)"),
        "fitsverify reported warnings/errors on {}:\nSTDOUT:\n{stdout}\nSTDERR:\n{stderr}",
        path.display()
    );
}

fn build_synthetic_clean_caldb(caldb_dir: &Path) {
    use astrosat_fits::{write_fits, BinTableBuilder, Hdu};

    std::fs::create_dir_all(caldb_dir).unwrap();
    let bp_path = caldb_dir.join("badpix.fits");
    write_badpix_file(&bp_path, &CztiObsMeta::default(), &BadpixTable::default()).unwrap();

    let gc_path = caldb_dir.join("gaincor.fits");
    let mut gc_hdus = vec![Hdu::empty_primary()];
    for q in 0..4 {
        let h = BinTableBuilder::new(format!("Q{q}"))
            .add_f32("GAINCORPAR", None, vec![1.0f32; PIXELS_PER_QUAD])
            .add_i32("GAINCORFLAG", None, vec![0i32; PIXELS_PER_QUAD])
            .build()
            .unwrap();
        gc_hdus.push(h);
    }
    write_fits(&gc_path, &mut gc_hdus, true).unwrap();

    let lld_path = caldb_dir.join("lld.fits");
    let mut lld_hdus = vec![Hdu::empty_primary()];
    for q in 0..4 {
        let h = BinTableBuilder::new(format!("Q{q}"))
            .add_i16("LLD", None, vec![0i16; PIXELS_PER_QUAD])
            .build()
            .unwrap();
        lld_hdus.push(h);
    }
    write_fits(&lld_path, &mut lld_hdus, true).unwrap();

    let uld_path = caldb_dir.join("uld.fits");
    let mut uld_hdus = vec![Hdu::empty_primary()];
    for q in 0..4 {
        let h = BinTableBuilder::new(format!("Q{q}"))
            .add_i16("ULD", None, vec![511i16; PIXELS_PER_QUAD])
            .build()
            .unwrap();
        uld_hdus.push(h);
    }
    write_fits(&uld_path, &mut uld_hdus, true).unwrap();

    let mut rows: Vec<(String, String, String)> = Vec::new();
    let ebounds_path = caldb_dir.join("ebounds.fits");
    let eb_tbl = EboundsTable::default();
    let eb_hdu = BinTableBuilder::new("EBOUNDS")
        .add_i16("CHANNEL", None, eb_tbl.channel)
        .add_f32("E_MIN", Some("keV"), eb_tbl.e_min)
        .add_f32("E_MAX", Some("keV"), eb_tbl.e_max)
        .build()
        .unwrap();
    let mut eb_hdus = [Hdu::empty_primary(), eb_hdu];
    write_fits(&ebounds_path, &mut eb_hdus, true).unwrap();
    rows.push(("NONE".into(), "EBOUNDS".into(), "ebounds.fits".into()));

    let teldef_path = caldb_dir.join("teldef.fits");
    let mut td_pri = Hdu::empty_primary();
    td_pri.header.set_f64("ALIGNM11", 1.0, "");
    td_pri.header.set_f64("ALIGNM22", 1.0, "");
    td_pri.header.set_f64("ALIGNM33", 1.0, "");
    write_fits(&teldef_path, &mut [td_pri], true).unwrap();

    rows.push(("QUADRANT0".into(), "BADPIX".into(), "badpix.fits".into()));
    for q in 0..4 {
        let det = format!("QUADRANT{q}");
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
    let mut cif_hdus = [Hdu::empty_primary(), cif_hdu];
    write_fits(caldb_dir.join("caldb.indx"), &mut cif_hdus, true).unwrap();
}

#[test]
fn mkf_thresholds_transients_preset_matches_legacy_spec() {
    let legacy_transients_txt = "\
TIME       1  -  -
ELV        1  -  -
ANG_OFFSET 1  -  -
Q1_MODEID  1  0  0
Q1_VetoCounter 1 - -
Q2_MODEID  1  0  0
Q2_VetoCounter 1 - -
Q3_MODEID  1  0  0
Q3_VetoCounter 1 - -
Q4_MODEID  1  0  0
Q4_VetoCounter 1 - -
";
    let parsed = parse_mkf_threshold_text(legacy_transients_txt);
    let preset = MkfThresholds::transients();
    let fn_preset = transient_mkf_thresholds();
    let cfg = GtiGenConfig::transients();

    assert_eq!(preset.len(), 4);
    assert_eq!(fn_preset.len(), 4);
    assert_eq!(cfg.thresholds.len(), 4);
    for (a, b) in parsed.iter().zip(preset.iter()) {
        assert_eq!(a.column, b.column);
        assert_eq!(a.enabled, b.enabled);
        assert_eq!(a.min, b.min);
        assert_eq!(a.max, b.max);
    }
    assert_eq!(MkfThresholds::standard().len(), 10);
}

#[test]
fn ncompat_and_legacy_q0_q3_keywords_preserved_across_stages() {
    let dir = tempdir().unwrap();
    let in_evt = dir.path().join("in_bc.evt");
    let ds_evt = dir.path().join("ds.evt");
    let cl_evt = dir.path().join("cl.evt");

    let mut quads = [
        QuadEvents::new(0),
        QuadEvents::new(1),
        QuadEvents::new(2),
        QuadEvents::new(3),
    ];
    for (q, ev) in quads.iter_mut().enumerate() {
        ev.tstart = 200_000_000.0;
        ev.tstop = 200_000_050.0;
        ev.exposure = 50.0;
        ev.time.push(200_000_010.0);
        ev.cztseccnt.push(10.0);
        ev.cztntick.push(0);
        ev.pha.push(100);
        ev.detid.push(0);
        ev.pixid.push(q as u8);
        let (dx, dy) = detid_pixid_to_detxy(q as u8, 0, q as u8);
        ev.detx.push(dx);
        ev.dety.push(dy);
        ev.veto.push(0);
        ev.alpha.push(0);
        ev.pi.push(40);
        ev.energy.push(25.0);
    }
    let gtis = CztiGtiOutput {
        common: vec![(200_000_000.0, 200_000_050.0)],
        quad: [
            vec![(200_000_000.0, 200_000_050.0)],
            vec![(200_000_000.0, 200_000_050.0)],
            vec![(200_000_000.0, 200_000_050.0)],
            vec![(200_000_000.0, 200_000_050.0)],
        ],
    };
    let meta = CztiObsMeta {
        obs_id: Some("TEST_OBS_001".into()),
        object: Some("CRAB_TEST".into()),
        ra_pnt: Some(83.633),
        dec_pnt: Some(22.014),
        obs_mode: Some("POINTING".into()),
        tstart: 200_000_000.0,
        tstop: 200_000_050.0,
        date_obs: Some("2016-05-03T18:13:20.000".into()),
        date_end: Some("2016-05-03T18:14:10.000".into()),
        ncompat: Some(1),
        ..Default::default()
    };

    write_l2_event_file(
        &in_evt,
        &meta,
        &quads,
        &VetoSpectrumTable::default(),
        &SsmDataTable::default(),
        &TempTable::default(),
        &gtis,
        &EventFileWriteOpts {
            gti_type: Some(GtiType::Quad),
            pixel_exposure: Some([
                vec![1.0; PIXELS_PER_QUAD],
                vec![1.0; PIXELS_PER_QUAD],
                vec![1.0; PIXELS_PER_QUAD],
                vec![1.0; PIXELS_PER_QUAD],
            ]),
            ..Default::default()
        },
    )
    .unwrap();
    assert_fitsverify_clean(&in_evt);

    // Verify all 13 legacy keywords + NCOMPAT on Primary and Q0..Q3
    let fits = FitsFile::open(&in_evt).unwrap();
    let required_keys = [
        "OBJECT", "OBS_ID", "RA_PNT", "DEC_PNT", "OBS_MODE", "DATE-OBS", "TIME-OBS", "DATE-END",
        "TIME-END", "TIMEDEL", "TELAPSE", "DATE", "FILENAME", "NCOMPAT",
    ];
    for hdu_idx in 0..=4 {
        let hdr = fits.hdu(hdu_idx).unwrap().header();
        for key in required_keys {
            assert!(
                hdr.get(key).is_some(),
                "HDU {hdu_idx} missing legacy keyword {key}"
            );
        }
    }
    assert_eq!(
        fits.hdu_by_name("EXPOSURE")
            .unwrap()
            .header()
            .get_i64("NCOMPAT"),
        Some(1)
    );

    // Run standalone datasel & evtclean and verify NCOMPAT=1 is preserved automatically
    let gti_path = dir.path().join("test.gti");
    write_gti_file(&gti_path, &meta, &gtis).unwrap();
    astrosat_czti::run_datasel(&in_evt, &gti_path, GtiType::Quad, &ds_evt).unwrap();
    astrosat_czti::run_evtclean(&ds_evt, &cl_evt, &EvtCleanConfig::default()).unwrap();

    let (read_meta, _, _, _, _) = read_l2_event_file(&cl_evt).unwrap();
    assert_eq!(read_meta.ncompat, Some(1));
    assert_eq!(read_meta.obs_mode.as_deref(), Some("POINTING"));
    assert_eq!(read_meta.time_obs.as_deref(), Some("18:13:20.000"));
    assert!(read_meta.timedel.is_some());
    assert_fitsverify_clean(&cl_evt);
}

#[test]
fn run_flagbadpix_merges_worst_flags_across_files() {
    let dir = tempdir().unwrap();
    let bp1_path = dir.path().join("bp1.fits");
    let bp2_path = dir.path().join("bp2.fits");
    let out_path = dir.path().join("merged_badpix.fits");

    let mut t1 = BadpixTable::default();
    t1.flags[0][10] = pix_flag::SPEC_BAD;
    t1.flags[2][20] = pix_flag::DEAD;

    let mut t2 = BadpixTable::default();
    t2.flags[0][10] = pix_flag::NOISY; // worse than SPEC_BAD
    t2.flags[1][30] = pix_flag::FLICKERING;
    t2.flags[2][20] = pix_flag::FLICKERING; // DEAD > FLICKERING, so DEAD must win

    let meta = CztiObsMeta {
        obs_id: Some("BP_TEST".into()),
        ..Default::default()
    };
    write_badpix_file(&bp1_path, &meta, &t1).unwrap();
    write_badpix_file(&bp2_path, &meta, &t2).unwrap();

    let merged = astrosat_czti::run_flagbadpix(&[bp1_path, bp2_path], &out_path).unwrap();
    assert_eq!(merged.flags[0][10], pix_flag::NOISY);
    assert_eq!(merged.flags[1][30], pix_flag::FLICKERING);
    assert_eq!(merged.flags[2][20], pix_flag::DEAD);

    let reread = read_badpix_fits(&out_path).unwrap();
    assert_eq!(reread.flags[0][10], pix_flag::NOISY);
    assert_eq!(reread.flags[1][30], pix_flag::FLICKERING);
    assert_eq!(reread.flags[2][20], pix_flag::DEAD);
}

#[test]
fn pixclean_double_evt_and_generalized_clean_ordering_noisypix_before_datasel() {
    let dir = tempdir().unwrap();
    let caldb_dir = dir.path().join("caldb");
    build_synthetic_clean_caldb(&caldb_dir);

    let in_evt = dir.path().join("in_bc.evt");
    let in_lv = dir.path().join("in_bc_livetime.fits");

    // 1. Test run_pixclean with write_double_evt = true preserves NCOMPAT and writes .double.evt
    let mut quads_dbl = [
        QuadEvents::new(0),
        QuadEvents::new(1),
        QuadEvents::new(2),
        QuadEvents::new(3),
    ];
    for ev in &mut quads_dbl {
        ev.tstart = 100.0;
        ev.tstop = 110.0;
        ev.exposure = 10.0;
    }
    // Q0: 100 single events on distinct pixels + 1 double pair (dt = 10 us <= 25 us)
    for k in 0..100u16 {
        let t = 100.5 + (k as f64) * 0.05;
        let det = (k / 16) as u8;
        let pix = (k % 256) as u8;
        let (dx, dy) = detid_pixid_to_detxy(0, det, pix);
        quads_dbl[0].time.push(t);
        quads_dbl[0].cztseccnt.push(t);
        quads_dbl[0].cztntick.push(0);
        quads_dbl[0].pha.push(100);
        quads_dbl[0].detid.push(det);
        quads_dbl[0].pixid.push(pix);
        quads_dbl[0].detx.push(dx);
        quads_dbl[0].dety.push(dy);
        quads_dbl[0].veto.push(0);
        quads_dbl[0].alpha.push(0);
    }
    for (idx, dt) in [(200u16, 0.0), (201u16, 10e-6)] {
        let t = 108.0 + dt;
        let (dx, dy) = detid_pixid_to_detxy(0, 1, idx as u8);
        quads_dbl[0].time.push(t);
        quads_dbl[0].cztseccnt.push(t);
        quads_dbl[0].cztntick.push(0);
        quads_dbl[0].pha.push(100);
        quads_dbl[0].detid.push(1);
        quads_dbl[0].pixid.push(idx as u8);
        quads_dbl[0].detx.push(dx);
        quads_dbl[0].dety.push(dy);
        quads_dbl[0].veto.push(0);
        quads_dbl[0].alpha.push(0);
    }

    let gtis = CztiGtiOutput {
        common: vec![(100.0, 110.0)],
        quad: [
            vec![(100.0, 110.0)],
            vec![(100.0, 110.0)],
            vec![(100.0, 110.0)],
            vec![(100.0, 110.0)],
        ],
    };
    let meta = CztiObsMeta {
        obs_id: Some("DBL_TEST".into()),
        tstart: 100.0,
        tstop: 110.0,
        ncompat: Some(0),
        ..Default::default()
    };
    write_l2_event_file(
        &in_evt,
        &meta,
        &quads_dbl,
        &VetoSpectrumTable::default(),
        &SsmDataTable::default(),
        &TempTable::default(),
        &gtis,
        &EventFileWriteOpts::default(),
    )
    .unwrap();
    let lvs = [0, 1, 2, 3].map(|q| QuadLivetime {
        quad_id: q,
        binsize: 1.0,
        time: (100..110).map(|s| s as f64 + 0.5).collect(),
        fracexp: vec![1.0; 10],
    });
    write_livetime_file(&in_lv, &meta, &lvs).unwrap();

    let pc_out_evt = dir.path().join("pc_clean.evt");
    let pc_out_lv = dir.path().join("pc_lv.fits");
    let pc_out_bp = dir.path().join("pc_bp.fits");
    let pc_cfg = PixCleanConfig {
        write_double_evt: true,
        ..Default::default()
    };
    astrosat_czti::run_pixclean(
        &in_evt,
        &in_lv,
        &caldb_dir,
        &pc_out_evt,
        &pc_out_lv,
        &pc_out_bp,
        GtiType::Quad,
        &pc_cfg,
    )
    .unwrap();
    let dbl_out = pc_out_evt.with_extension("double.evt");
    assert!(
        dbl_out.exists(),
        "run_pixclean must write double event file"
    );
    let (dbl_meta, dbl_q, _, _, _) = read_l2_event_file(&dbl_out).unwrap();
    assert_eq!(dbl_meta.ncompat, Some(0));
    assert_eq!(dbl_q[0].len(), 2);

    // 2. Test Generalized clean ordering (`noisypixclean` BEFORE `datasel`):
    // Pixel 5 has 6 normal events INSIDE GTI [200, 260] AND 2000 burst events OUTSIDE GTI [100, 110].
    // 100 other pixels (10..110) have 6 normal events INSIDE GTI [200, 260] (1 per 10s bin).
    // (Need > 26 active pixels so a single outlier can exceed 5 sigma by Samuelson's inequality.)
    // When `noisypixclean` runs BEFORE `datasel`, pixel 5 is flagged NOISY (2006 counts vs 6) and
    // ALL its events (including inside GTI) are removed. If `datasel` ran first, pixel 5 would survive!
    let mut ev_ord = QuadEvents::new(0);
    ev_ord.tstart = 100.0;
    ev_ord.tstop = 260.0;
    ev_ord.exposure = 60.0;
    // 2000 events for pixel 5 outside GTI (t = 100..110)
    for k in 0..2000 {
        let t = 100.0 + (k as f64) * 0.004;
        let (dx, dy) = detid_pixid_to_detxy(0, 0, 5);
        ev_ord.time.push(t);
        ev_ord.cztseccnt.push(t);
        ev_ord.cztntick.push(0);
        ev_ord.pha.push(100);
        ev_ord.detid.push(0);
        ev_ord.pixid.push(5);
        ev_ord.detx.push(dx);
        ev_ord.dety.push(dy);
        ev_ord.veto.push(0);
        ev_ord.alpha.push(0);
    }
    // 6 events inside GTI (t = 200..260, spaced 10s apart) for pixel 5 and pixels 10..110
    for k in 0..6 {
        for p in std::iter::once(5u8).chain(10..110u8) {
            let t = 200.5 + (k as f64) * 10.0 + (p as f64) * 0.001;
            let (dx, dy) = detid_pixid_to_detxy(0, 0, p);
            ev_ord.time.push(t);
            ev_ord.cztseccnt.push(t);
            ev_ord.cztntick.push(0);
            ev_ord.pha.push(100);
            ev_ord.detid.push(0);
            ev_ord.pixid.push(p);
            ev_ord.detx.push(dx);
            ev_ord.dety.push(dy);
            ev_ord.veto.push(0);
            ev_ord.alpha.push(0);
        }
    }

    let bp_caldb = vec![pix_flag::GOOD; PIXELS_PER_QUAD];
    let lld_zero = vec![0i16; PIXELS_PER_QUAD];
    let pexp_ones = vec![1.0f64; PIXELS_PER_QUAD];
    let gti_ord = [(200.0, 260.0)];
    let gc_res = generalized_clean_quad(
        &ev_ord,
        &BunchTable::new(0),
        &QuadLivetime::default(),
        Some(&gti_ord),
        &bp_caldb,
        &lld_zero,
        &pexp_ones,
        &NoiseCleanConfig::default(),
    );
    assert_eq!(
        gc_res.badpix_flags[5],
        pix_flag::NOISY,
        "noisypixclean must run BEFORE datasel so out-of-GTI noisy pixel 5 is flagged NOISY"
    );
    assert!(
        !gc_res.single_events.is_empty(),
        "expected surviving events in single_events, got 0 (badpix[10..15]={:?})",
        &gc_res.badpix_flags[10..15]
    );
    assert!(
        !gc_res.single_events.pixid.contains(&5),
        "events from pixel 5 inside GTI must be removed when noisypixclean precedes datasel"
    );

    // Also verify `run_clean_stage` with `EventSelectionAlgo::Generalized` produces the same ordering
    let ord_in = dir.path().join("ord_in.evt");
    let ord_out = dir.path().join("ord_out.evt");
    let ord_bp = dir.path().join("ord_bp.fits");
    let ord_gtis = CztiGtiOutput {
        common: gti_ord.to_vec(),
        quad: [gti_ord.to_vec(), vec![], vec![], vec![]],
    };
    let ord_meta = CztiObsMeta {
        tstart: 100.0,
        tstop: 260.0,
        ..Default::default()
    };
    write_l2_event_file(
        &ord_in,
        &ord_meta,
        &[
            ev_ord,
            QuadEvents::new(1),
            QuadEvents::new(2),
            QuadEvents::new(3),
        ],
        &VetoSpectrumTable::default(),
        &SsmDataTable::default(),
        &TempTable::default(),
        &ord_gtis,
        &EventFileWriteOpts::default(),
    )
    .unwrap();

    let cs_cfg = astrosat_czti::CleanStageConfig {
        algo: EventSelectionAlgo::Generalized,
        gti_type: GtiType::Quad,
        out_badpix: Some(ord_bp.clone()),
        ..Default::default()
    };
    let cs_sum = astrosat_czti::run_clean_stage(&ord_in, &caldb_dir, &ord_out, &cs_cfg).unwrap();
    assert!(cs_sum.quad_events[0] > 0);
    let ord_bp_tbl = read_badpix_fits(&ord_bp).unwrap();
    assert_eq!(ord_bp_tbl.flags[0][5], pix_flag::NOISY);
}

#[test]
fn l2_only_config_validation_and_prefix_discovery() {
    let dir = tempdir().unwrap();
    let m0_dir = dir.path().join("modeM0");
    std::fs::create_dir_all(&m0_dir).unwrap();
    let bc_path = m0_dir.join("AS1TEST_level2_bc.evt");
    let cl_path = m0_dir.join("AS1TEST_level2_quad_clean.evt");

    let empty_q = [
        QuadEvents::new(0),
        QuadEvents::new(1),
        QuadEvents::new(2),
        QuadEvents::new(3),
    ];
    let meta = CztiObsMeta::default();
    let gtis = CztiGtiOutput::default();
    write_l2_event_file(
        &bc_path,
        &meta,
        &empty_q,
        &VetoSpectrumTable::default(),
        &SsmDataTable::default(),
        &TempTable::default(),
        &gtis,
        &EventFileWriteOpts::default(),
    )
    .unwrap();
    write_l2_event_file(
        &cl_path,
        &meta,
        &empty_q,
        &VetoSpectrumTable::default(),
        &SsmDataTable::default(),
        &TempTable::default(),
        &gtis,
        &EventFileWriteOpts::default(),
    )
    .unwrap();

    assert_eq!(
        discover_l2_prefix_in_dir(dir.path(), 2, GtiType::Quad).as_deref(),
        Some("AS1TEST_level2")
    );
    assert_eq!(
        discover_l2_prefix_in_dir(dir.path(), 3, GtiType::Quad).as_deref(),
        Some("AS1TEST_level2")
    );

    // entry_stage == 1 MUST reject empty l1_m0_file with CztiError::MissingFile
    let bad_s1 = CztiPipelineConfig {
        entry_stage: 1,
        exit_stage: 3,
        ..Default::default()
    };
    assert!(matches!(
        run_pipeline(&bad_s1),
        Err(astrosat_czti::CztiError::MissingFile(_))
    ));

    // new_l2 leaves l1_m0_file / tct_file empty and sets entry_stage cleanly
    let l2_cfg = CztiPipelineConfig::new_l2(
        3,
        Some(dir.path().to_path_buf()),
        dir.path().join("test.mkf"),
        dir.path().join("caldb"),
        dir.path().join("out"),
    );
    assert_eq!(l2_cfg.entry_stage, 3);
    assert!(l2_cfg.l1_m0_file.as_os_str().is_empty());
    assert!(l2_cfg.tct_file.as_os_str().is_empty());
}

#[test]
fn collimator_zero_weight_cutoff_warning_beyond_4_89_deg() {
    assert!((COLLIMATOR_CUTOFF_DEG - 4.89).abs() < 1e-12);
    // Inside active coded-mask region (4.0 deg) with non-zero open_frac -> no warning
    assert!(check_collimator_zero_weight_cutoff(0, 4.0, 0.0, &[0.5; 16], None, true).is_none());

    // Disabled mask_weight + gen_resp -> no warning
    assert!(check_collimator_zero_weight_cutoff(0, 5.2, 0.0, &[0.0; 16], None, false).is_none());

    // Beyond 4.89 deg and within 5.8 deg FOV -> emits geometric collimator cutoff warning
    let w = check_collimator_zero_weight_cutoff(1, 5.2, 0.0, &[0.5; 16], None, true)
        .expect("5.2 deg must trigger collimator zero-weight cutoff warning");
    assert!(w.contains("Q1") && w.contains("4.89"));
    assert!(w.contains("collimator zero-weight cutoff"));

    // All-zero open_frac within FOV -> emits geometric collimator cutoff warning even at boundary
    let w_zero = check_collimator_zero_weight_cutoff(2, 4.75, 0.0, &[0.0; 16], None, true)
        .expect("all-zero open_frac must trigger warning");
    assert!(w_zero.contains("Q2") && w_zero.contains("collimator zero-weight cutoff"));

    // On-axis (0.0, 0.0) with non-zero open_frac but all-zero renorm weights (sparse/dead pixels)
    // must NOT blame >4.89 deg collimator zero-weight cutoff!
    let zero_mw = RenormalizedMaskWeights {
        open_frac: vec![0.5; PIXELS_PER_QUAD],
        raw_weights: vec![0.0; PIXELS_PER_QUAD],
        weights_512: vec![0.0; PIXELS_PER_QUAD * PI_CHANNELS],
    };
    let w_on_axis =
        check_collimator_zero_weight_cutoff(0, 0.0, 0.0, &[0.5; 16], Some(&zero_mw), true)
            .expect("all-zero mask weights on-axis must still emit a diagnostic warning");
    assert!(w_on_axis.contains("Q0"));
    assert!(w_on_axis.contains("insufficient active detector pixels"));
    assert!(
        !w_on_axis.contains("4.89") && !w_on_axis.contains("collimator zero-weight cutoff"),
        "on-axis zero-weight warning must not blame collimator >4.89 deg cutoff: {w_on_axis}"
    );
}

#[test]
fn run_pipeline_entry_stage3_disjoint_mkf_out_of_fov_returns_err() {
    use astrosat_fits::{write_fits, BinTableBuilder, Hdu};

    let dir = tempdir().unwrap();
    let caldb_dir = dir.path().join("caldb");
    build_synthetic_clean_caldb(&caldb_dir);

    let l2_dir = dir.path().join("l2");
    std::fs::create_dir_all(&l2_dir).unwrap();
    let clean_evt = l2_dir.join("AS1SYNTH_level2_quad_clean.evt");

    let mut quads = [
        QuadEvents::new(0),
        QuadEvents::new(1),
        QuadEvents::new(2),
        QuadEvents::new(3),
    ];
    for (q, ev) in quads.iter_mut().enumerate() {
        ev.tstart = 200_000_000.0;
        ev.tstop = 200_000_050.0;
        ev.exposure = 50.0;
        ev.time.push(200_000_010.0);
        ev.cztseccnt.push(10.0);
        ev.cztntick.push(0);
        ev.pha.push(100);
        ev.detid.push(0);
        ev.pixid.push(q as u8);
        let (dx, dy) = detid_pixid_to_detxy(q as u8, 0, q as u8);
        ev.detx.push(dx);
        ev.dety.push(dy);
        ev.veto.push(0);
        ev.alpha.push(0);
        ev.pi.push(40);
        ev.energy.push(25.0);
    }
    let gtis = CztiGtiOutput {
        common: vec![(200_000_000.0, 200_000_050.0)],
        quad: [
            vec![(200_000_000.0, 200_000_050.0)],
            vec![(200_000_000.0, 200_000_050.0)],
            vec![(200_000_000.0, 200_000_050.0)],
            vec![(200_000_000.0, 200_000_050.0)],
        ],
    };
    let meta = CztiObsMeta {
        obs_id: Some("DISJOINT_FOV_TEST".into()),
        ra_pnt: Some(83.633),
        dec_pnt: Some(22.014),
        tstart: 200_000_000.0,
        tstop: 200_000_050.0,
        ..Default::default()
    };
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

    // 1. Disjoint MKF timestamps (t = 1..3 s vs GTI 2e8 s) with 10 deg off-axis target
    let disjoint_mkf = dir.path().join("disjoint.mkf");
    let mkf_hdu = BinTableBuilder::new("MKF")
        .add_f64("TIME", Some("s"), vec![1.0, 2.0, 3.0])
        .add_f64("Roll_RA", Some("deg"), vec![83.633; 3])
        .add_f64("Roll_DEC", Some("deg"), vec![22.014; 3])
        .add_f64("ROLL_ROT", Some("deg"), vec![0.0; 3])
        .header_f64("RA_PNT", 83.633, "")
        .header_f64("DEC_PNT", 22.014, "")
        .build()
        .unwrap();
    write_fits(&disjoint_mkf, &mut [Hdu::empty_primary(), mkf_hdu], true).unwrap();

    let out_disjoint = dir.path().join("out_disjoint");
    let mut cfg = CztiPipelineConfig::new_l2(
        3,
        Some(l2_dir.clone()),
        &disjoint_mkf,
        &caldb_dir,
        &out_disjoint,
    );
    cfg.bindata.source_coords = Some((83.633, 12.014)); // ~10 deg off-axis (> 5.8 deg)
    cfg.bindata.mask_weight = true;
    cfg.bindata.gen_resp = false;

    let res = run_pipeline(&cfg);
    assert!(
        matches!(res, Err(astrosat_czti::CztiError::OutOfFov { .. })),
        "entry_stage=3 with disjoint MKF/GTI and out-of-FOV target must return Err(OutOfFov), got {res:?}"
    );

    // 2. Empty MKF (0 attitude rows) with out-of-FOV target relative to RA_PNT/DEC_PNT
    let empty_mkf = dir.path().join("empty.mkf");
    let empty_mkf_hdu = BinTableBuilder::new("MKF")
        .add_f64("TIME", Some("s"), vec![])
        .add_f64("Roll_RA", Some("deg"), vec![])
        .add_f64("Roll_DEC", Some("deg"), vec![])
        .add_f64("ROLL_ROT", Some("deg"), vec![])
        .header_f64("RA_PNT", 83.633, "")
        .header_f64("DEC_PNT", 22.014, "")
        .build()
        .unwrap();
    write_fits(&empty_mkf, &mut [Hdu::empty_primary(), empty_mkf_hdu], true).unwrap();

    let out_empty = dir.path().join("out_empty");
    let mut cfg_empty =
        CztiPipelineConfig::new_l2(3, Some(l2_dir), &empty_mkf, &caldb_dir, &out_empty);
    cfg_empty.bindata.source_coords = Some((83.633, 12.014));
    cfg_empty.bindata.mask_weight = true;
    cfg_empty.bindata.gen_resp = false;

    let res_empty = run_pipeline(&cfg_empty);
    assert!(
        matches!(res_empty, Err(astrosat_czti::CztiError::OutOfFov { .. })),
        "entry_stage=3 with empty MKF and out-of-FOV target must return Err(OutOfFov), got {res_empty:?}"
    );
}

#[test]
fn entry_stage2_generalized_upgrades_ncompat_zero_to_one_and_l2_fallbacks() {
    use astrosat_fits::{write_fits, BinTableBuilder, Hdu};

    let dir = tempdir().unwrap();
    let caldb_dir = dir.path().join("caldb");
    build_synthetic_clean_caldb(&caldb_dir);

    // Use `cztM0_level2` naming with `{prefix}_bunch.fits` (no `_bc_bunch.fits`)
    // and `{prefix_without_M0}_quad_clean.evt` fallback!
    let l2_dir = dir.path().join("l2_m0_style");
    let m0_dir = l2_dir.join("modeM0");
    std::fs::create_dir_all(&m0_dir).unwrap();
    let bc_evt = m0_dir.join("AS1TESTcztM0_level2_bc.evt");
    let bunch_file = m0_dir.join("AS1TESTcztM0_level2_bunch.fits");
    let clean_no_m0 = m0_dir.join("AS1TESTczt_level2_quad_clean.evt");

    let mut quads = [
        QuadEvents::new(0),
        QuadEvents::new(1),
        QuadEvents::new(2),
        QuadEvents::new(3),
    ];
    for (q, ev) in quads.iter_mut().enumerate() {
        ev.tstart = 100.0;
        ev.tstop = 110.0;
        ev.exposure = 10.0;
        for k in 0..30u8 {
            let t = 101.0 + (k as f64) * 0.2;
            let (dx, dy) = detid_pixid_to_detxy(q as u8, 0, k);
            ev.time.push(t);
            ev.cztseccnt.push(t);
            ev.cztntick.push(0);
            ev.pha.push(100);
            ev.detid.push(0);
            ev.pixid.push(k);
            ev.detx.push(dx);
            ev.dety.push(dy);
            ev.veto.push(0);
            ev.alpha.push(0);
            ev.pi.push(40);
            ev.energy.push(25.0);
        }
    }
    let gtis = CztiGtiOutput {
        common: vec![(100.0, 110.0)],
        quad: [
            vec![(100.0, 110.0)],
            vec![(100.0, 110.0)],
            vec![(100.0, 110.0)],
            vec![(100.0, 110.0)],
        ],
    };
    let meta_n0 = CztiObsMeta {
        obs_id: Some("NCOMPAT_UPGRADE_TEST".into()),
        ra_pnt: Some(83.633),
        dec_pnt: Some(22.014),
        tstart: 100.0,
        tstop: 110.0,
        ncompat: Some(0),
        ..Default::default()
    };
    write_l2_event_file(
        &bc_evt,
        &meta_n0,
        &quads,
        &VetoSpectrumTable::default(),
        &SsmDataTable::default(),
        &TempTable::default(),
        &gtis,
        &EventFileWriteOpts::default(),
    )
    .unwrap();
    write_l2_event_file(
        &clean_no_m0,
        &meta_n0,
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

    // Write `{prefix}_bunch.fits` (NO `_bc_bunch.fits`) with a heavy bunch at t=105.0
    // and check it gets resolved at entry_stage=2
    let mut bunches = [
        BunchTable::new(0),
        BunchTable::new(1),
        BunchTable::new(2),
        BunchTable::new(3),
    ];
    bunches[0].time.push(105.0);
    bunches[0].time_dfs.push(0);
    bunches[0].time_dsl.push(0);
    bunches[0].num_event.push(30);
    bunches[0].detid1.push(0);
    bunches[0].detid2.push(0);
    bunches[0].detid3.push(0);
    bunches[0].detid4.push(0);
    bunches[0].row_num.push(0);
    bunches[0].detid_fevt.push(0);
    bunches[0].pixid_fevt.push(0);
    bunches[0].detid_sevt.push(0);
    bunches[0].pixid_sevt.push(0);
    bunches[0].detid_levt.push(0);
    bunches[0].pixid_levt.push(0);
    write_bunch_file(&bunch_file, &meta_n0, &bunches).unwrap();

    let mkf_path = dir.path().join("test.mkf");
    let mkf_times: Vec<f64> = (100..=110).map(|t| t as f64).collect();
    let n_mkf = mkf_times.len();
    let mkf_hdu = BinTableBuilder::new("MKF")
        .add_f64("TIME", Some("s"), mkf_times)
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

    // 1. Generalized entry_stage=2 must upgrade input NCOMPAT=0 -> NCOMPAT=1
    let out_gen = dir.path().join("out_gen");
    let mut cfg_gen =
        CztiPipelineConfig::new_l2(2, Some(l2_dir.clone()), &mkf_path, &caldb_dir, &out_gen);
    cfg_gen.exit_stage = 2;
    cfg_gen.evt_sel_algo = EventSelectionAlgo::Generalized;
    cfg_gen.gtigen = GtiGenConfig::transients();
    let sum_gen = run_pipeline(&cfg_gen).expect("entry_stage=2 Generalized should succeed");
    let gen_clean = sum_gen.clean_evt_path.as_ref().unwrap();
    let gen_fits = FitsFile::open(gen_clean).unwrap();
    assert_eq!(
        gen_fits.hdu(0).unwrap().header().get_i64("NCOMPAT"),
        Some(1),
        "Generalized entry_stage=2 must set NCOMPAT=1 even when input bc.evt had NCOMPAT=0"
    );

    // 2. Default entry_stage=2 must preserve input NCOMPAT=0
    let out_def = dir.path().join("out_def");
    let mut cfg_def =
        CztiPipelineConfig::new_l2(2, Some(l2_dir.clone()), &mkf_path, &caldb_dir, &out_def);
    cfg_def.exit_stage = 2;
    cfg_def.evt_sel_algo = EventSelectionAlgo::Default;
    cfg_def.gtigen = GtiGenConfig::transients();
    let sum_def = run_pipeline(&cfg_def).expect("entry_stage=2 Default should succeed");
    let def_clean = sum_def.clean_evt_path.as_ref().unwrap();
    let def_fits = FitsFile::open(def_clean).unwrap();
    assert_eq!(
        def_fits.hdu(0).unwrap().header().get_i64("NCOMPAT"),
        Some(0),
        "Default entry_stage=2 must preserve input NCOMPAT=0"
    );

    // 3. entry_stage=3 with output_prefix="AS1TESTcztM0_level2" must resolve
    //    `AS1TESTczt_level2_quad_clean.evt` (prefix without M0) cleanly
    let out_s3 = dir.path().join("out_s3");
    let mut cfg_s3 = CztiPipelineConfig::new_l2(3, Some(l2_dir), &mkf_path, &caldb_dir, &out_s3);
    cfg_s3.output_prefix = Some("AS1TESTcztM0_level2".into());
    cfg_s3.bindata.mask_weight = false;
    cfg_s3.bindata.gen_resp = false;
    let sum_s3 = run_pipeline(&cfg_s3)
        .expect("entry_stage=3 with M0 prefix hint must fall back to non-M0 clean evt");
    assert_eq!(
        sum_s3
            .clean_evt_path
            .as_ref()
            .and_then(|p| p.file_name())
            .and_then(|s| s.to_str()),
        Some("AS1TESTczt_level2_quad_clean.evt")
    );
}

#[test]
fn real_obsid_9000002432_l2_only_resume_stage3_and_stage2() {
    let Some(data_root) = test_data_root() else {
        eprintln!("Skipping real ObsID 9000002432 test (ASTROSAT_TEST_DATA not set)");
        return;
    };
    let czti_dir = data_root.join("sample/czti_2018/20181014_C04_007T02_9000002432_level2/czti");
    let caldb_dir = data_root.join("caldb/czti");
    if !czti_dir.exists() || !caldb_dir.exists() {
        eprintln!("Skipping real ObsID 9000002432 test (sample data not present)");
        return;
    }

    let mkf_file = czti_dir.join("AS1C04_007T02_9000002432czt_level2.mkf");

    // 1. Entry stage 3 directly from L2-only archive (no *_level1.fits, no NCOMPAT) into fresh tempdir
    let out3 = tempdir().unwrap();
    let mut cfg3 = CztiPipelineConfig::new_l2(
        3,
        Some(czti_dir.clone()),
        &mkf_file,
        &caldb_dir,
        out3.path(),
    );
    cfg3.bindata.time_binsize = 10.0;
    cfg3.bindata.generate_eventfile = true;
    let sum3 = run_pipeline(&cfg3).expect("9000002432 entry_stage=3 should succeed without L1/TCT");
    assert_eq!(sum3.obs_id.as_deref(), Some("C04_007T02_9000002432"));
    assert_eq!(sum3.spectrum_paths.len(), 4);
    assert_eq!(sum3.lightcurve_paths.len(), 4);
    assert_eq!(sum3.response_paths.len(), 4);
    assert_eq!(sum3.image_paths.len(), 4);
    let wevt = sum3
        .weighted_evt_path
        .as_ref()
        .expect("weighted event file should be written");
    let wevt_fits = FitsFile::open(wevt).unwrap();
    // 9000002432 clean.evt has no NCOMPAT; entry_stage=3 must preserve None rather than hardcoding 0
    assert_eq!(wevt_fits.hdu(0).unwrap().header().get_i64("NCOMPAT"), None);
    assert_fitsverify_clean(wevt);

    // 2. Entry stage 2 directly from L2-only archive (no *_level1.fits, no *_bc_bunch.fits)
    let out2 = tempdir().unwrap();
    let mut cfg2 =
        CztiPipelineConfig::new_l2(2, Some(czti_dir), &mkf_file, &caldb_dir, out2.path());
    cfg2.exit_stage = 2;
    cfg2.evt_sel_algo = EventSelectionAlgo::Generalized;
    cfg2.noiseclean.write_double_evt = true;
    let sum2 = run_pipeline(&cfg2).expect("9000002432 entry_stage=2 should succeed without L1/TCT");
    let clean_p = sum2.clean_evt_path.as_ref().unwrap();
    let dbl_p = sum2.double_evt_path.as_ref().unwrap();
    assert!(clean_p.exists());
    assert!(dbl_p.exists());
    let clean_fits = FitsFile::open(clean_p).unwrap();
    assert_eq!(
        clean_fits.hdu(0).unwrap().header().get_i64("NCOMPAT"),
        Some(1)
    );
    assert_fitsverify_clean(clean_p);
    assert_fitsverify_clean(dbl_p);
}

#[test]
fn real_caldb_bindata_collimator_cutoff_warning_at_5_2_deg() {
    let Some(data_root) = test_data_root() else {
        eprintln!("Skipping real CALDB collimator cutoff test (ASTROSAT_TEST_DATA not set)");
        return;
    };
    let czti_dir = data_root.join("sample/czti_2018/20181014_C04_007T02_9000002432_level2/czti");
    let caldb_dir = data_root.join("caldb/czti");
    if !czti_dir.exists() || !caldb_dir.exists() {
        eprintln!("Skipping real CALDB collimator cutoff test (sample data not present)");
        return;
    }

    let m0_dir = czti_dir.join("modeM0");
    let in_evt = m0_dir.join("AS1C04_007T02_9000002432cztM0_level2_quad_clean.evt");
    let in_bp = m0_dir.join("AS1C04_007T02_9000002432cztM0_level2_quad_badpix.fits");
    let in_lv = m0_dir.join("AS1C04_007T02_9000002432cztM0_level2_quad_livetime.fits");
    let mkf_file = czti_dir.join("AS1C04_007T02_9000002432czt_level2.mkf");

    // Pick a target ~5.2 deg off-axis from Crab pointing (RA=83.6332, DEC=22.0145)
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
    let r_rot = mkf_bt
        .read_col_f64("ROLL_ROT")
        .or_else(|_| mkf_bt.read_col_f64("Roll_ROT"))
        .unwrap()[0];
    let src_ra = r_ra + 5.2 / r_dec.to_radians().cos();
    let src_dec = r_dec;
    let (tx, ty) = radec_to_czti_tx_ty(r_ra, r_dec, r_rot, src_ra, src_dec);
    assert!(
        (tx.abs() > COLLIMATOR_CUTOFF_DEG && tx.abs() <= MAX_FOV_DEG)
            || (ty.abs() > COLLIMATOR_CUTOFF_DEG && ty.abs() <= MAX_FOV_DEG),
        "expected camera offset in (4.89, 5.8] deg, got ({tx}, {ty})"
    );

    let out_dir = tempdir().unwrap();
    let bd_cfg = BinDataConfig {
        ra_src_deg: src_ra,
        dec_src_deg: src_dec,
        source_coords: Some((src_ra, src_dec)),
        time_binsize: 10.0,
        gen_resp: false,
        ..Default::default()
    };
    let res = run_bindata_with_summary(
        &in_evt,
        &mkf_file,
        &in_bp,
        &in_lv,
        &caldb_dir,
        out_dir.path().join("cutoff"),
        &bd_cfg,
    )
    .expect("run_bindata_with_summary at 5.2 deg should succeed with warnings");
    assert_eq!(
        res.warnings.len(),
        4,
        "expected 4 quadrant collimator warnings, got {:?}",
        res.warnings
    );
    assert!(res.warnings.iter().all(|w| w.contains("4.89")));
}

#[test]
fn noisypixclean_marks_caldb_noisy_with_low_counts_as_dead() {
    let mut ev = QuadEvents::new(0);
    // Give pixels 1..4096 11 counts each (total >= 4096 * 10 so dead_thresh == 10),
    // and give pixel 0 only 5 counts (< dead_thresh).
    let mut push_ev = |det: u8, pix: u8, k: u8| {
        let (dx, dy) = detid_pixid_to_detxy(0, det, pix);
        let t = 100.0 + f64::from(k);
        ev.time.push(t);
        ev.cztseccnt.push(t);
        ev.cztntick.push(0);
        ev.pha.push(100);
        ev.detid.push(det);
        ev.pixid.push(pix);
        ev.detx.push(dx);
        ev.dety.push(dy);
        ev.veto.push(0);
        ev.alpha.push(0);
    };
    for k in 0..5u8 {
        push_ev(0, 0, k);
    }
    for idx in 1..PIXELS_PER_QUAD {
        let det = (idx / 256) as u8;
        let pix = (idx % 256) as u8;
        for k in 0..11u8 {
            push_ev(det, pix, k);
        }
    }
    let mut caldb_badpix = vec![pix_flag::GOOD; PIXELS_PER_QUAD];
    caldb_badpix[0] = pix_flag::NOISY;
    let in_exp = vec![1.0f64; PIXELS_PER_QUAD];
    let cfg = NoiseCleanConfig::default();

    let res = noisypixclean_quad(&ev, &caldb_badpix, &in_exp, &cfg);
    assert_eq!(
        res.badpix_flags[0],
        pix_flag::DEAD,
        "CALDB NOISY pixel with < dead_pix_threshold counts must be flagged DEAD (matching cztnoisypixclean.c:432)"
    );
    assert_eq!(res.pixel_exposure[0], 0.0);
}

#[test]
fn bindata_select_gti_avg_tx_ty_uses_strict_interior_with_inclusive_fallback() {
    let att_t = [10.0, 11.0, 12.0, 13.0, 14.0];
    let att_tx_ty = [(0.1, 0.0), (1.0, 0.2), (1.0, 0.2), (1.0, 0.2), (0.9, 0.0)];
    let gti = [(10.0, 14.0)];
    let strict = select_gti_avg_tx_ty(&att_t, &att_tx_ty, &gti);
    assert_eq!(strict, vec![(1.0, 0.2), (1.0, 0.2), (1.0, 0.2)]);

    let boundary_only_t = [10.0, 14.0];
    let boundary_only_tx_ty = [(0.2, 0.1), (0.4, 0.3)];
    let fallback = select_gti_avg_tx_ty(&boundary_only_t, &boundary_only_tx_ty, &gti);
    assert_eq!(fallback, boundary_only_tx_ty);
}

#[test]
fn heavybunchclean_default_matches_v301_skips_small_bunches() {
    assert_eq!(NoiseCleanConfig::default().small_bunch_time_det, 0.0);

    let (dx, dy) = detid_pixid_to_detxy(0, 0, 10);
    let mut ev = QuadEvents::new(0);
    ev.tstart = 100.0;
    ev.tstop = 200.0;
    ev.exposure = 100.0;
    // Event right after small bunch at t=110.0 (+0.0005s), and event right after heavy bunch at t=150.0 (+0.001s)
    for t in [110.0005, 150.001] {
        ev.time.push(t);
        ev.cztseccnt.push(t);
        ev.cztntick.push(0);
        ev.pha.push(200);
        ev.detid.push(0);
        ev.pixid.push(10);
        ev.detx.push(dx);
        ev.dety.push(dy);
        ev.veto.push(0);
        ev.alpha.push(0);
        ev.pi.push(100);
        ev.energy.push(55.0);
    }

    let mut bunches = BunchTable::new(0);
    // Small bunch (size=5) at 110.0, heavy bunch (size=20) at 150.0
    for (t, sz) in [(110.0, 5u8), (150.0, 20u8)] {
        bunches.time.push(t);
        bunches.time_dfs.push(0);
        bunches.time_dsl.push(0);
        bunches.num_event.push(sz);
        bunches.detid_fevt.push(0);
        bunches.detid1.push(0);
    }

    let lld = vec![0i16; PIXELS_PER_QUAD];
    let in_exp = vec![1.0f64; PIXELS_PER_QUAD];

    let (ev_def, exp_def) = heavybunchclean_quad_with_exposure(
        &ev,
        &bunches,
        &lld,
        &in_exp,
        &NoiseCleanConfig::default(),
    );
    assert_eq!(
        ev_def.time,
        vec![110.0005],
        "default must keep post-small-bunch event and reject post-heavy-bunch event"
    );
    let expected_heavy_loss = 0.005 / 100.0;
    assert!((exp_def[10] - (1.0 - expected_heavy_loss)).abs() < 1e-12);

    let opt_in_cfg = NoiseCleanConfig {
        small_bunch_time_det: 0.001,
        ..Default::default()
    };
    let (ev_opt, exp_opt) =
        heavybunchclean_quad_with_exposure(&ev, &bunches, &lld, &in_exp, &opt_in_cfg);
    assert!(
        ev_opt.is_empty(),
        "explicit small_bunch_time_det=0.001 must reject both events"
    );
    let expected_both_loss = (0.005 + 0.001) / 100.0;
    assert!((exp_opt[10] - (1.0 - expected_both_loss)).abs() < 1e-12);
}

#[test]
fn spectrum_roundtrip_and_multimember_gzip_open() {
    use std::io::Write;

    let dir = tempfile::tempdir().unwrap();
    let meta = CztiObsMeta {
        obs_id: Some("9000000406".into()),
        object: Some("CRAB".into()),
        tstart: 198_000_000.0,
        tstop: 198_001_000.0,
        ..Default::default()
    };
    let spec = CztiSpectrum {
        quad_id: Some(2),
        channel: (0..PI_CHANNELS as i32).collect(),
        counts: vec![5.0; PI_CHANNELS],
        stat_err: vec![2.2; PI_CHANNELS],
        sys_err: vec![0.0; PI_CHANNELS],
        quality: vec![0; PI_CHANNELS],
        grouping: vec![1; PI_CHANNELS],
        exposure: 420.0,
        thetax_deg: 0.12,
        thetay_deg: -0.34,
        mask_weighted: false,
        badpix_threshold: 3,
        gti_type: GtiType::Common,
        respfile: "test.rsp".into(),
        tstart: 198_000_000.0,
        tstop: 198_001_000.0,
    };

    let pha_path = dir.path().join("roundtrip.pha");
    write_spectrum_file(&pha_path, &meta, &spec).unwrap();

    let raw_fits = FitsFile::open(&pha_path).unwrap();
    assert_eq!(
        raw_fits.hdu(0).unwrap().header().get_str("CREATOR"),
        Some(concat!("astrosat-czti ", env!("CARGO_PKG_VERSION")))
    );

    let (_meta_rt, spec_rt) = read_spectrum_file(&pha_path).unwrap();
    assert!(!spec_rt.mask_weighted);
    assert_eq!(spec_rt.badpix_threshold, 3);
    assert_eq!(spec_rt.quad_id, Some(2));
    assert_eq!(spec_rt.gti_type, GtiType::Common);

    // Multi-member gzip FITS must decompress all concatenated members without truncating HDU 1.
    let plain_bytes = std::fs::read(&pha_path).unwrap();
    let split = plain_bytes.len() / 2;
    let mut multi_gz = Vec::new();
    for chunk in [&plain_bytes[..split], &plain_bytes[split..]] {
        let mut enc = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        enc.write_all(chunk).unwrap();
        multi_gz.extend_from_slice(&enc.finish().unwrap());
    }
    let gz_path = dir.path().join("multimember.pha.gz");
    std::fs::write(&gz_path, &multi_gz).unwrap();

    let opened = open_fits_maybe_gz(&gz_path).unwrap();
    assert!(opened.is_compressed());
    assert_eq!(opened.len(), 2);
    let bt = opened
        .hdu_by_name("SPECTRUM")
        .unwrap()
        .as_bintable()
        .unwrap();
    assert_eq!(bt.nrows(), PI_CHANNELS);
}
