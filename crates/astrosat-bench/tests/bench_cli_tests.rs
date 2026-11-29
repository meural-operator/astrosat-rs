use std::process::Command;

#[test]
fn bench_cli_suite_synth_runs_offline_and_real_fails_without_env() {
    let bin = env!("CARGO_BIN_EXE_astrosat-bench");
    let out = Command::new(bin)
        .env_remove("ASTROSAT_TEST_DATA")
        .args([
            "--suite",
            "synth",
            "--threads",
            "1",
            "--iterations",
            "1",
            "--synth-events",
            "1000",
            "--czti-synth-events",
            "4000",
            "--laxpc-synth-frames",
            "128",
            "--json",
        ])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "astrosat-bench --suite synth failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let json: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(json["results"].as_array().unwrap().len(), 4);

    let fail_real = Command::new(bin)
        .env_remove("ASTROSAT_TEST_DATA")
        .args(["--suite", "czti-real"])
        .output()
        .unwrap();
    assert!(!fail_real.status.success());
    let stderr = String::from_utf8_lossy(&fail_real.stderr);
    assert!(
        stderr.contains("ASTROSAT_TEST_DATA"),
        "expected actionable ASTROSAT_TEST_DATA error, got: {stderr}"
    );
}
