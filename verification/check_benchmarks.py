"""Verify reproducible benchmark execution and cross-check README.md reported metrics."""
from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import tempfile


HEADER_THREAD_RE = re.compile(r"(\d+)T\s*\(ms\)")
SUMMARY_ROW_RE = re.compile(
    r"^\|\s*`([^`]+)`\s*\|\s*([\d.]+)\s*\|\s*([\d.]+)\s*\|\s*([\d.]+)\s*\|\s*([\d.]+)\s*\|\s*\*{0,2}([\d.]+)[x×]\*{0,2}\s*\|\s*([\d.]+)\s*\|"
)


def parse_readme_table(readme_text: str) -> dict[str, dict[str, object]]:
    rows: dict[str, dict[str, object]] = {}
    thread_cols: list[int] = [1, 4, 16, 52]
    for line in readme_text.splitlines():
        s = line.strip()
        if s.startswith("| Benchmark |"):
            found = [int(t) for t in HEADER_THREAD_RE.findall(s)]
            if len(found) == 4:
                thread_cols = found
            continue
        m = SUMMARY_ROW_RE.match(s)
        if not m:
            continue
        bench_id = m.group(1)
        walls_ms = {
            thread_cols[0]: float(m.group(2)),
            thread_cols[1]: float(m.group(3)),
            thread_cols[2]: float(m.group(4)),
            thread_cols[3]: float(m.group(5)),
        }
        rows[bench_id] = {
            "walls_ms": walls_ms,
            "best_speedup": float(m.group(6)),
            "peak_rss_mib": float(m.group(7)),
        }
    return rows


def run_and_check(bench_script: str, readme_path: str, json_out: str, md_out: str) -> int:
    if not os.path.exists(bench_script):
        print(f"ERROR: {bench_script} not found", file=sys.stderr)
        return 2
    if not os.path.exists(readme_path):
        print(f"ERROR: {readme_path} not found", file=sys.stderr)
        return 2

    os.makedirs(os.path.dirname(os.path.abspath(json_out)), exist_ok=True)
    os.makedirs(os.path.dirname(os.path.abspath(md_out)), exist_ok=True)
    proc = subprocess.run(
        ["bash", bench_script, "--json-out", json_out, "--md-out", md_out],
        capture_output=True,
        text=True,
        check=False,
    )
    print(proc.stdout)
    if proc.stderr:
        print(proc.stderr, file=sys.stderr)
    if proc.returncode != 0:
        print(f"FAIL: {bench_script} exited with code {proc.returncode}", file=sys.stderr)
        return 1

    with open(json_out, "r", encoding="utf-8") as fh:
        bench_data = json.load(fh)
    with open(readme_path, "r", encoding="utf-8") as fh:
        readme_text = fh.read()

    placeholders = re.findall(r"\b(TBD|TODO|PLACEHOLDER|XXX|Pending)\b", readme_text, flags=re.IGNORECASE)
    if placeholders:
        print(f"FAIL: README.md contains placeholder markers: {placeholders}", file=sys.stderr)
        return 1

    readme_rows = parse_readme_table(readme_text)
    if not readme_rows:
        print("FAIL: Could not parse benchmark summary table in README.md", file=sys.stderr)
        return 1

    measured = {(r["id"], int(r["threads"])): r for r in bench_data.get("results", [])}
    data_dir = os.environ.get("ASTROSAT_TEST_DATA", "").strip()
    has_real_data = bool(data_dir and os.path.isdir(data_dir))
    errors: list[str] = []
    verified_entries = 0

    for bench_id, r_row in sorted(readme_rows.items()):
        if "_real" in bench_id and not has_real_data:
            print(f"  [SKIP] {bench_id} (requires ASTROSAT_TEST_DATA)")
            continue

        walls_ms: dict[int, float] = r_row["walls_ms"]  # type: ignore[assignment]
        r_rss = float(r_row["peak_rss_mib"])  # type: ignore[arg-type]

        matched_threads = [t for t in sorted(walls_ms) if (bench_id, t) in measured]
        if not matched_threads:
            available_for_id = sorted(t for (bid, t) in measured if bid == bench_id)
            if not available_for_id:
                errors.append(f"Missing measured benchmark for {bench_id} listed in README.md")
                continue
            matched_threads = available_for_id

        for t in matched_threads:
            m_row = measured[(bench_id, t)]
            m_wall = float(m_row["wall_ms"])
            m_rss = float(m_row["peak_rss_mib"])
            m_eps = float(m_row["events_per_sec"])
            if t in walls_ms:
                r_wall = walls_ms[t]
                wall_ratio = max(m_wall, r_wall) / max(min(m_wall, r_wall), 1e-6)
                print(
                    f"  {bench_id:24s} T={t:2d}: wall={m_wall:8.2f} ms (README {r_wall:8.2f}, x{wall_ratio:.2f}) | "
                    f"ev/s={m_eps:10.0f} | RSS={m_rss:6.1f} MiB (README {r_rss:6.1f})"
                )
                if wall_ratio > 2.5:
                    errors.append(f"({bench_id}, T={t}): wall diverges >2.5x from README ({m_wall:.1f} ms vs {r_wall:.1f} ms)")
            else:
                print(
                    f"  {bench_id:24s} T={t:2d}: wall={m_wall:8.2f} ms (host max threads) | "
                    f"ev/s={m_eps:10.0f} | RSS={m_rss:6.1f} MiB (README {r_rss:6.1f})"
                )
            verified_entries += 1

        max_t = max(matched_threads)
        m_rss_max = float(measured[(bench_id, max_t)]["peak_rss_mib"])
        rss_ratio = max(m_rss_max, r_rss) / max(min(m_rss_max, r_rss), 1e-6)
        if rss_ratio > 1.5 and abs(m_rss_max - r_rss) > 64.0:
            errors.append(f"{bench_id} (T={max_t}): peak RSS diverges >1.5x and >64 MiB from README ({m_rss_max:.1f} MiB vs {r_rss:.1f} MiB)")

    # Verify scaling exists on compute-heavy bary_synth when >=4 threads available
    b1 = measured.get(("bary_synth", 1))
    bmax = max((r for (bid, _), r in measured.items() if bid == "bary_synth"), key=lambda x: x["threads"], default=None)
    if b1 and bmax and int(bmax["threads"]) >= 4:
        if float(bmax["speedup_vs_1t"]) < 2.0:
            errors.append(f"bary_synth scaling at max threads unexpectedly low: {bmax['speedup_vs_1t']:.2f}x")

    if verified_entries == 0:
        errors.append("No README.md benchmark entries were verified against measured output")

    if errors:
        for e in errors:
            print(f"FAIL: {e}", file=sys.stderr)
        return 1

    print(f"PASS: Verified {verified_entries} README.md benchmark entries cleanly!")
    return 0


def main() -> int:
    repo_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    tmp_dir = os.environ.get("TMPDIR") or tempfile.gettempdir()
    parser = argparse.ArgumentParser(description="Verify astrosat-rs benchmark suite and README.md")
    parser.add_argument("--bench-script", default=os.path.join(repo_root, "scripts", "run_benchmarks.sh"))
    parser.add_argument("--readme", default=os.path.join(repo_root, "README.md"))
    parser.add_argument("--json-out", default=os.path.join(tmp_dir, "astrosat_verify_bench.json"))
    parser.add_argument("--md-out", default=os.path.join(tmp_dir, "astrosat_verify_bench.md"))
    args = parser.parse_args()
    return run_and_check(args.bench_script, args.readme, args.json_out, args.md_out)


if __name__ == "__main__":
    sys.exit(main())
