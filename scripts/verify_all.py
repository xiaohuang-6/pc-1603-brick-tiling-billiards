"""Master deterministic runner and integrity verifier for PC-1603.

Refuses Python -O / -OO / PYTHONOPTIMIZE runs with exit code 2.
Runs T1, T2/T4, T3, T4/T5, compiles & runs ISO C++17 cross_check.cpp (strict flags),
verifies every checked_by_calculation flag dynamically, checks cross-language agreement,
and writes deterministic manifest.json with SHA-256 checksums.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_common import DATA_DIR, ROOT, enforce_no_optimize, sha256_file, write_json

enforce_no_optimize()


def run_py(script_name: str) -> None:
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env.pop("PYTHONOPTIMIZE", None)
    cmd = [sys.executable, "-B", str(ROOT / "scripts" / script_name)]
    proc = subprocess.run(cmd, env=env, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"{script_name} failed (rc={proc.returncode}):\n{proc.stdout}\n{proc.stderr}")
    print(proc.stdout.strip())


def run_cpp() -> None:
    cpp_src = ROOT / "scripts" / "cross_check.cpp"
    out_json = DATA_DIR / "results_cpp.json"
    with tempfile.TemporaryDirectory(prefix="pc1603_cpp_") as td:
        bin_path = Path(td) / "cross_check"
        compile_cmd = [
            "g++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
            str(cpp_src), "-o", str(bin_path),
        ]
        cproc = subprocess.run(compile_cmd, capture_output=True, text=True, check=False)
        if cproc.returncode != 0:
            raise RuntimeError(f"C++17 compile failed:\n{cproc.stderr}")
        if cproc.stderr.strip():
            raise RuntimeError(f"C++17 produced unexpected warnings:\n{cproc.stderr}")
        rproc = subprocess.run([str(bin_path), str(out_json)], capture_output=True, text=True, check=False)
        if rproc.returncode != 0:
            raise RuntimeError(f"C++17 cross-check failed (rc={rproc.returncode}):\n{rproc.stderr}")
    d = json.loads(out_json.read_text(encoding="utf-8"))
    print(
        f"CPP17 PASS | gl64_err={d['gl64_quadrature']['mu_2b_err']:.2e} "
        f"| mc_err={d['monte_carlo_phase_space']['max_abs_err']:.5f} "
        f"| steep={d['steep_physical_stress']['ok']}/{d['steep_physical_stress']['total']} "
        f"| skew_runs={len(d['skew_2b_long_runs'])} | large_q_gaps={len(d['three_gap_large_q'])}"
    )


def validate_results() -> dict:
    expected_files = [
        "results_t1.json",
        "results_t2.json",
        "results_t3.json",
        "results_t4.json",
        "results_cpp.json",
        "source_audit.json",
    ]
    all_checks: dict[str, bool] = {}
    file_hashes: dict[str, str] = {}
    loaded = {}
    for fname in expected_files:
        p = DATA_DIR / fname
        assert p.is_file(), f"Missing {p}"
        file_hashes[f"data/{fname}"] = sha256_file(p)
        data = json.loads(p.read_text(encoding="utf-8"))
        loaded[fname] = data
        cbc = data.get("checked_by_calculation")
        assert isinstance(cbc, dict) and len(cbc) > 0, f"Missing checked_by_calculation in {fname}"
        for k, v in cbc.items():
            assert v is True, f"Check failed: {fname}::{k} = {v!r}"
            all_checks[f"{fname}::{k}"] = True

    # Cross-language Python (Arb 80-dps) vs ISO C++17 agreement checks
    t1 = loaded["results_t1.json"]
    cpp = loaded["results_cpp.json"]
    mu2b_arb = float(t1["unit_brick"]["mu_2b_arb"].strip("[]").split("+/-")[0])
    mu2b_cpp = float(cpp["gl64_quadrature"]["mu_2b_gl64"])
    assert abs(mu2b_arb - mu2b_cpp) < 1e-14, f"mu_2b mismatch: {mu2b_arb} vs {mu2b_cpp}"
    all_checks["cross_lang::mu_2b_arb_vs_cpp_gl64"] = True

    lam_arb = float(t1["rectangular_rescaling"]["lambda_star_arb"].strip("[]").split("+/-")[0])
    lam_cpp = float(cpp["gl64_quadrature"]["lambda_star"])
    assert abs(lam_arb - lam_cpp) < 1e-14, f"lambda* mismatch: {lam_arb} vs {lam_cpp}"
    all_checks["cross_lang::lambda_star_arb_vs_cpp"] = True

    mu2b_max_arb = float(t1["rectangular_rescaling"]["mu2b_max_arb"].strip("[]").split("+/-")[0])
    mu2b_max_cpp = float(cpp["gl64_quadrature"]["mu_2b_max_gl64"])
    assert abs(mu2b_max_arb - mu2b_max_cpp) < 1e-14, f"mu_2b_max mismatch: {mu2b_max_arb} vs {mu2b_max_cpp}"
    all_checks["cross_lang::mu_2b_max_arb_vs_cpp"] = True

    # Check source scripts and proof.md hashes too
    for rel in [
        "scripts/check_common.py",
        "scripts/prove_t1_measure_and_rescaling.py",
        "scripts/prove_t2_steep_involution.py",
        "scripts/prove_t3_ergodicity_three_gap.py",
        "scripts/prove_t4_rational_and_contrast.py",
        "scripts/cross_check.cpp",
        "scripts/tamper_tests.py",
        "scripts/verify_all.py",
    ]:
        p = ROOT / rel
        if p.is_file():
            file_hashes[rel] = sha256_file(p)

    # Ensure zero .pyc / __pycache__ inside repo
    pyc_hits = list(ROOT.rglob("*.pyc")) + list(ROOT.rglob("__pycache__"))
    assert len(pyc_hits) == 0, f"Found .pyc/__pycache__: {pyc_hits}"
    all_checks["hygiene::zero_pyc"] = True

    return {"checks": all_checks, "hashes": file_hashes}


def main() -> None:
    mode = sys.argv[1] if len(sys.argv) > 1 else "full"
    if mode not in ("full", "verify-only"):
        raise SystemExit(f"Unknown mode: {mode}")
    if mode == "full":
        run_py("prove_t1_measure_and_rescaling.py")
        run_py("prove_t2_steep_involution.py")
        run_py("prove_t3_ergodicity_three_gap.py")
        run_py("prove_t4_rational_and_contrast.py")
        run_cpp()
    res = validate_results()
    manifest = {
        "problem": "PC-1603",
        "package": "pc-1603-brick-tiling-billiards",
        "schema": "pc1603_manifest_v1",
        "python_version": f"{sys.version_info.major}.{sys.version_info.minor}.{sys.version_info.micro}",
        "total_checks_passed": len(res["checks"]),
        "all_checks_passed": bool(all(res["checks"].values())),
        "checks": res["checks"],
        "sha256": res["hashes"],
    }
    digest = write_json(ROOT / "manifest.json", manifest)
    print(f"MANIFEST PASS | checks={len(res['checks'])} | manifest_sha256={digest}")


if __name__ == "__main__":
    main()
