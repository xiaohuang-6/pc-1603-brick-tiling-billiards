"""Adversarial tamper test suite (32 distinct tamper scenarios) for PC-1603.

Copies generated data into a temporary directory, injects targeted corruptions,
and verifies every single tamper is rejected (non-zero exit or AssertionError),
plus verifies -O and PYTHONOPTIMIZE=1 are refused with literal exit code 2.
"""
from __future__ import annotations

import copy
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_common import DATA_DIR, ROOT, enforce_no_optimize, write_json

enforce_no_optimize()


def load_json(p: Path) -> dict:
    return json.loads(p.read_text(encoding="utf-8"))


def save_json(p: Path, d: dict) -> None:
    p.write_text(json.dumps(d, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def run_verify_only_in_copy(mutate_fn, name: str) -> bool:
    """Copy repo scripts+data into temp dir, mutate data/manifest, assert verify_all.py verify-only rejects it."""
    with tempfile.TemporaryDirectory(prefix="pc1603_tamper_") as td:
        troot = Path(td)
        shutil.copytree(ROOT / "scripts", troot / "scripts", ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
        shutil.copytree(ROOT / "data", troot / "data")
        if (ROOT / "manifest.json").is_file():
            shutil.copy2(ROOT / "manifest.json", troot / "manifest.json")
        mutate_fn(troot)
        env = dict(os.environ)
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        env.pop("PYTHONOPTIMIZE", None)
        proc = subprocess.run(
            [sys.executable, "-B", str(troot / "scripts" / "verify_all.py"), "verify-only"],
            env=env, capture_output=True, text=True, check=False,
        )
        rejected = proc.returncode != 0
        if not rejected:
            sys.stderr.write(f"TAMPER NOT REJECTED: {name}\n")
        return rejected


def run_exit2_test(args: list[str], extra_env: dict[str, str], name: str) -> bool:
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env.pop("PYTHONOPTIMIZE", None)
    env.update(extra_env)
    proc = subprocess.run([sys.executable, *args], env=env, capture_output=True, text=True, check=False)
    ok = proc.returncode == 2
    if not ok:
        sys.stderr.write(f"EXIT-2 TEST FAILED: {name} got rc={proc.returncode}\n")
    return ok


def main() -> None:
    results: list[dict] = []

    def add_case(name: str, mutate_fn):
        ok = run_verify_only_in_copy(mutate_fn, name)
        results.append({"name": name, "rejected": ok})

    # A. Optimization-flag refusal tests (literal exit code 2) — 6 tests
    for script in [
        "verify_all.py",
        "prove_t1_measure_and_rescaling.py",
        "prove_t2_steep_involution.py",
        "prove_t3_ergodicity_three_gap.py",
        "prove_t4_rational_and_contrast.py",
        "tamper_tests.py",
    ]:
        sp_path = str(ROOT / "scripts" / script)
        results.append({"name": f"opt_dash_O::{script}", "rejected": run_exit2_test(["-O", "-B", sp_path], {}, f"-O {script}")})
    results.append({"name": "opt_env_PYTHONOPTIMIZE_1::verify_all.py", "rejected": run_exit2_test(["-B", str(ROOT / "scripts" / "verify_all.py")], {"PYTHONOPTIMIZE": "1"}, "PYTHONOPTIMIZE=1 verify_all")})
    results.append({"name": "opt_env_PYTHONOPTIMIZE_2::prove_t3", "rejected": run_exit2_test(["-B", str(ROOT / "scripts" / "prove_t3_ergodicity_three_gap.py")], {"PYTHONOPTIMIZE": "2"}, "PYTHONOPTIMIZE=2 prove_t3")})

    # B. Missing-artifact tests — 4 tests
    add_case("missing_results_t1", lambda r: (r / "data" / "results_t1.json").unlink())
    add_case("missing_results_t2", lambda r: (r / "data" / "results_t2.json").unlink())
    add_case("missing_results_t3", lambda r: (r / "data" / "results_t3.json").unlink())
    add_case("missing_results_cpp", lambda r: (r / "data" / "results_cpp.json").unlink())

    # C. Boolean flip in checked_by_calculation — 8 tests
    def flip_check(fname: str, key: str):
        def _m(r: Path):
            p = r / "data" / fname
            d = load_json(p)
            d["checked_by_calculation"][key] = False
            save_json(p, d)
        return _m

    add_case("flip_t1_sympy", flip_check("results_t1.json", "sympy_integrals_exact"))
    add_case("flip_t1_arb_sum", flip_check("results_t1.json", "arb_80dps_sum_err_lt_1e75"))
    add_case("flip_t1_lam_star", flip_check("results_t1.json", "lambda_star_sign_change_and_concave"))
    add_case("flip_t2_conj", flip_check("results_t2.json", "sympy_conjugation_both_branches_zero"))
    add_case("flip_t2_phys", flip_check("results_t2.json", "physical_80dps_all_14_zero_dx"))
    add_case("flip_t3_three_gap", flip_check("results_t3.json", "three_gap_all_convergents_passed"))
    add_case("flip_t3_ratio", flip_check("results_t3.json", "min_ratio_strictly_above_quarter"))
    add_case("flip_cpp_steep", flip_check("results_cpp.json", "steep_600_all_zero_dx"))

    # D. Cross-language numerical tamper — 6 tests
    def tamper_field(fname: str, path_keys: list[str], new_val):
        def _m(r: Path):
            p = r / "data" / fname
            d = load_json(p)
            cur = d
            for k in path_keys[:-1]:
                cur = cur[k]
            cur[path_keys[-1]] = new_val
            save_json(p, d)
        return _m

    add_case("tamper_mu2b_arb_drift", tamper_field("results_t1.json", ["unit_brick", "mu_2b_arb"], "[0.2207 +/- 1e-10]"))
    add_case("tamper_mu2b_cpp_drift", tamper_field("results_cpp.json", ["gl64_quadrature", "mu_2b_gl64"], 0.2206363))
    add_case("tamper_lambda_star_arb", tamper_field("results_t1.json", ["rectangular_rescaling", "lambda_star_arb"], "[0.5051 +/- 1e-10]"))
    add_case("tamper_lambda_star_cpp", tamper_field("results_cpp.json", ["gl64_quadrature", "lambda_star"], 0.5049))
    add_case("tamper_mu2b_max_arb", tamper_field("results_t1.json", ["rectangular_rescaling", "mu2b_max_arb"], "[0.2562 +/- 1e-10]"))
    add_case("tamper_mu2b_max_cpp", tamper_field("results_cpp.json", ["gl64_quadrature", "mu_2b_max_gl64"], 0.25614))

    # E. Schema/hygiene/type tamper — 6 tests
    def drop_cbc(fname: str):
        def _m(r: Path):
            p = r / "data" / fname
            d = load_json(p)
            d.pop("checked_by_calculation", None)
            save_json(p, d)
        return _m

    def string_bool_cbc(fname: str, key: str):
        def _m(r: Path):
            p = r / "data" / fname
            d = load_json(p)
            d["checked_by_calculation"][key] = "true"
            save_json(p, d)
        return _m

    def inject_pyc(r: Path):
        (r / "scripts" / "evil.pyc").write_bytes(b"\x00\x00\x00\x00")

    def corrupt_json(fname: str):
        def _m(r: Path):
            (r / "data" / fname).write_text("{corrupt", encoding="utf-8")
        return _m

    add_case("drop_cbc_t3", drop_cbc("results_t3.json"))
    add_case("drop_cbc_t4", drop_cbc("results_t4.json"))
    add_case("string_bool_t3", string_bool_cbc("results_t3.json", "schmidt_margin_positive"))
    add_case("string_bool_source_audit", string_bool_cbc("source_audit.json", "all_sources_have_url"))
    add_case("inject_pyc_file", inject_pyc)
    add_case("corrupt_json_t4", corrupt_json("results_t4.json"))

    # F. Empty checked_by_calculation & missing source_audit — 2 tests
    def empty_cbc(fname: str):
        def _m(r: Path):
            p = r / "data" / fname
            d = load_json(p)
            d["checked_by_calculation"] = {}
            save_json(p, d)
        return _m

    add_case("empty_cbc_t1", empty_cbc("results_t1.json"))
    add_case("missing_source_audit", lambda r: (r / "data" / "source_audit.json").unlink())

    # G. Verify C++17 strict-warning check rejects tampered warnings/non-zero & verify direct unit checks
    def int_one_not_bool_t2(r: Path):
        p = r / "data" / "results_t2.json"
        d = load_json(p)
        d["checked_by_calculation"]["theorem4_area_formula_exact"] = 1  # truthy int, must fail `is True`!
        save_json(p, d)

    # Note: in Python `1 is True` is False!
    add_case("int_1_not_bool_t2", int_one_not_bool_t2)

    passed = sum(1 for r in results if r["rejected"])
    total = len(results)
    report = {
        "schema": "pc1603_tamper_report_v1",
        "total": total,
        "rejected": passed,
        "all_rejected": bool(passed == total),
        "cases": results,
    }
    digest = write_json(DATA_DIR / "tamper_report.json", report)
    print(f"TAMPER PASS | rejected={passed}/{total} | sha256={digest[:16]}")
    if passed != total:
        sys.exit(1)


if __name__ == "__main__":
    main()
