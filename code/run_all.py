"""Reproduce the tables and diagnostics in isolated Python processes.

Run from any directory. No network, no writes to bundled data, no random input.
The manifest covers all content except itself. --exact-logs also requires
the same textual output as the selected profile (line endings ignored).
The default profile uses the 16-thread reference logs.
Only --blas-threads 1 selects the supplementary one-thread reference.
Some job scripts also set their own process-local environment variables.
"""
from __future__ import annotations
import argparse
import os
from difflib import unified_diff
from pathlib import Path
import subprocess
import sys

BASE = Path(__file__).resolve().parents[1]
CODE = BASE / "code"
JOBS = {
    "threshold": ("threshold", []),
    "audit": ("audit", []),
    "frontiers": ("frontiers", []),
    "horizontal": ("horizontal", []),
    "moving": ("moving", []),
    "balance": ("balance", []),
    "second": ("second", []),
    "hard_gain": ("hard_gain", []),
    "planar_gain": ("planar_gain", []),
    "direct_variations": ("direct_variations", []),
    "height_test": ("height_test", []),
    "fixed": ("fixed", []),
    "wave_test": ("wave_test", []),
    "edge_spectrum": ("edge_spectrum", []),
    "edge_left": ("edge_left", []),
    "moving_edge": ("moving_edge", []),
    "edge_right": ("edge_right", []),
    "finite_spectrum": ("finite_spectrum", []),
    "cross_bound": ("cross_bound", []),
    "cross_interval": ("cross_interval", []),
    "hat_witness": ("hat_witness", []),
    "high_symmetry": ("high_symmetry", []),
    "right_symmetry": ("right_symmetry", []),
    "halfline_check": ("halfline_check", []),
    "gaussian_renewal": ("gaussian_renewal", []),
    "ball_airy": ("ball_airy", []),
    "tilt_shift": ("tilt_shift", []),
    "transition_limits": ("transition_limits", []),
    "certified_table": ("certify_table", ["--bits", "160", "--order", "40", "--verbose"]),
    "crosscheck": ("crosscheck", []),
    "loss_crossover": ("loss_crossover", []),
    "crossover_coefficients": ("crossover_coefficients", []),
    "radial_trials": ("radial_trials", []),
    "horizontal_trials": ("horizontal_trials", []),
    "larger_trials": ("larger_trials", []),
    "curvature_certificate": ("curvature_certificate", []),
    "curvature_integer": ("curvature_integer", []),
    "curvature_figure": ("curvature_figure", []),
    "positive_tails": ("positive_tails", []),
    "stationary_quadrature": ("stationary_quadrature", []),
    "mass_sections": ("mass_sections", []),
    "curvature_centered": ("curvature_centered", []),
    "boundary_sign": ("boundary_sign", []),
    "halfline_coefficients": ("halfline_coefficients", []),
    "cap_binomial": ("cap_binomial", []),
    "planar_margin": ("planar_margin", []),
}
HEAVY = {"certified_table", "crosscheck", "mass_sections"}


def invoke(name, args):
    cmd = [sys.executable, "-B", "-u", "-X", "utf8", str(CODE / (name + ".py")), *args]
    proc = subprocess.run(cmd, cwd=BASE, stdout=subprocess.PIPE,
                          encoding="utf-8", errors="strict", check=False)
    if proc.returncode:
        print(proc.stdout, end="", flush=True)
        raise SystemExit(f"{name} failed with code {proc.returncode}")
    return proc.stdout


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--quick", action="store_true", help="skip certified_table, crosscheck and mass_sections")
    mode.add_argument("--only", choices=list(JOBS), nargs="+", help="restrict to named jobs")
    parser.add_argument("--exact-logs", action="store_true", help="fail on output differences")
    parser.add_argument("--show", action="store_true", help="print all newly computed results")
    parser.add_argument("--blas-threads", type=int, choices=(1,16),
                        help="pre-set OMP, OpenBLAS and MKL thread counts in this process before launching jobs")
    args = parser.parse_args()
    if args.blas_threads is not None:
        for env_key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
            os.environ[env_key] = str(args.blas_threads)
        print("Requested BLAS threads before job imports:", args.blas_threads, flush=True)
    single = args.blas_threads == 1
    print("Reference profile:", "one" if single else "original", flush=True)
    jobs = args.only or [key for key in JOBS if not (args.quick and key in HEAVY)]
    print("Manifest:", invoke("check_package", []).strip(), flush=True)
    changed = []
    for i, key in enumerate(jobs, 1):
        print(f"[{i}/{len(jobs)}] {key} ...", flush=True)
        suffix = ".blas1.txt" if single and key == "mass_sections" else ".txt"
        expected = (BASE / "results" / (key + suffix)).read_text(encoding="utf-8")
        output = invoke(*JOBS[key])
        if args.show:
            print(output, end="")
        if expected == output:
            print("  PASS, reference log matched", flush=True)
        else:
            changed.append(key)
            print("  Program checks passed. Text differs from the reference:")
            diff = unified_diff(expected.splitlines(keepends=True), output.splitlines(keepends=True),
                                fromfile="reference", tofile="computed", n=1)
            for j, line in enumerate(diff):
                if j == 12:
                    print("  ... run with --show to see all values")
                    break
                print(line, end="")
            print(flush=True)
    print(f"{len(jobs)} jobs completed, {len(jobs)-len(changed)} reference logs matched.")
    if "curvature_integer" in jobs and "curvature_certificate" in jobs:
        replay = invoke("replay_curvature", []) + invoke("replay_curvature", ["--both"])
        ref = (BASE / "results" / "replay_curvature.txt").read_text(encoding="utf-8")
        if replay != ref:
            changed.append("replay_curvature")
        print(replay, end="", flush=True)
        if replay == ref:
            print("Additional shared certificate replay matched.", flush=True)
    if changed:
        print("Review differing logs:", ", ".join(changed))
        if args.exact_logs:
            raise SystemExit(1)


if __name__ == "__main__":
    main()
