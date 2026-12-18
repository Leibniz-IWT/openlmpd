# SPDX-License-Identifier: MIT
"""Run the complete Butler benchmark in the correct order.

Run from the repository root:
    python benchmark/run_all.py

All outputs are written to benchmark/results/.
The order matters: every step reads the outputs of the steps before it.
"""
import os, sys, subprocess, time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)

STEPS = [
    ("unique_liquid.py",            "1  different liquid descriptions per binary pair"),
    ("evaluate_all.py",             "2  binary alloys, every candidate database"),
    ("add_ideal_binary.py",         "3  binary alloys, ideal solution as additional candidate"),
    ("all_combinations.py",         "4  ternary alloys, all combinations of binary descriptions"),
    ("select_bestof.py",            "5  best-of set of binary descriptions; ternary and higher alloys"),
    ("build_evaluation_results.py", "6  combined result table for the paper"),
    ("robustness_checks.py",        "7  leave-one-out, single-database strategies, pure-element rule"),
    ("evaluate_ternary_db.py",      "8  ternary alloys with multicomponent databases (ternary parameters)"),
    ("build_selected_tdb.py",       "9  selected set of binary descriptions as one TDB file"),
    ("finalize_selected_tdb.py",    "9b header, reference codes, reference list -> openlmpd_liquid_v1.0.tdb"),
    ("verify_selected_tdb.py",      "10 check of the TDB file against the source databases and step 5"),
    ("paper_numbers/ternary_summary.py", "11 summary table of the ternary systems"),
]


def run(script, cwd):
    t0 = time.time()
    subprocess.run([sys.executable, script], cwd=cwd, check=True)
    return time.time() - t0


if __name__ == "__main__":
    for script, label in STEPS:
        print(f"\n=== Step {label} ({script})", flush=True)
        dt = run(os.path.join(HERE, script), HERE)
        print(f"=== done in {dt / 60:.1f} min", flush=True)
    print("\nAll steps finished.")
