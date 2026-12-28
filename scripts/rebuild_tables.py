#!/usr/bin/env python3
"""Recompute the result tables of the article from the raw outputs, and compare them with the stored tables.

usage: rebuild_tables.py [work dir]        (default: work/ at the root of the repository, about 5 minutes on 4 cores)
Nothing outside the work directory is written. The exit code is 1 if a table differs from the stored one."""
import os
for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"): os.environ.setdefault(k, "1")
import shutil, subprocess, sys, tarfile, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parents[1]
WORK = Path(sys.argv[1] if len(sys.argv) > 1 else ROOT / "work").resolve()
LOC, ROB, SUM, EXT, V5, CHAIN, CONF = (ROOT / d for d in ("test_lambda2_msf", "robustesse", "temoin_somme_couts", "test_critere_externe", "complements_v5", "chaine_complete", "redaction_article1/confirmation"))
ROAD = ROOT / "test_donnees_reelles/tables"
ROAD8 = {f"road_v8_{d}": ROOT / "test_donnees_reelles/tables_v8" / d for d in ("A_2023_D4", "B_2023", "B_2024")}
TOLERANCE = {d: 1e-6 for d in ROAD8}     # AUC of lambda2: windows equal up to rounding can be ordered differently; elsewhere 1e-9


def run(script, *args):
    t = time.time(); log = WORK / f"log_{Path(script).stem}_{Path(str(args[0])).name}.txt"
    with open(log, "w") as f: code = subprocess.run([sys.executable, script, *map(str, args)], cwd=WORK, stdout=f, stderr=subprocess.STDOUT).returncode
    print(f"{script} {args[0]}: {'ok' if code == 0 else 'FAILED, see ' + str(log)} ({time.time() - t:.0f} s)", flush=True)
    if code: raise SystemExit(1)


def compare(new, ref):
    """Largest absolute difference between two CSV files; infinite if the layout or the text differs."""
    a, b = pd.read_csv(new), pd.read_csv(ref)
    if list(a) != list(b) or len(a) != len(b): return np.inf
    num = [c for c in a if pd.api.types.is_numeric_dtype(a[c]) and pd.api.types.is_numeric_dtype(b[c])]
    if not a.drop(columns=num).astype(str).equals(b.drop(columns=num).astype(str)): return np.inf
    x, y = a[num].astype(float).values, b[num].astype(float).values
    if (np.isnan(x) != np.isnan(y)).any(): return np.inf
    d = np.abs(np.where((x == y) | np.isnan(x), 0, x - y)); return d.max() if d.size else 0.0


def main():
    for d in ("confirm", "robust", "out/robust", "out/terms", "out/v5", "out/external", "out/road", "out/chain"): (WORK / d).mkdir(parents=True, exist_ok=True)
    for name, d in (("confirmatory_campaign", "confirm"), ("robustness", "robust")):
        with tarfile.open(ROOT / f"raw/{name}.tar.gz") as t: t.extractall(WORK / d, filter="data")
    for d in (LOC, ROB, SUM, EXT, V5, CHAIN):
        for p in (d / "code").iterdir():
            if p.suffix in (".py", ".json"): shutil.copy(p, WORK)
    for p in (ROOT / "test_donnees_reelles/code").glob("*.py"): shutil.copy(p, WORK)
    os.environ["TWO_STAGE"] = str(LOC / "code")
    for d, src in ROAD8.items():
        (WORK / "out" / d).mkdir(parents=True, exist_ok=True)
        for p in (*src.glob("windows_*.csv"), *src.glob("cases_*.csv")): shutil.copy(p, WORK / "out" / d)
    shutil.copy(CONF / "confirm.py", WORK); shutil.copy(EXT / "tables/repair_runs.csv", WORK / "out/external")
    run("score_terms.py", "confirm", "confirm.npz"); run("score_terms.py", "first", "first.npz")     # each uses 4 processes
    jobs = [("ceiling.py", "confirm", "out/robust/cause_reference.csv"), ("roc.py", "confirm", "out/robust"), ("analyze_robust.py", "robust/main", "out/robust"),
            ("driftfree.py", "robust/main", "out/terms"), ("confirm.py", "confirm", LOC / "tables/thresholds_max.json", "out/confirm"),
            ("roc_terms.py", "out/terms", "confirm.npz", "first.npz", "confirm"), ("analyze_v5.py", ROOT / "raw/calibration_v5.npz", "confirm.npz", "confirm", "out/v5"),
            ("ties_summary.py", V5 / "tables/repair_ties.csv", EXT / "tables/repair_runs.csv", "out/v5/repair_ties_summary.csv"),
            ("rgg_skew.py", EXT / "tables/repair_runs.csv", "out/v5/rgg_skew.csv"), ("analyze_external.py", "out/external"),
            ("day_bootstrap.py", ROAD, ROB / "tables/road_case_day.csv", "out/road/road_paired_by_day.csv"),
            ("road_day_intervals.py", ROAD / "localization_cases.csv", ROB / "tables/road_case_day.csv", "out/road/road_day_intervals.csv"),
            ("analyze_chain.py", ROOT / "raw/chaine_complete", "out/chain"), ("analyze_selectivity.py", ROOT / "raw/chaine_complete", "out/chain"), ("weak_events.py", "robust/main", "out/chain/chain_weak_events.csv"),
            *(("analyze_v8.py", f"out/{d}") for d in ROAD8)]
    with ThreadPoolExecutor(min(3, os.cpu_count() or 1)) as ex:
        for f in [ex.submit(run, *j) for j in jobs]: f.result()
    refs = {"robust": [ROB / "tables"], "terms": [SUM / "tables"], "v5": [V5 / "tables"], "confirm": [CONF], "external": [EXT / "tables"], "road": [ROB / "tables", SUM / "tables"], "chain": [CHAIN / "tables"], **{d: [src] for d, src in ROAD8.items()}}
    bad = n = 0; print("\nlargest difference with the stored table")
    for d, where in refs.items():
        for p in sorted((WORK / "out" / d).glob("*.csv")):
            r = next((w / p.name for w in where if (w / p.name).exists()), None)
            if p.name == "repair_runs.csv" or p.name.startswith(("windows_", "cases_")): continue
            if r is None: print(f"  no stored table for {d}/{p.name}"); bad += 1; continue
            x = compare(p, r); n += 1; bad += not x <= TOLERANCE.get(d, 1e-9); print(f"  {x:8.1e}  {r.relative_to(ROOT)}")
    print(f"\n{n} tables compared, {bad} problem(s)"); return int(bad > 0)


if __name__ == "__main__": sys.exit(main())
