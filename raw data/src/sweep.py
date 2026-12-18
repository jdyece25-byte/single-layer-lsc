"""Explicit 219-start sweep. A transaction stores one complete target at a time."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
import hashlib
import json
from math import isclose, isfinite
import sqlite3
from collections import deque

from starts import ROOT, INPUT, COUNT, SOBOL, write

GAINS = (8, 1, 2, 4, 16, 32, 64)
THICKNESS = (10, 15, 20, 25, 30)  # units of 0.01 cm
YIELDS = range(90, 0, -10)
PERCENT = range(10, 91, 5)
AXES = ("SWA", "AVT")
COLUMNS = ["G", "thickness_cm", "Q", "mask", "axis", "target_pct"]
SECTIONS = ("ideal", "ere", "kmap", "all", "test", "figure6", "iv")


def targets(section):
    # mask bit 0 means ERE=1%; bits 1,2 enable Rs,Rsh. n is fixed at one.
    devices = []
    if section == "iv":
        return [(g, .10/g, .9, m, a, p) for g in (8, 64) for m in (0, 2)
                for p in PERCENT for a in AXES]
    if section == "figure6":
        return [(8, .10, .9, 0, a, p) for p in PERCENT for a in AXES]
    if section == "test":
        return [(8, .10, .9, m, a, 40) for m in (0, 7) for a in AXES]
    for mask, name in [(0, "ideal"), (7, "ere")]:
        if section in (name, "all"):
            devices.extend((g, t / 100, q / 100, mask)
                           for g in GAINS for t in (THICKNESS if g == 8 else (10,)) for q in YIELDS)
    if section in ("kmap", "all"):
        # For 'all', cases 0 and 7 already occur in the two PV sweeps.
        masks = range(1, 7) if section == "all" else range(8)
        devices.extend((g, .10, .9, m) for g in GAINS for m in masks)
    cases = [(*d, axis, p) for d in devices for p in PERCENT for axis in AXES]
    expected = dict(ideal=99, ere=99, kmap=56, all=240)[section] * 34
    if len(cases) != expected or len(set(cases)) != expected:
        raise RuntimeError("Incorrect target grid")
    return cases


def fingerprint():
    files = [*sorted(INPUT.glob("*.*")), ROOT/"run.py", *sorted((ROOT/"src").glob("*.py")),
             *sorted((ROOT/"src/model").glob("*.*"))]
    digest = hashlib.sha256()
    for p in files:
        digest.update(p.name.encode())
        digest.update(p.read_bytes())
    return digest.hexdigest()


def device_best(winners, solver):
    """Figure 4 final comparison, followed by a Figure 3 forward evaluation."""
    expected = {(axis, pct) for axis in AXES for pct in PERCENT}
    for device, grid in winners.items():
        if set(grid) != expected:
            raise ValueError(f"Incomplete SWA/AVT grid for {device}")
        axis, pct = max(grid, key=lambda key: grid[key]["pce"])
        best = grid[axis, pct]
        g, t, q, mask = device
        args = (g, t, q, pct / 100, mask, axis == "AVT")
        checked, _, _, _ = solver.evaluate(args, best["parameters"], limit=0)
        if not isclose(checked["pce"], best["pce"], abs_tol=1e-7, rel_tol=1e-8):
            raise ArithmeticError(f"Forward PCE mismatch for {device}")
        yield [*device, axis, pct, best["pce"], best["rank"], best["source"],
               best["stationary"], best["log_amplitude"], *best["parameters"]]


def run(section, workers, folder, x, solver):
    signature = fingerprint()
    cases = targets(section)
    summary = []
    winners = {}
    fields = ["Eg", "SWA", "AVT", "OI", "jph", "j0", "j1sun"]
    header = COLUMNS + ["starts", "stationary", "best_rank", "best_source", "best_stationary", "best_pce_pct",
                        "best_stationary_pce_pct"] + fields
    with closing(sqlite3.connect(folder/"starts.sqlite")) as db, ThreadPoolExecutor(workers) as pool:
        db.execute("CREATE TABLE IF NOT EXISTS run (id INTEGER PRIMARY KEY, sha TEXT)")
        db.execute("CREATE TABLE IF NOT EXISTS results (target TEXT PRIMARY KEY, endpoints TEXT)")
        with db:
            db.execute("INSERT OR IGNORE INTO run VALUES(1,?)", (signature,))
        if db.execute("SELECT sha FROM run WHERE id=1").fetchone() != (signature,):
            raise RuntimeError("Code or inputs changed. Use a fresh --out directory.")
        stored_keys = {k for k, in db.execute("SELECT target FROM results")}
        def optimize(case,rank):
            g,t,q,mask,axis,pct=case
            try:
                row,state,_,_=solver.evaluate((g,t,q,pct/100,mask,axis=="AVT"),x[rank],limit=320)
            except ArithmeticError as exc:
                raise ArithmeticError(f"{case}, start {rank}") from exc
            return dict(rank=rank,source="Sobol" if rank<SOBOL else "FC3",candidate=rank,parameters=state.tolist(),**row)
        # Queue multiple targets so slow starts never stall the other cores.
        pending=deque()
        def commit(case,jobs):
            g,t,q,mask,axis,pct=case
            key=json.dumps(case)
            if jobs is None:
                rows=json.loads(db.execute("SELECT endpoints FROM results WHERE target=?",(key,)).fetchone()[0])
            else:
                rows=[f.result() for f in jobs]
            if ([r["rank"] for r in rows] != list(range(COUNT)) or
                    any(not (0 <= r["pce"] < 100 and abs(r[axis]-pct/100) < 1e-7)
                        or len(r["parameters"]) != 15 or not all(map(isfinite, r["parameters"]))
                        for r in rows)):
                raise RuntimeError(f"Incomplete or invalid target {case}")
            if jobs is not None:
                with db:
                    db.execute("INSERT INTO results VALUES(?,?)",(key,json.dumps(rows,allow_nan=False)))
            best = max(rows, key=lambda r:r["pce"])
            winners.setdefault(case[:4], {})[axis, pct] = best
            summary.append([*case, COUNT, sum(r["stationary"] for r in rows), best["rank"],
                            best["source"], best["stationary"], best["pce"],
                            max((r["pce"] for r in rows if r["stationary"]), default=""),
                            *(best[k] for k in fields)])
            if len(summary) % 34 == 0 or len(summary) == len(cases):
                print(section, len(summary), "/", len(cases), flush=True)
        for case in cases:
            if (folder/"STOP").exists():
                raise SystemExit("Paused before next target")
            jobs=None if json.dumps(case) in stored_keys else [pool.submit(optimize,case,i) for i in range(COUNT)]
            pending.append((case,jobs))
            if len(pending)>=5:
                commit(*pending.popleft())
        while pending:
            commit(*pending.popleft())
    write(folder / (section+".csv"), header, summary)
    if section != "test":  # The four test cases do not cover both full sweeps.
        columns = COLUMNS + ["best_pce_pct", "best_rank", "best_source", "best_stationary",
                             "log_amplitude", *[f"x{i}" for i in range(14)], "Eg"]
        write(folder / (section+"-best.csv"), columns, list(device_best(winners, solver)))
    print(folder / (section+".csv"))
