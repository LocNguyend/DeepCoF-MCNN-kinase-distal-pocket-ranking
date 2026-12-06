"""E-schedule: list every run of the experimental design (11_experimental_design.md, version 4) and fix a random order inside each block.
A run = one arm trained (or fitted, or only evaluated) for one outer fold. Blocks = (phase, outer fold): inside a block the order of
the arms is a seeded random permutation, so no arm is always run first or last (GPU warm-up, cache state, time of day).
Writes experiments/run_schedule.csv and prints counts. Standard library only; deterministic for the recorded Python version.
Run: python -I -X utf8 e_schedule.py
Nothing here runs a model: status is 'not run' for every row.
Version 5 (2026-11-24): the noise, shuffle and off controls (randX, shufX, offX) and the amino-acid floor BL-AA are not in the plan. Version 4: graph attention, the 2^3 factorial and AlloSet (archived in archive_alloset_2026-11-24/) are not in the plan; E0..E5."""
import csv, os, random
from collections import Counter

SEED = 2026
FOLDS = [str(i) for i in range(5)]
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "experiments")

# name, kind (train | rule | eval | zero-train), phase, needs, experiments, conditional
# E0 floor and baseline; E1 S (s and z summary of Boltz-2); E2 Q (M fragments); E3 G (geometry);
# E4 M ladder (conditional); E5 3D source AlphaFold DB (conditional)
ARMS = [
    ("Main-noSGQ", "train", 0, "ESM-2", "E0,E1,E2,E3", False),
    ("Main-noGQ", "train", 1, "ESM-2 + S", "E1", False),
    ("Main-noSQ", "train", 1, "ESM-2 + G", "E3", False),
    ("Main-noSG", "train", 2, "ESM-2 + Q", "E2", False),
    ("Main", "train", 2, "ESM-2 + S + G + Q", "E1,E2,E3,E4,E5", False),
    ("Main-Qc0only", "train", 2, "Main, Q from the no-ADP condition only", "E2", False),
    ("Main-Qc1only", "train", 2, "Main, Q from the ADP condition only", "E2", False),
    ("Map-c0", "zero-train", 2, "Q map, no ADP, no training", "E2", False),
    ("Map-c1", "zero-train", 2, "Q map, ADP, no training", "E2", False),
    ("Main-M1a", "train", 3, "Q from 1 fragment, draw a", "E4", True),
    ("Main-M1b", "train", 3, "Q from 1 fragment, draw b", "E4", True),
    ("Main-M1c", "train", 3, "Q from 1 fragment, draw c", "E4", True),
    ("Main-M2a", "train", 3, "Q from 2 fragments, draw a", "E4", True),
    ("Main-M2b", "train", 3, "Q from 2 fragments, draw b", "E4", True),
    ("Main-M2c", "train", 3, "Q from 2 fragments, draw c", "E4", True),
    ("Main-M10", "train", 3, "Q from 10 fragments", "E4", True),
    ("Main-AFDB", "train", 3, "Main, G from AlphaFold DB structures", "E5", True),
]

rows = []
def add(block, fold, phase):
    rng = random.Random(f"{SEED}-{phase}-{fold}")
    rng.shuffle(block)
    for order, item in enumerate(block, 1):
        name, kind, ph, needs, exps, cond = item
        rows.append({"run_id": f"{name}@f{fold}", "arm": name, "kind": kind, "phase": ph,
                     "fold": fold, "seed": SEED if kind == "train" else "", "order_in_block": order, "needs": needs,
                     "experiments": exps, "conditional": cond, "status": "not run"})

for phase in sorted({a[2] for a in ARMS}):
    for fold in FOLDS:
        add([a for a in ARMS if a[2] == phase], fold, phase)

os.makedirs(OUT, exist_ok=True)
with open(os.path.join(OUT, "run_schedule.csv"), "w", encoding="utf-8", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

print("runs", len(rows), "arms", len(ARMS))
for ph in sorted({r["phase"] for r in rows}):
    c = Counter(r["kind"] for r in rows if r["phase"] == ph)
    print(f"phase {ph}:", dict(c), "conditional" if any(r["conditional"] for r in rows if r["phase"] == ph) else "")
print("trainings core (phase 0 to 2):", sum(1 for r in rows if r["kind"] == "train" and r["phase"] <= 2),
      "| conditional (phase 3):", sum(1 for r in rows if r["kind"] == "train" and r["phase"] == 3),
      "| rule fits:", sum(1 for r in rows if r["kind"] == "rule"))
assert len({r["run_id"] for r in rows}) == len(rows)
