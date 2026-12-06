"""Simulation: does the echo (no calibration, no QPU seconds) help when the calibration is stale? MODEL OUTPUTS.

Real numbers, not invented ones:
  stale calibration  = what the compiler knew before: the 14 Oct E4 calibration of the 7 marrakesh pairs
  device ("truth")   = the 4 Dec E12 measurement of the same pairs (alpha, beta, delta at pi/12, pi/8, pi/4)
                       + IBM's reported rzz/cz errors of 4 Dec, + measured-size drift (sigma from E2 -> E8)
                       + 2.5e-4 error on every X/SX (so the echo's extra X gates are not free)
Circuits: LR-QAOA, Ising, random RZZ layers on a 6-qubit line whose 5 edges borrow 5 of the 7 real pairs.
Metric: state fidelity before measurement (strict). Limits: the E12 grid starts at pi/12, so the model is held
constant below it (the echo halves angles down to pi/48); 1q gates other than X/SX and readout are ideal.

Policies:
  qiskit_frac        every RZZ one fractional gate (Qiskit, fractional on)             0 s QPU
  qiskit_cz          every RZZ two CZ (Qiskit, fractional off)                          0 s
  theta_stale        theta-aware with the OLD Oct calibration (what happens without the guard)  0 s
  echo_all           guard + fallback echo: no calibration, every RZZ echoed            0 s
  theta_fresh        theta-aware with the fresh E12 calibration                         ~32 s per recalibration
  theta_fresh+echo   the same, echo allowed as an option                                ~32 s
"""
import json
from pathlib import Path

import numpy as np
from qiskit import QuantumCircuit
from qiskit.transpiler import CouplingMap

from thetaaware import calibration as C
from thetaaware import compiler as T
from thetaaware import device as D

import sys
HERE = Path(__file__).parent
TRUTH = sys.argv[1] if len(sys.argv) > 1 else "dec"   # dec: device = E12, stale cal = Oct E4; oct: roles swapped
N, INST, ONEQ = 6, 20, 2.5e-4
rng0 = np.random.default_rng(20261205)
e2 = json.loads((HERE / "calib_db7sns0r1c5c738l7vm0.json").read_text())["pairs"]
e8 = json.loads((HERE / "calib_marrakesh2.json").read_text())["pairs"]
SIGMA = float(np.median([abs(a - b) for k in e2 if k != "(93, 94)" for a, b in zip(e2[k]["delta"], e8[k]["delta"])]))

OLD = C.marrakesh_after_e4()
e12 = json.loads((HERE / "e12_dc9iur86hquc73a651ug.json").read_text())
NEW = C.Calibration()
for k, f in e12["calibration"].items():
    p = C.parse_pair(k); r = e12["reported"][k]; th = np.array(f["th"])
    NEW[p] = C.PairCal(p, th, np.array(f["delta"]), np.array(f["alpha"]), np.array(f["beta"]), th.copy(),
                       np.full(len(th), r["rzz"]), r["cz"], "E12")
if TRUTH == "oct":   # the device has the large October phases; the stale calibration is the December one
    OLD, NEW = NEW, C.Calibration({p: OLD.get_pair(*p) for p in NEW})
PAIRS = list(NEW)
CM = CouplingMap([(i, i + 1) for i in range(N - 1)] + [(i + 1, i) for i in range(N - 1)])
LAYOUT = list(range(N))


def line(cal, pairs):
    out = C.Calibration()
    for i, p in enumerate(pairs):
        c = cal.get_pair(*p)
        out[(i, i + 1)] = C.PairCal((i, i + 1), c.th, c.delta, c.alpha, c.beta, c.eps_th, c.eps, c.reported, c.source)
    return out


def circuit(family, layers, r):
    qc = QuantumCircuit(N); qc.h(range(N))
    for l in range(layers):
        for parity in (0, 1):
            for a in range(parity, N - 1, 2):
                th = ((l + 1) / layers * float(r.choice([0.5, 1.0])) if family == "lr_qaoa" else
                      0.35 if family == "ising" else float(r.uniform(np.pi / 24, np.pi / 2)))
                qc.rzz(th, a, a + 1)
        for q in range(N):
            qc.rx((1 - (l + 1) / layers) * 1.2 if family == "lr_qaoa" else 0.5 if family == "ising"
                  else float(r.uniform(0, np.pi)), q)
    return qc


POL = {  # name: (calibration source, policy, allowed, fallback)
    "qiskit_frac": (None, "frac", T.OPTIONS, "frac"),
    "qiskit_cz": (None, "cz", T.OPTIONS, "frac"),
    "theta_stale": ("old", "theta", T.OPTIONS, "frac"),
    "echo_all": (None, "theta", T.OPTIONS, "echo"),
    "theta_fresh": ("new", "theta", T.OPTIONS, "frac"),
    "theta_fresh+echo": ("new", "theta", T.OPTIONS_ECHO, "frac"),
}
rows = []
for family in ("lr_qaoa", "ising", "random"):
    for inst in range(INST):
        r = np.random.default_rng(int(rng0.integers(1 << 30)))
        qc = circuit(family, int(r.choice([2, 3, 4])), r)
        pairs = [PAIRS[k] for k in r.permutation(len(PAIRS))[:N - 1]]
        truth = D.drifted(line(NEW, pairs), SIGMA, np.random.default_rng(int(r.integers(1 << 30))))
        row = {"family": family, "pairs": [list(p) for p in pairs]}
        for name, (src, pol, allowed, fb) in POL.items():
            cal = C.Calibration() if src is None else line(OLD if src == "old" else NEW, pairs)
            out, rep = T.compile_circuit(qc, CM, LAYOUT, cal, policy=pol, allowed=allowed, fallback=fb)
            ops = out.count_ops()
            row[name] = D.state_fidelity(out, qc, truth, oneq_err=ONEQ)
            row["g2_" + name] = ops.get("rzz", 0) + ops.get("cz", 0)
            row["opt_" + name] = dict(rep.counts())
        rows.append(row)

print(f"device = {TRUTH} | drift sigma {SIGMA:.4f} rad | {len(rows)} circuits, 6 qubits | 1q error {ONEQ} | MODEL OUTPUTS")
summary = {}
for sel_name, sel in (("all", lambda x: True), ("lr_qaoa", lambda x: x["family"] == "lr_qaoa"),
                      ("ising", lambda x: x["family"] == "ising"), ("random", lambda x: x["family"] == "random")):
    rs = [x for x in rows if sel(x)]
    base = np.array([1 - x["qiskit_frac"] for x in rs])
    print(f"\n== {sel_name} (n={len(rs)})")
    summary[sel_name] = {}
    for name in POL:
        err = np.array([1 - x[name] for x in rs]); g2 = np.mean([x["g2_" + name] for x in rs])
        better = np.mean(err < base - 1e-9)
        summary[sel_name][name] = dict(err=float(err.mean()), g2=float(g2), vs_frac=float(1 - err.mean() / base.mean()),
                                       better_than_frac=float(better))
        print(f"   {name:17s} errors {err.mean():.4f}  vs Qiskit-frac {100 * (1 - err.mean() / base.mean()):+6.1f}%  "
              f"better in {100 * better:3.0f}%  2q gates {g2:5.1f}")
ch = {}
for x in rows:
    for k, v in x["opt_theta_fresh+echo"].items():
        ch[k] = ch.get(k, 0) + v
print("\ntheta_fresh+echo choices:", ch)
(HERE / f"echo_benchmark_{TRUTH}.json").write_text(json.dumps({"note": "simulation; truth = E12 measurement + drift; not hardware data",
                                                      "sigma": SIGMA, "oneq_err": ONEQ, "summary": summary,
                                                      "fresh_echo_choices": ch, "rows": rows}, indent=1))
