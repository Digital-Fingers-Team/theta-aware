"""Recalibrate only the stale pairs: re-measure alpha, beta, delta (the coherent errors that drift) with the
E4/E11/E12 method, then merge into the stored calibration with a fresh time stamp and IBM snapshot.

Method (per angle theta, per pair, all pairs in parallel when they share no qubit):
  control in |0> or |1>, target in |+>, n = 1, 2, 4, 8, 16 repetitions of RZZ(theta), target measured in
  X and Y. Sum of the two control phases -> local phase of the target (alpha or beta); difference -> the
  effective ZZ angle theta + delta. Phases are unwrapped across n (phase amplification).
Cost: 40 circuits per angle (per group of disjoint pairs) at ~0.27 s per 1000-shot circuit, so about
11 s per angle for any number of disjoint pairs. Nothing is sent unless the caller asks (submit=True).
"""
from __future__ import annotations

from dataclasses import replace
from datetime import datetime, timezone

import numpy as np
from qiskit import ClassicalRegister, QuantumCircuit, QuantumRegister

from .calibration import Calibration, PairCal
from .compiler import fold

NS = (1, 2, 4, 8, 16)
SEC_PER_KSHOT = 0.27
DEFAULT_ANGLES = (np.pi / 12, np.pi / 8, np.pi / 4)


def wrap(x):
    return (x + np.pi) % (2 * np.pi) - np.pi


def groups(pairs) -> list:
    """Split pairs into groups with no shared qubit (each group runs in parallel inside one circuit)."""
    out = []
    for p in pairs:
        for g in out:
            if not {q for x in g for q in x} & set(p):
                g.append(tuple(p)); break
        else:
            out.append([tuple(p)])
    return out


def angles_for(circuit_or_thetas, pair=None, max_n: int = 4) -> list:
    """Angles to calibrate: the distinct folded angles a circuit uses on `pair` (or a list of thetas);
    if more than max_n, max_n evenly spaced points spanning them; DEFAULT_ANGLES if none."""
    if isinstance(circuit_or_thetas, QuantumCircuit):
        idx = {q: i for i, q in enumerate(circuit_or_thetas.qubits)}
        th = [float(i.operation.params[0]) for i in circuit_or_thetas.data if i.operation.name == "rzz"
              and (pair is None or {idx[q] for q in i.qubits} == set(pair))]
    else:
        th = list(circuit_or_thetas)
    t = sorted({round(fold(x)[0], 9) for x in th} - {0.0})
    if not t:
        return list(DEFAULT_ANGLES)
    if len(t) > max_n:
        t = list(np.linspace(t[0], t[-1], max_n))
    return t


def _circ(group, theta, n, orient, ctrl, basis):
    P = len(group)
    qc = QuantumCircuit(QuantumRegister(2 * P), ClassicalRegister(2 * P, "c"))
    for i in range(P):
        c, t = (2 * i, 2 * i + 1) if orient == 0 else (2 * i + 1, 2 * i)
        if ctrl:
            qc.x(c)
        qc.h(t)
    qc.barrier()
    for _ in range(n):
        for i in range(P):
            qc.rzz(theta, 2 * i, 2 * i + 1)
        qc.barrier()
    for i in range(P):
        t = 2 * i + 1 if orient == 0 else 2 * i
        if basis == "Y":
            qc.sdg(t)
        qc.h(t)
    qc.measure(range(2 * P), range(2 * P))
    return qc


def build(pairs, thetas, ns=NS):
    """Circuits (logical; qubit 2i, 2i+1 = pair i of its group), their metadata and per-circuit layouts."""
    circs, meta, layouts = [], [], []
    for gi, g in enumerate(groups(pairs)):
        lay = [q for p in g for q in p]
        for th in thetas:
            for n in ns:
                for o in (0, 1):
                    for c in (0, 1):
                        for b in ("X", "Y"):
                            circs.append(_circ(g, th, n, o, c, b)); layouts.append(lay)
                            meta.append({"group": gi, "pairs": [list(p) for p in g], "theta": float(th), "n": n,
                                         "orient": o, "ctrl": c, "basis": b})
    return circs, meta, layouts


def seconds(n_circuits: int, shots: int = 1000) -> float:
    return SEC_PER_KSHOT * n_circuits * shots / 1000


def _ev(cnt, q):
    t = sum(cnt.values())
    z = sum(v for k, v in cnt.items() if k.replace(" ", "")[::-1][q] == "0")
    return (2 * z - t) / t


def _unwrap(meas, ns, prior):
    est = prior
    for n, mv in zip(ns, meas):
        pred = 2 * n * est
        est = (pred + wrap(mv - pred)) / (2 * n)
    return est


def analyze(counts, meta, ns=NS) -> dict:
    """{(a, b): {"th": [...], "alpha": [...], "beta": [...], "delta": [...]}} from the counts of build()."""
    look = {(m["group"], m["theta"], m["n"], m["orient"], m["ctrl"], m["basis"]): k for k, m in enumerate(meta)}
    out = {}
    for gi in sorted({m["group"] for m in meta}):
        g = [tuple(p) for p in next(m["pairs"] for m in meta if m["group"] == gi)]
        ths = sorted({m["theta"] for m in meta if m["group"] == gi})
        for i, p in enumerate(g):
            loc, tot = {0: [], 1: []}, {0: [], 1: []}
            for th in ths:
                for o in (0, 1):
                    q = 2 * i + 1 if o == 0 else 2 * i
                    s_m, d_m = [], []
                    for n in ns:
                        ph = [np.arctan2(_ev(counts[look[(gi, th, n, o, c, "Y")]], q),
                                         _ev(counts[look[(gi, th, n, o, c, "X")]], q)) for c in (0, 1)]
                        s_m.append(wrap(ph[0] + ph[1])); d_m.append(wrap(ph[0] - ph[1]))
                    loc[o].append(_unwrap(s_m, ns, 0.0)); tot[o].append(_unwrap(d_m, ns, th))
            eff = (np.array(tot[0]) + np.array(tot[1])) / 2
            # orient 0 measures pair[1] (beta), orient 1 measures pair[0] (alpha)
            out[p] = {"th": ths, "alpha": loc[1], "beta": loc[0], "delta": (eff - np.array(ths)).tolist()}
    return out


def merge(old: Calibration, fresh: dict, snapshot: dict, measured_at=None, source: str = "") -> Calibration:
    """Old calibration with the fresh pairs replaced. eps(theta) is kept from the old model when there is one
    (it is not re-measured here: a mirror sweep costs ~80 s); otherwise IBM's current rzz error, flat in theta."""
    at = (measured_at or datetime.now(timezone.utc)).isoformat() if not isinstance(measured_at, str) else measured_at
    out = Calibration(old)
    for p, f in fresh.items():
        th = np.array(f["th"], float)
        snap = snapshot.get(p) or snapshot.get(p[::-1]) or {}
        prev = old.get_pair(*p)
        if prev is not None:
            eps_th, eps = prev.eps_th, prev.eps
        else:
            eps_th, eps = th.copy(), np.full(len(th), float(snap.get("rzz", 0.0)))
        rep = float(snap.get("cz", prev.reported if prev else 0.0))
        for k in [k for k in out if set(k) == set(p)]:
            del out[k]
        out[p] = PairCal(p, th, np.array(f["delta"], float), np.array(f["alpha"], float), np.array(f["beta"], float),
                         np.array(eps_th, float), np.array(eps, float), rep, source or "auto recalibration",
                         at, dict(snap))
    return out


def run(backend, circs, meta, layouts, shots: int = 1000, submit: bool = False, min_quota: float = 60,
        service=None, sampler_factory=None):
    """Transpile and check every circuit (only rzz as two-qubit gate, right count); submit only if asked.
    Returns (job_id, counts) or None for a dry run."""
    from qiskit import transpile
    isa = []
    for qc, m, lay in zip(circs, meta, layouts):
        t = transpile(qc, backend, initial_layout=lay, optimization_level=0)
        ops = t.count_ops()
        if ops.get("rzz", 0) != len(m["pairs"]) * m["n"] or any(g in ops for g in ("cz", "ecr", "cx")):
            raise RuntimeError(f"transpile check failed: {m} {dict(ops)}")
        isa.append(t)
    if not submit:
        return None
    if service is not None:
        left = service.usage().get("usage_remaining_seconds")
        if left is not None and left < max(min_quota, seconds(len(isa), shots) * 1.5):
            raise RuntimeError(f"only {left} s of QPU quota left")
    if sampler_factory is None:
        from qiskit_ibm_runtime import SamplerV2
        sampler_factory = SamplerV2
    job = sampler_factory(backend).run(isa, shots=shots)
    r = job.result()
    return job.job_id(), [x.data.c.get_counts() for x in r]
