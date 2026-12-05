"""Drift guard and automatic recalibration. No QPU, no key (Aer simulator with an injected error model)."""
from datetime import datetime, timedelta, timezone

import numpy as np
import pytest
from qiskit import QuantumCircuit

from thetaaware import calibration as C
from thetaaware import compiler as T
from thetaaware import drift as Dr
from thetaaware import recalibrate as R

T0 = datetime(2026, 12, 4, 21, 24, tzinfo=timezone.utc)


def pc(pair, at=T0, rzz=0.0013, cz=0.0021, alpha=0.2, rzz_date=None, cz_date=None):
    th = np.array([np.pi / 12, np.pi / 8, np.pi / 4])
    snap = {"rzz": rzz, "cz": cz, "rzz_date": (rzz_date or T0 - timedelta(hours=3)).isoformat(),
            "cz_date": (cz_date or T0 - timedelta(hours=4)).isoformat()}
    return C.PairCal(pair, th, np.full(3, 0.05), np.full(3, alpha), np.full(3, -0.1), th.copy(), np.full(3, rzz),
                     cz, "test", at.isoformat() if at else None, snap)


def cur(rzz=0.0013, cz=0.0021, rzz_date=None, cz_date=None):
    return {"rzz": rzz, "cz": cz, "rzz_date": (rzz_date or T0 - timedelta(hours=3)).isoformat(),
            "cz_date": (cz_date or T0 - timedelta(hours=4)).isoformat()}


def test_fresh_when_nothing_changed():
    cal = C.Calibration({(10, 11): pc((10, 11))})
    s = Dr.check(cal, {(10, 11): cur()}, now=T0 + timedelta(hours=2))
    assert s[(10, 11)].ok


@pytest.mark.parametrize("case", ["ibm_recal_rzz", "ibm_recal_cz", "rzz_jump", "too_old", "no_time", "missing"])
def test_stale_reasons(case):
    p = (10, 11)
    cal = C.Calibration({p: pc(p, at=None if case == "no_time" else T0)})
    c = {"ibm_recal_rzz": cur(rzz_date=T0 + timedelta(hours=4)), "ibm_recal_cz": cur(cz_date=T0 + timedelta(hours=1)),
         "rzz_jump": cur(rzz=0.0013 * 1.6)}.get(case, cur())
    now = T0 + timedelta(hours=30 if case == "too_old" else 5)
    s = Dr.check(cal, {} if case == "missing" else {p: c}, now=now)
    assert not s[p].ok and s[p].reasons


def test_reverse_order_lookup_and_small_change_ok():
    cal = C.Calibration({(10, 11): pc((10, 11))})
    s = Dr.check(cal, {(11, 10): cur(cz=0.0021 * 1.1)}, now=T0 + timedelta(hours=1))
    assert s[(10, 11)].ok


def test_guard_drops_stale_and_compiler_falls_back_to_plain_fractional():
    good, bad = (2, 3), (10, 11)
    cal = C.Calibration({good: pc(good, alpha=0.3), bad: pc(bad, alpha=0.3)})
    now = T0 + timedelta(hours=5)
    snap = {good: cur(cz=0.0024), bad: cur(rzz_date=T0 + timedelta(hours=4))}
    st = Dr.check(cal, snap, now=now)
    g = Dr.guard(cal, st, snap)
    assert list(g) == [good] and g[good].reported == pytest.approx(0.0024)
    assert Dr.stale(st) == [bad]
    qc = QuantumCircuit(12)
    qc.rzz(np.pi / 8, 2, 3); qc.rzz(np.pi / 8, 10, 11)
    _, rep = T.apply(qc, g, kappa=0.0)
    opt = {c.pair: c.option for c in rep.choices}
    assert opt[bad] == "frac"          # old correction NOT applied to the stale pair
    assert opt[good] != "frac"         # fresh pair still corrected (alpha 0.3 rad is large)


def test_groups_never_share_qubits():
    g = R.groups([(1, 2), (2, 3), (4, 5), (3, 4), (7, 8)])
    for grp in g:
        qs = [q for p in grp for q in p]
        assert len(qs) == len(set(qs))
    assert sorted(p for grp in g for p in grp) == sorted([(1, 2), (2, 3), (4, 5), (3, 4), (7, 8)])


def test_angles_for_circuit():
    qc = QuantumCircuit(4)
    qc.rzz(np.pi / 8, 0, 1); qc.rzz(-np.pi / 8, 1, 0); qc.rzz(np.pi / 4, 0, 1); qc.rzz(0.3, 2, 3)
    assert R.angles_for(qc, (0, 1)) == pytest.approx([np.pi / 8, np.pi / 4])
    assert len(R.angles_for(list(np.linspace(0.1, 1.5, 9)), max_n=4)) == 4
    assert R.angles_for([]) == pytest.approx(list(R.DEFAULT_ANGLES))


# injected per-logical-qubit errors (functions of theta); pair i = logical (2i, 2i+1) in its group
def _model(th, i):
    return 0.03 * np.sin(2 * th) + 0.01 * i, 0.12 * th - 0.05 + 0.02 * i, -0.08 * th + 0.02 - 0.01 * i


def _distort(qc):
    out = qc.copy_empty_like()
    for ins in qc.data:
        if ins.operation.name == "rzz":
            th = float(ins.operation.params[0]); a, b = ins.qubits
            i = qc.find_bit(a).index // 2
            d, al, be = _model(th, i)
            out.rzz(th + d, a, b); out.rz(al, a); out.rz(be, b)
        else:
            out.append(ins)
    return out


def test_recalibration_recovers_injected_errors():
    aer = pytest.importorskip("qiskit_aer")
    pairs = [(10, 11), (2, 3), (11, 12)]           # (11,12) shares qubit 11 -> second group
    ths = [np.pi / 12, np.pi / 4]
    circs, meta, lays = R.build(pairs, ths)
    assert len(circs) == 2 * 2 * 40 and len(R.groups(pairs)) == 2
    res = aer.AerSimulator(seed_simulator=7).run([_distort(c) for c in circs], shots=20000).result()
    fresh = R.analyze([res.get_counts(k) for k in range(len(circs))], meta)
    for gi, g in enumerate(R.groups(pairs)):
        for i, p in enumerate(g):
            for k, th in enumerate(ths):
                d, al, be = _model(th, i)
                assert fresh[p]["delta"][k] == pytest.approx(d, abs=0.01)
                assert fresh[p]["alpha"][k] == pytest.approx(al, abs=0.01)
                assert fresh[p]["beta"][k] == pytest.approx(be, abs=0.01)


def test_merge_makes_pair_fresh_and_roundtrips():
    p = (10, 11)
    old = C.Calibration({p: pc(p, at=T0 - timedelta(days=50))})
    later = T0 + timedelta(hours=6)
    snap = {p: cur(rzz=0.0014, cz=0.0019, rzz_date=T0 + timedelta(hours=4))}
    assert not Dr.check(old, snap, now=later)[p].ok
    fresh = {(11, 10): {"th": [np.pi / 8], "alpha": [0.01], "beta": [0.02], "delta": [0.003]}}
    new = R.merge(old, fresh, snap, measured_at=later)
    assert (10, 11) not in new and (11, 10) in new             # replaced, not duplicated
    assert Dr.check(new, snap, now=later + timedelta(minutes=5))[(11, 10)].ok
    back = C.Calibration.from_json(new.to_json())
    assert back[(11, 10)].measured_at == later.isoformat() and back[(11, 10)].ibm["cz"] == 0.0019
    assert back.get_pair(10, 11).alpha[0] == pytest.approx(0.02)  # oriented lookup swaps alpha/beta
