"""The echo options: X.X RZZ(t/2) X.X RZZ(t/2). No QPU, no key."""
import numpy as np
import pytest
from qiskit import QuantumCircuit
from qiskit.quantum_info import Operator

from thetaaware import calibration as C
from thetaaware import compiler as T

from test_compiler import ANGLES, CAL, PAIR, equal_up_to_phase, model_gate, one_gate, ref


@pytest.mark.parametrize("theta", ANGLES)
def test_echo_exact_ideal(theta):
    assert equal_up_to_phase(Operator(one_gate(theta, "echo")), Operator(ref(theta)))
    qc = one_gate(theta, "echo+pre", cal=CAL.get_pair(*PAIR))
    for ins in qc.data:
        if ins.operation.name == "rzz":
            assert -1e-12 <= float(ins.operation.params[0]) <= np.pi / 2 + 1e-12


@pytest.mark.parametrize("pair", list(CAL.keys()))
@pytest.mark.parametrize("theta", [np.pi / 24 * 2, np.pi / 24 * 5, -np.pi / 24 * 7, np.pi / 24 * 11, 2.5])
def test_echo_cancels_local_phases_without_knowing_them(pair, theta):
    """Under the measured model the echo leaves ONLY the ZZ over-rotation 2*delta(t/2): alpha, beta cancel exactly."""
    cal = CAL.get_pair(*pair)
    got = model_gate(one_gate(theta, "echo", cal=None), cal)   # the compiler used NO calibration
    tt, neg, flip = T.fold(theta)
    d = cal.at(tt / 2)["delta"]
    qe = QuantumCircuit(2)
    if flip:
        qe.rz(np.pi, 0); qe.rz(np.pi, 1)
    if neg: qe.x(0)
    qe.rzz(tt + 2 * d, 0, 1)
    if neg: qe.x(0)
    assert equal_up_to_phase(Operator(got), Operator(qe))
    if cal.pre_distort(tt / 2) is not None:
        full = model_gate(one_gate(theta, "echo+pre", cal=cal), cal)
        assert equal_up_to_phase(Operator(full), Operator(ref(theta)), tol=1e-6)


def test_echo_is_opt_in_and_fallback():
    qc = QuantumCircuit(2); qc.rzz(0.3, 0, 1)
    _, rep = T.apply(qc, C.Calibration())
    assert rep.choices[0].option == "frac"
    _, rep = T.apply(qc, C.Calibration(), fallback="echo")
    assert rep.choices[0].option == "echo"
    big = CAL.get_pair(*PAIR)
    costs = T.option_costs(big, np.pi / 12, m=12, kappa=0.5)
    assert "echo" not in costs and "echo+pre" not in costs


def test_echo_chosen_when_local_phases_dominate():
    c = CAL.get_pair(*PAIR)
    loc = C.PairCal((0, 1), c.th, c.delta * 0, c.alpha * 0 + 0.3, c.beta * 0 - 0.3, c.eps_th, c.eps * 0 + 1e-3, 5e-3, "t")
    # kappa = 1: the measured correction is assumed useless (e.g. a stale calibration), so the echo should win
    costs = T.option_costs(loc, np.pi / 4, m=4, kappa=1.0, allowed=T.OPTIONS_ECHO)
    assert T.choose(costs) == "echo"
    # a clean pair: one fractional gate is cheaper than the echo's two
    clean = C.PairCal((0, 1), c.th, c.delta * 0, c.alpha * 0, c.beta * 0, c.eps_th, c.eps * 0 + 1e-3, 5e-3, "t")
    assert T.choose(T.option_costs(clean, np.pi / 4, m=4, kappa=0.0, allowed=T.OPTIONS_ECHO)) == "frac"
