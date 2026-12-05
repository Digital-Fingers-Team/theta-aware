"""Drift guard: notice when a stored calibration no longer describes the hardware.

Why: E11 showed a 7-week-old correction is HARMFUL (-0.094 vs no correction) while a fresh one helps
(+0.082); E8 showed the coherent errors stable for about 1 h. IBM recalibrates its gates about once a
day and stamps each gate_error with the time it did so (BackendProperties). When IBM recalibrates the
rzz pulse of a pair, the angle-dependent error we measured on the old pulse may be gone or different.

A pair's measured model is trusted only while ALL hold:
  1. IBM has not recalibrated that pair's rzz (or cz) gate since we measured it;
  2. IBM's reported rzz/cz error has not moved by more than REL_CHANGE from our snapshot;
  3. our measurement is younger than MAX_AGE_H hours.
A pair that fails is dropped from the calibration the compiler sees, so its gates fall back to plain
fractional RZZ (Qiskit's default) instead of an old correction, and it is listed for recalibration
(recalibrate.py). Checking costs no QPU time: it only reads IBM's published properties.
"""
from __future__ import annotations

from dataclasses import dataclass, field, replace
from datetime import datetime, timezone

from .calibration import Calibration

MAX_AGE_H = 24.0
REL_CHANGE = 0.25


def _t(x) -> datetime | None:
    if x is None:
        return None
    if isinstance(x, datetime):
        d = x
    else:
        d = datetime.fromisoformat(str(x).replace("Z", "+00:00"))
    return d if d.tzinfo else d.replace(tzinfo=timezone.utc)


def ibm_snapshot(backend, pairs) -> dict:
    """{(a, b): {"rzz": err, "cz": err, "rzz_date": iso, "cz_date": iso}} from IBM's current properties (free)."""
    props = backend.properties()
    want = {tuple(sorted(p)): tuple(p) for p in pairs}
    out = {p: {} for p in want.values()}
    for gp in props.gates:
        if gp.gate in ("rzz", "cz") and len(gp.qubits) == 2 and tuple(sorted(gp.qubits)) in want:
            p = want[tuple(sorted(gp.qubits))]
            for x in gp.parameters:
                if x.name == "gate_error":
                    out[p][gp.gate] = float(x.value)
                    out[p][gp.gate + "_date"] = _t(x.date).isoformat()
    return out


@dataclass
class Status:
    pair: tuple[int, int]
    ok: bool
    reasons: list = field(default_factory=list)
    age_h: float | None = None


def check(cal: Calibration, current: dict, now: datetime | None = None, max_age_h: float = MAX_AGE_H,
          rel_change: float = REL_CHANGE) -> dict:
    """Status of every calibrated pair against IBM's current snapshot (from ibm_snapshot)."""
    now = _t(now) or datetime.now(timezone.utc)
    out = {}
    for p, pc in cal.items():
        why, age = [], None
        cur = current.get(p) or current.get(p[::-1])
        at = _t(pc.measured_at)
        if at is None:
            why.append("no measurement time (old calibration file)")
        else:
            age = (now - at).total_seconds() / 3600
            if age > max_age_h:
                why.append(f"measured {age:.1f} h ago (> {max_age_h:g} h)")
        if cur is None:
            why.append("IBM has no current data for this pair")
        else:
            for g in ("rzz", "cz"):
                d = _t(cur.get(g + "_date"))
                if at is not None and d is not None and d > at:
                    why.append(f"IBM recalibrated {g} at {d:%Y-%m-%d %H:%M} UTC, after our measurement")
                old = (pc.ibm or {}).get(g)
                new = cur.get(g)
                if old and new and abs(new - old) / old > rel_change:
                    why.append(f"IBM {g} error {old:.4f} -> {new:.4f} ({(new - old) / old:+.0%})")
        out[p] = Status(p, not why, why, age)
    return out


def guard(cal: Calibration, statuses: dict, current: dict | None = None) -> Calibration:
    """The calibration the compiler may trust: only pairs whose status is ok, with `reported` (the CZ cost)
    refreshed to IBM's current number. Stale pairs are left out, so the compiler uses plain fractional gates."""
    out = Calibration()
    for p, pc in cal.items():
        if not statuses[p].ok:
            continue
        cur = (current or {}).get(p) or (current or {}).get(p[::-1]) or {}
        out[p] = replace(pc, reported=float(cur.get("cz", pc.reported)))
    return out


def stale(statuses: dict) -> list:
    return [p for p, s in statuses.items() if not s.ok]


def report(statuses: dict) -> str:
    lines = []
    for p, s in statuses.items():
        tag = "FRESH" if s.ok else "STALE"
        age = "" if s.age_h is None else f" ({s.age_h:.1f} h old)"
        lines.append(f"  {str(p):10s} {tag}{age}" + ("" if s.ok else ": " + "; ".join(s.reasons)))
    return "\n".join(lines)
