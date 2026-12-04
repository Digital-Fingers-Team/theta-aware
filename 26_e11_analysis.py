"""E11 analysis for the paper and the site: drift of alpha, beta, delta since 14 Oct, and the four-variant test.
Writes e11_summary.json and figures/fig9_e11.png. No QPU. --reported also logs in (no job) and stores IBM's
currently reported RZZ/CZ errors for the 7 pairs, next to what IBM reported on 14 Oct (E2 file)."""
import argparse, json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats

H = Path(__file__).parent
E = json.load(open(H / "e11_dc9gja4o36ts73d2khag.json"))
OLD = json.load(open(H / "round2_db7t6ier6oqs738898ig.json"))["calibration"]
PAIRS = [tuple(p) for p in E["pairs"]]; VAR = ("raw", "local_old", "local_new", "cz"); JS = (2, 3); P = len(PAIRS)
ap = argparse.ArgumentParser(); ap.add_argument("--reported", action="store_true"); args = ap.parse_args()

def pid(cnt, i, ideal):
    t = sum(cnt.values()); return sum(v for k, v in cnt.items() if k[::-1][2 * i] + k[::-1][2 * i + 1] == ideal) / t
def tget(j, mult, v):
    return E["test_counts"][next(k for k, m in enumerate(E["test_meta"]) if m["j"] == j and m["mult"] == mult and m["variant"] == v)]

# success[pair][case] per variant; cases = (j, mult)
S = {v: np.array([[pid(tget(j, m, v), i, "11" if m == 1 else "00") for j in JS for m in (1, 2)] for i in range(P)]) for v in VAR}
rng = np.random.default_rng(20261204)
boot = rng.integers(0, P, size=(10000, P))
res = {}
for v in VAR:
    r = {"mean": float(S[v].mean()), "per_pair": S[v].mean(1).tolist()}
    if v != "raw":
        d = S[v] - S["raw"]; dp = d.mean(1)
        r.update(mean_gain=float(d.mean()), ci=np.percentile(dp[boot].mean(1), [2.5, 97.5]).tolist(),
                 p=float(stats.wilcoxon(S[v].ravel(), S["raw"].ravel(), alternative="greater").pvalue),
                 better=int((d > 0).sum()), worse=int((d < 0).sum()), n=int(d.size))
    res[v] = r
best = np.array([[max(VAR[1:], key=lambda v: S[v][i, c]) for c in range(4)] for i in range(P)])

drift = []
for i, pr in enumerate(PAIRS):
    o, n = OLD[str(pr)], E["calibration"][str(pr)]
    for k, j in enumerate(JS):
        th = j * np.pi / 24; ko = int(np.argmin(abs(np.array(o["th"]) - th)))
        old = {"alpha": o["alpha"][ko], "beta": o["beta"][ko], "delta": o["eff"][ko] - o["th"][ko]}
        new = {"alpha": n["alpha"][k], "beta": n["beta"][k], "delta": n["delta"][k]}
        drift.append({"pair": list(pr), "j": j, "old": old, "new": new,
                      "max_old": max(abs(x) for x in old.values()), "max_new": max(abs(x) for x in new.values()),
                      "max_change": max(abs(new[q] - old[q]) for q in old)})
out = {"calib_job": E["calib_job"], "test_job": E["test_job"], "finished": E["finished"], "qpu_s": E["usage"],
       "days_since_e4": 51, "variants": res, "drift": drift,
       "best_variant_counts": {v: int((best == v).sum()) for v in VAR[1:]},
       "pairs": [list(p) for p in PAIRS]}
prev = json.loads((H / "e11_summary.json").read_text()) if (H / "e11_summary.json").exists() else {}
if args.reported:
    from qiskit_ibm_runtime import QiskitRuntimeService
    from ibm_account import KEY_FILE, CRN
    b = QiskitRuntimeService(channel="ibm_quantum_platform", token=(H / KEY_FILE).read_text().strip(),
                             instance=CRN).backend("ibm_marrakesh", use_fractional_gates=True)
    t = b.target
    def err(g, pr):
        x = t[g].get(pr) or t[g].get(pr[::-1]); return None if x is None else x.error
    oct_rep = json.load(open(H / "confirm_db7sns0r1c5c738l7vm0.json")).get("reported_rzz_error", {})
    out["reported"] = {"published": str(b.properties().last_update_date),
                       "pairs": {str(pr): {"rzz": err("rzz", pr), "cz": err("cz", pr)} for pr in PAIRS},
                       "oct_rzz_E2_file": {k: v for k, v in oct_rep.items() if any(k == str(pr) or k == str(pr[::-1]) for pr in PAIRS)}}
elif "reported" in prev:
    out["reported"] = prev["reported"]
(H / "e11_summary.json").write_text(json.dumps(out, indent=1))

# ---- figure ----
GREY, BLUE, GREEN, ORANGE, INK = "#8a8984", "#2a78d6", "#2f9e6e", "#d9822b", "#0b0b0b"
plt.rcParams.update({"font.size": 8.5, "axes.spines.top": False, "axes.spines.right": False, "font.family": "DejaVu Sans",
                     "axes.edgecolor": "#55544f", "axes.linewidth": 0.7, "legend.frameon": False, "figure.dpi": 200})
fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.2, 2.7), gridspec_kw={"width_ratios": [1, 1.35]})
lab = [f"({a},{b})" for a, b in PAIRS]; x = np.arange(P)
mo = [max(d["max_old"] for d in drift if tuple(d["pair"]) == pr) for pr in PAIRS]
mn = [max(d["max_new"] for d in drift if tuple(d["pair"]) == pr) for pr in PAIRS]
a1.bar(x - .2, mo, .4, color=GREY, label="14 Oct"); a1.bar(x + .2, mn, .4, color=BLUE, label="4 Dec")
a1.set_xticks(x, lab, rotation=45, ha="right", fontsize=7); a1.set_ylabel("largest coherent error (rad/gate)")
a1.set_title("a. Coherent errors moved between pairs", fontsize=8.5, loc="left"); a1.legend(fontsize=7)
cols = {"raw": GREY, "local_old": ORANGE, "local_new": BLUE, "cz": GREEN}
names = {"raw": "no correction", "local_old": "14 Oct correction", "local_new": "fresh correction", "cz": "2-CZ"}
for k, v in enumerate(VAR):
    a2.bar(x + (k - 1.5) * .2, res[v]["per_pair"], .2, color=cols[v], label=f"{names[v]} ({res[v]['mean']:.2f})")
a2.set_xticks(x, lab, rotation=45, ha="right", fontsize=7); a2.set_ylabel("mean success (4 cases)"); a2.set_ylim(0, 1.32); a2.set_yticks(np.arange(0, 1.01, .2))
a2.set_title("b. Success on 4 Dec, by method (mean)", fontsize=8.5, loc="left"); a2.legend(fontsize=6.5, ncol=2, loc="upper left")
fig.tight_layout(); fig.savefig(H / "figures" / "fig9_e11.png"); plt.close(fig)
print(json.dumps({v: {k: r[k] for k in r if k != "per_pair"} for v, r in res.items()}, indent=1))
print("best:", out["best_variant_counts"]); print("reported:", json.dumps(out.get("reported"), indent=1))
