"""Figure 10 (E12, the compiler live on hardware) from e12_dc9iur86hquc73a651ug.json. No QPU."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

H = Path(__file__).parent
E = json.load(open(H / "e12_dc9iur86hquc73a651ug.json"))
S = {k: np.array(v) for k, v in E["success"].items()}
PAIRS = [tuple(p) for p in E["pairs"]]; P = len(PAIRS)
GREY, BLUE, GREEN = "#8a8984", "#2a78d6", "#2f9e6e"
plt.rcParams.update({"font.size": 8.5, "axes.spines.top": False, "axes.spines.right": False, "font.family": "DejaVu Sans",
                     "axes.edgecolor": "#55544f", "axes.linewidth": 0.7, "legend.frameon": False, "figure.dpi": 200})
fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.2, 2.7), gridspec_kw={"width_ratios": [1.5, 1]})
x = np.arange(P); cols = {"cz": GREEN, "frac": GREY, "theta": BLUE}
names = {"cz": "Qiskit, CZ", "frac": "Qiskit, fractional", "theta": "θ-Aware"}
for k, pol in enumerate(("cz", "frac", "theta")):
    a1.bar(x + (k - 1) * .27, S[pol].mean(1), .27, color=cols[pol], label=names[pol])
a1.set_xticks(x, [f"({a},{b})" for a, b in PAIRS], rotation=45, ha="right", fontsize=7)
a1.set_ylim(0, 1.25); a1.set_yticks(np.arange(0, 1.01, .2)); a1.set_ylabel("mean success (8 circuits)")
a1.set_title("a. Success per pair", fontsize=8.5, loc="left"); a1.legend(fontsize=7, ncol=3, loc="upper left")
err = [100 * (1 - S[p].mean()) for p in ("cz", "frac", "theta")]
g2 = [E["two_qubit_gates"][p] for p in ("cz", "frac", "theta")]
b = a2.bar(range(3), err, .6, color=[cols[p] for p in ("cz", "frac", "theta")])
for i, (e, g) in enumerate(zip(err, g2)):
    a2.text(i, e + .4, f"{e:.1f}%\n{g:.0f} 2q gates", ha="center", va="bottom", fontsize=7)
a2.set_xticks(range(3), [names[p] for p in ("cz", "frac", "theta")], fontsize=7)
a2.set_ylim(0, max(err) * 1.45); a2.set_ylabel("error (1 − success), %")
a2.set_title("b. All 56 cases", fontsize=8.5, loc="left")
fig.tight_layout(); fig.savefig(H / "figures" / "fig10_e12.png"); plt.close(fig)
print("fig10 ok", err, g2)
