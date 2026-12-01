"""Methodological decomposition figure from the single-pipeline re-run (sonuclar/yontemsel/yontemsel.json).
Usage: python -I fig_leakage_decomposition.py <root> <out.png>"""
import sys, json
from decimal import Decimal, ROUND_HALF_UP
def r1(v): return str(Decimal(str(v)).quantize(Decimal("0.1"), rounding=ROUND_HALF_UP))
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
root, out = sys.argv[1], sys.argv[2]
R = json.load(open(f"{root}/sonuclar/yontemsel/yontemsel.json"))
labels = ["Published 30 genes\nrandom 5-fold x10",
          "Published 30 genes\nLOIO",
          "Genes selected on\nall samples, LOIO (k=10)",
          "Selection on all samples,\npermuted PMI (null mean, k=30)",
          "Genes selected\nin training folds, LOIO (k=10)"]
vals = [R["fixed_published_random5fold_x10"]["RMSE_mean"], R["fixed_published_LOIO"]["RMSE"],
        R["fulldata_selection_LOIO"]["10"]["RMSE"], R["fulldata_selection_perm_null_k30"]["null_mean"],
        R["infold_selection_LOIO"]["10"]["RMSE"]]
base = R["fixed_published_LOIO"]["baseline_RMSE"]
cols = ["#D55E00", "#E69F00", "#E69F00", "#999999", "#0072B2"]
plt.rcParams.update({"font.size": 10})
fig, ax = plt.subplots(figsize=(8, 4.5))
y = range(len(vals))[::-1]
ax.barh(list(y), vals, color=cols)
for yi, v in zip(y, vals): ax.text(v - 0.12, yi, r1(v), va="center", ha="right", fontsize=9, color="white", fontweight="bold")
ax.axvline(base, ls=":", c="k"); ax.text(base + 0.12, 2, f"mean-PMI\nLOIO baseline\n{r1(base)} h", ha="left", va="center", fontsize=8.5)
ax.set_yticks(list(y)); ax.set_yticklabels(labels, fontsize=9)
ax.set_xlabel("RMSE for PMI (h)"); ax.set_xlim(0, 12.2)
plt.tight_layout(); plt.savefig(out, dpi=300)
