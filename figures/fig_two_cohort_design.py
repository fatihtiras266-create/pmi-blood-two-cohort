"""Study design diagram. Usage: python fig_two_cohort_design.py <out.png>"""
import sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
fig, ax = plt.subplots(figsize=(8, 4.5)); ax.set_xlim(0, 16); ax.set_ylim(0, 9); ax.axis("off")
B, O, G, INK = "#2a78d6", "#eb6834", "#8a8984", "#0b0b0b"
def box(x, y, w, h, txt, ec, fs=8.5):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.08,rounding_size=0.25", fc="white", ec=ec, lw=1.6))
    ax.text(x + w/2, y + h/2, txt, ha="center", va="center", fontsize=fs, color=INK, linespacing=1.3)
def arr(x1, y1, x2, y2):
    ax.annotate("", (x2, y2), (x1, y1), arrowprops=dict(arrowstyle="-|>", color=G, lw=1.3))
box(0.2, 6.3, 5.0, 2.4, "GTEx V11 whole blood\n352 donors, 1 PAXgene draw each\nischemic time 3.10-22.68 h\nHardy 1-4; TruSeq full-length", B)
box(10.8, 6.3, 5.0, 2.4, "GSE163207\n7 individuals, 54 serial PAXgene draws\nPMI 2.35-37.83 h, bodies at 18 °C\n3' QuantSeq + Globin Block", O)
box(5.7, 6.9, 4.6, 1.3, "13,664 shared genes\n(unversioned Ensembl ID, log2 CPM)", G)
arr(5.2, 7.5, 5.7, 7.5); arr(10.8, 7.5, 10.3, 7.5)
box(0.2, 3.3, 7.3, 2.2, "Arm 1: gene-level replication\nper-gene t (GTEx: covariates +/- RIN;\nGSE163207: individual fixed effects)\nSpearman rho, sign concordance\npermutation nulls + individual/donor bootstrap", G, 8)
box(8.5, 3.3, 7.3, 2.2, "Arm 2: panel discovery in GTEx\ntop-k |r| genes selected inside training folds\nz-score + ridge; 10-fold CV x 5\nk = 30 fixed by GTEx CV (k = 5, 10, 20 sensitivity)", B, 8)
arr(8.0, 6.9, 3.85, 5.5); arr(8.0, 6.9, 12.15, 5.5)
box(8.5, 0.3, 7.3, 2.2, "Frozen transfer to GSE163207\ngenes z-scored within GSE163207 (label-free)\nwithin-individual Spearman rho (6 individuals)\nLOIO linear calibration vs LOIO mean baseline", O, 8)
arr(12.15, 3.3, 12.15, 2.5)
box(0.2, 0.3, 7.3, 2.2, "Methodological study (GSE163207 only)\nfixed published 30 transcripts: random vs LOIO\nfull-data vs in-fold gene selection\nwithin-person permutation null", G, 8)
plt.tight_layout(); plt.savefig(sys.argv[1], dpi=300)
