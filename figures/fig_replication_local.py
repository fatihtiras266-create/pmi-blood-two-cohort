"""Replication / CV / transfer figure from the local pipeline (sonuclar/gtex_gse/fig_data.npz).
Usage: python -I fig_replication_local.py <root> <out.png>"""
import sys, json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from numpy import argsort
def spearmanr(a, b):
    ra = argsort(argsort(a)); rb = argsort(argsort(b)); return (float(np.corrcoef(ra, rb)[0, 1]),)
root, out = sys.argv[1], sys.argv[2]
d = np.load(f'{root}/sonuclar/gtex_gse/fig_data.npz')
fig, ax = plt.subplots(1, 3, figsize=(11, 3.6))
plt.rcParams.update({'font.size': 9})
a = ax[0]; hb = a.hexbin(d['tT'], d['tG'], gridsize=60, bins='log', cmap='Blues', mincnt=1)
a.axhline(0, c='0.6', lw=.6); a.axvline(0, c='0.6', lw=.6)
a.set_xlabel('GTEx t (ischemic time, adjusted)'); a.set_ylabel('GSE163207 t (PMI, within individual)')
a.text(.03, .95, f"Spearman $\\rho$ = {spearmanr(d['tT'], d['tG'])[0]:.2f}\n13,664 genes", transform=a.transAxes, va='top', fontsize=9)
a.set_title('a', loc='left', fontsize=10, fontweight='bold')
a = ax[1]; a.scatter(d['y'], d['oof'], s=8, c='#1f5fa8', alpha=.6, lw=0)
lim = [0, 25]; a.plot(lim, lim, ls='--', c='0.4', lw=1); a.set_xlim(lim); a.set_ylim(lim)
rm = np.sqrt(np.mean((d['oof'] - d['y']) ** 2))
a.text(.03, .95, f"k = 30, one 10-fold repeat\nRMSE {rm:.1f} h, $\\rho$ = {spearmanr(d['oof'], d['y'])[0]:.2f}", transform=a.transAxes, va='top', fontsize=9)
a.set_xlabel('GTEx ischemic time (h)'); a.set_ylabel('Out-of-fold prediction (h)')
a.set_title('b', loc='left', fontsize=10, fontweight='bold')
a = ax[2]; cols = ['#0072B2', '#E69F00', '#009E73', '#CC79A7', '#56B4E9', '#D55E00', '#666666']
for j, i in enumerate(sorted(set(d['ind']))):
    m = d['ind'] == i; o = np.argsort(d['ypm'][m])
    a.plot(d['ypm'][m][o], d['score'][m][o], '-o', ms=3, lw=1.2, c=cols[j], label=i.replace('Individual ', 'I'))
a.set_xlabel('GSE163207 PMI (h)'); a.set_ylabel('Transferred panel score (h, uncalibrated)')
a.legend(fontsize=7, ncol=2, frameon=False, loc='upper left')
a.set_title('c', loc='left', fontsize=10, fontweight='bold')
for a in ax: a.tick_params(labelsize=8)
plt.tight_layout(); plt.savefig(out, dpi=300)
