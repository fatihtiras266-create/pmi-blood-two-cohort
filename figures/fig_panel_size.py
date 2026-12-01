"""Panel-size figure from sonuclar/gtex_gse/panels.json (k = 5-30) and son_analizler.json (k = 50, 100, 200; sensitivity)."""
import os
import json, sys
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
root = sys.argv[1]; out = sys.argv[2]
d = json.load(open(f'{root}/sonuclar/gtex_gse/panels.json'))['panel_size']
ks = [5, 10, 20, 30]; g = [d[str(k)] for k in ks]
so = f'{root}/sonuclar/gtex_gse/son_analizler.json'
if os.path.exists(so):
    L = json.load(open(so))['larger_k']; ks += [50, 100, 200]; g += [L[str(k)] for k in [50, 100, 200]]
for x in g: x['transfer'].setdefault('LOIO_mean_baseline_RMSE', g[0]['transfer']['LOIO_mean_baseline_RMSE'])
B, O, INK, MUT = '#2a78d6', '#eb6834', '#0b0b0b', '#52514e'
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': MUT, 'axes.labelcolor': INK, 'xtick.color': MUT, 'ytick.color': MUT})
fig, ax = plt.subplots(1, 3, figsize=(10.5, 3.2))
def style(a, t):
    a.set_title(t, loc='left', fontsize=9.5, color=INK); a.set_xscale('log'); a.set_xticks(ks); a.set_xticklabels([str(k) for k in ks]); a.minorticks_off(); a.set_xlabel('panel size k (genes, log scale)')
    a.axvline(30, color='#bdbcb6', lw=0.8, ls=':')
    a.spines[['top', 'right']].set_visible(False); a.grid(axis='y', color='#e6e5e0', lw=0.6); a.set_axisbelow(True)
a = ax[0]
a.plot(ks, [x['gtex_cv']['RMSE'] for x in g], '-o', color=B, lw=2, ms=6, label='fold-nested panel')
a.plot(ks, [x['gtex_cv']['baseline_RMSE'] for x in g], '--', color=MUT, lw=1.2, label='training-mean baseline')
a.set_ylabel('RMSE (h)'); a.set_ylim(0, 5); style(a, 'a  GTEx 10-fold CV (n = 352)'); a.legend(frameon=False, fontsize=8, loc='lower left')
a = ax[1]
a.fill_between(ks, 0, [x['transfer']['perm_within_rho']['null_q975'] for x in g], color='#e6e5e0', label='permutation null, 97.5%')
a.plot(ks, [x['transfer']['within_rho_mean'] for x in g], '-o', color=B, lw=2, ms=6, label='observed')
for k, x in zip(ks, g):
    pv = x['transfer']['perm_within_rho']['p']; lab = f"p={pv:.2f}" if pv >= 0.1 else f"p={pv:.2g}"
    a.annotate(lab, (k, x['transfer']['within_rho_mean']), textcoords='offset points', xytext=({20: -9, 30: 9}.get(k, 0), 7 if x['transfer']['within_rho_mean'] > 0.5 else -14), ha='center', fontsize=7, color=MUT)
a.set_ylabel('mean within-individual Spearman ρ'); a.set_ylim(0, 1.15); a.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0]); style(a, 'b  Transfer to GSE163207: time order'); a.legend(frameon=False, fontsize=7.5, loc='upper left', ncol=2)
a = ax[2]
a.plot(ks, [x['transfer']['uncal_RMSE'] for x in g], '-o', color=O, lw=2, ms=6, label='uncalibrated')
a.plot(ks, [x['transfer']['LOIOcal_RMSE'] for x in g], '-o', color=B, lw=2, ms=6, label='LOIO-calibrated')
a.plot(ks, [x['transfer']['LOIO_mean_baseline_RMSE'] for x in g], '--', color=MUT, lw=1.2, label='LOIO mean baseline')
a.set_ylabel('RMSE (h)'); a.set_ylim(0, 12.5); style(a, 'c  Transfer to GSE163207: hours'); a.legend(frameon=False, fontsize=8, loc='lower left')
fig.tight_layout(); fig.savefig(out, dpi=200, facecolor='#fcfcfb')
