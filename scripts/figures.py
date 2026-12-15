"""Draw every plotted figure panel of the paper from results/ into figures/.

    python scripts/figures.py

Structure renderings (Figs 1, 3f-g, 4, 6b, S1, S4, S5) were made in PyMOL from results/pdb/ and data/consurf/.
"""
from pathlib import Path

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.stats import ks_2samp, linregress

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / 'figures'
QUANTITIES = ['essentiality', 'spectral_overlap', 'relative_stiffness', 'square_fluctuations']


def norm(x):
    return (x - x.min()) / (x.max() - x.min())


def load():
    s = pd.read_csv(ROOT / 'data' / 'systems.csv')
    s = s[s.role != 'extra']                   # 8U1X, 8PXL, 2E4Q appear only in structure panels (Fig. 4f, S5)
    data = {}
    for pdb, state in set(zip(s.pdb, s.state)):
        f = lambda q: np.load(ROOT / 'results' / f'{pdb}_{state}_{q}.npy')
        mask = np.zeros(len(f('essentiality')), bool)
        mask[f('interface_residues')] = True
        d = {'mask': mask, 'interface': f('interface_residues')}
        for q in QUANTITIES:
            d[q], d['n_' + q] = f(q), norm(f(q))
        if state == 'complex':
            d['hinges'] = f('hinge_residues')
        data[pdb] = d
    return s, data


def pooled(data, pdbs, key):
    """(interfacial, non-interfacial) values of all structures, pooled."""
    return (np.concatenate([data[p][key][data[p]['mask']] for p in pdbs]),
            np.concatenate([data[p][key][~data[p]['mask']] for p in pdbs]))


def save(name):
    plt.tight_layout()
    plt.savefig(FIG / f'{name}.png', dpi=300, transparent=True)
    plt.close('all')


def histogram(data, pdbs, key, xlabel, label, text_xy, name, loc='best', ylim=None):
    ppi, nppi = pooled(data, pdbs, key)
    stat, p = ks_2samp(ppi, nppi)          # Kolmogorov-Smirnov test
    print(f'{name}: D = {stat:.3f}, p = {p:.2e}')
    plt.figure(figsize=(5, 3), dpi=300)
    plt.hist(ppi, bins=25, alpha=0.7, label=label, histtype='step', color='black', linewidth=2, density=True)
    plt.hist(nppi, bins=25, alpha=0.5, label='Non-interfacial', color='orange', density=True)
    plt.xlabel(xlabel, fontsize=14)
    plt.ylabel('Distribution', fontsize=14)
    plt.legend(fontsize=12, frameon=False, loc=loc)
    plt.text(*text_xy, fr'$p$ = {p:.2e}', fontsize=12)
    if ylim:
        plt.ylim(*ylim)
    plt.grid(alpha=0.3)
    save(name)


def scatter(data, pdbs, name):
    ess_ppi, ess_nppi = pooled(data, pdbs, 'n_essentiality')
    stf_ppi, stf_nppi = pooled(data, pdbs, 'n_relative_stiffness')
    ess, stf = np.concatenate([ess_ppi, ess_nppi]), np.concatenate([stf_ppi, stf_nppi])
    m, b, r, _, _ = linregress(stf, ess)
    plt.figure(figsize=(5, 3), dpi=300)
    plt.scatter(stf_nppi, ess_nppi, alpha=0.3, s=15, edgecolors='none', color='royalblue', label='Non-interfacial')
    plt.scatter(stf_ppi, ess_ppi, alpha=0.6, s=12, edgecolors='none', color='orange', label='Interfacial')
    xv = np.linspace(ess.min(), ess.max(), 100)
    plt.plot(xv, m * xv + b, color='#2F0A33', linewidth=1.5, label=f'R = {r:.2f}')
    plt.xlabel('Relative Stiffness', fontsize=14)
    plt.ylabel('Essentiality', fontsize=14)
    plt.legend(fontsize=10, frameon=False)
    plt.grid(alpha=0.3)
    save(name)


def kde_grid(s, data, key, xlabel, name, xlim, loc='best'):
    """One row per complex: complex (left), unbound constituents (middle, right)."""
    fig, axes = plt.subplots(10, 3, figsize=(7, 14), dpi=300)
    for row, (_, grp) in zip(axes, s.groupby('complex', sort=False)):
        for ax in row[len(grp):]:
            ax.axis('off')
        for ax, (_, t) in zip(row, grp.iterrows()):
            d = data[t.pdb]
            ppi, nppi = d[key][d['mask']], d[key][~d['mask']]
            kw = dict(ax=ax, color=t.color, lw=2, alpha=0.7)
            sns.kdeplot(ppi, label='Interfacial' if t.state == 'complex' else 'Pre-interfacial', linestyle='-', **kw)
            sns.kdeplot(nppi, label='Non-interfacial', linestyle='--', **kw)
            ax.set_title(t.label, fontsize=8)
            ax.set_xlabel(xlabel, fontsize=6)
            ax.set_ylabel('Distribution', fontsize=6)
            ax.set_xlim(*xlim(nppi))
            ax.legend(fontsize=4, frameon=False, loc=loc)
            ax.grid(alpha=0.3)
            ax.tick_params(labelsize=6)
    save(name)


def fluctuation_profiles(cpx, data):
    fig, axes = plt.subplots(5, 2, figsize=(5, 8), dpi=300)
    for ax, (_, t) in zip(axes.T.flatten(), cpx.iterrows()):
        d = data[t.pdb]
        y = d['n_square_fluctuations']
        ax.plot(np.arange(len(y)), y, color='black', linewidth=1, alpha=0.5, zorder=3)
        ax.scatter(d['interface'], y[d['interface']], color='red', s=6, zorder=2)
        start = 0
        for j, n in enumerate(chain_lengths(t.pdb)):   # chain bands along the top axis
            ax.axvspan(start, start + n, ymin=1.0, ymax=1.1, clip_on=False, color=['#F8D49D', '#B989BD'][j % 2], linewidth=0)
            start += n
        ax.set_title(t.label, fontsize=10, pad=10)
        ax.set_xlim(0, len(y) - 1)
        ax.set_ylim(*((-0.01, 0.15) if t.pdb == '1M10' else (-0.05, 1.05)))
        ax.tick_params(labelsize=8)
    plt.tight_layout(h_pad=2.0)
    plt.savefig(FIG / 'figS7_square_fluctuations_profiles.png', dpi=300, transparent=True)
    plt.close('all')


def chain_lengths(pdb):
    """CA count per chain, in file order."""
    seen, counts = set(), {}
    for line in open(ROOT / 'data' / 'structures' / f'{pdb}_complex.pdb'):
        if line.startswith('ATOM') and line[12:16].strip() == 'CA' and line[16] in ' A' and (line[21], line[22:27]) not in seen:
            seen.add((line[21], line[22:27]))
            counts[line[21]] = counts.get(line[21], 0) + 1
    return list(counts.values())


def hinge_bars(cpx, data):
    ppi_pct, nppi_pct = [], []
    for p in cpx.pdb:
        d = data[p]
        ppis, hinges = set(d['interface'].tolist()), set(d['hinges'].tolist())
        ppi_pct.append(len(hinges & ppis) / len(ppis) * 100)
        nppi_pct.append(len(hinges - ppis) / (len(d['mask']) - len(ppis)) * 100)
    x, width = np.arange(len(cpx)) * 1.8, 0.6
    fig, ax = plt.subplots(figsize=(6.5, 3), dpi=300)
    ax.bar(x - width / 2, ppi_pct, width, facecolor='none', edgecolor=cpx.color, linewidth=2, alpha=0.6)
    ax.bar(x + width / 2, nppi_pct, width, color=cpx.color, alpha=0.6)
    for xi, val in [*zip(x - width / 2, ppi_pct), *zip(x + width / 2, nppi_pct)]:
        ax.text(xi, val, f'{val:.1f}', ha='center', va='bottom', fontsize=8)
    ax.legend(handles=[mpatches.Patch(facecolor='none', edgecolor='black', linewidth=1.5, label='Interfacial residues'),
                       mpatches.Patch(facecolor='black', label='Non-interfacial residues')], frameon=False, fontsize=9)
    ax.set_xticks(x)
    ax.set_xticklabels(cpx.label, rotation=30, ha='right', fontsize=10)
    ax.set_ylabel('Hinge-like role (%)')
    ax.set_ylim(0, max(ppi_pct + nppi_pct) * 1.15)
    print(f'fig6a: mean interfacial hinge fraction = {np.mean(ppi_pct):.1f}%')
    save('fig6a_hinge_fraction')


def main():
    FIG.mkdir(exist_ok=True)
    s, data = load()
    cpx = s[s.state == 'complex']
    unb = s[s.state == 'unbound'].pdb.unique()     # the 18 unbound structures (JNK1 monomer counted once)

    histogram(data, cpx.pdb, 'n_essentiality', 'Essentiality', 'Interfacial', (0.7, 5.8), 'fig2a_essentiality_assemblies')
    histogram(data, unb, 'n_essentiality', 'Essentiality', 'Pre-interfacial', (0.7, 5.0), 'fig2b_essentiality_unbound')
    histogram(data, cpx.pdb, 'spectral_overlap', 'Spectral Overlap', 'Interfacial', (0.7, 25), 'fig3a_spectral_overlap_assemblies')
    histogram(data, unb, 'spectral_overlap', 'Spectral Overlap', 'Pre-interfacial', (0.59, 8.7), 'fig3b_spectral_overlap_unbound')
    scatter(data, cpx.pdb, 'fig5a_essentiality_vs_stiffness_assemblies')
    scatter(data, unb, 'fig5b_essentiality_vs_stiffness_unbound')
    histogram(data, cpx.pdb, 'n_relative_stiffness', 'Relative Stiffness', 'Interfacial', (0.7, 3.2), 'fig5c_relative_stiffness_assemblies')
    histogram(data, unb, 'n_relative_stiffness', 'Relative Stiffness', 'Pre-interfacial', (0.12, 2.5),
              'fig5d_relative_stiffness_unbound', loc='upper left', ylim=(0, 4))
    hinge_bars(cpx, data)

    # first row of each grid = Fig 2c-e, 3c-e, 5e-g (vWF-GpIba); other rows = Figs S2, S3, S6
    kde_grid(s, data, 'n_essentiality', 'Essentiality', 'figS2_fig2cde_essentiality_kde', lambda n: (0, 1))
    kde_grid(s, data, 'spectral_overlap', 'Spectral Overlap', 'figS3_fig3cde_spectral_overlap_kde',
             lambda n: (n.min() * 0.85, 1), loc='upper left')
    kde_grid(s, data, 'n_relative_stiffness', 'Relative Stiffness', 'figS6_fig5efg_relative_stiffness_kde', lambda n: (0, 1))
    fluctuation_profiles(cpx, data)


if __name__ == '__main__':
    main()
