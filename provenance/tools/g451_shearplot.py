"""Angular momentum and the incremental velocity variance from a free rotation."""
import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np


def angle(a, b):
    a, b = np.asarray(a), np.asarray(b)
    assert np.linalg.norm(a)*np.linalg.norm(b) > 0.
    return float(np.degrees(np.arctan2(np.linalg.norm(np.cross(a, b)), a @ b)))


def summarize(files):
    entries = {}
    for path in files:
        for t in json.loads(path.read_text()):
            key = t['model'], t['epoch']
            if key in entries:
                assert entries[key] == t
            entries[key] = t
    rows = []
    for (model, epoch), t in entries.items():
        if t['status'] != 'gas':
            continue
        initial = entries['q' if model == 'n' else model, 'initial']['all_tag']
        gas = t['all_tag']
        inner = t['tag_fraction_ge_099']
        j = gas['j_xyz']
        np.testing.assert_allclose(np.linalg.norm(j), gas['j'], rtol=1.e-12)
        np.testing.assert_allclose(np.add(gas['j_shear'], gas['j_skew']), j, rtol=1.e-10, atol=1.e-11)
        np.testing.assert_allclose(gas['symmetric_fit']+gas['gain'], gas['full_fit'], atol=1.e-12)
        assert gas['j'] > 0 and gas['gain'] > 0
        other = entries.get(('q', epoch)) if model != 'q' else None
        separation = None
        if other and other['status'] == 'gas':
            np.testing.assert_allclose(other['aexp'], t['aexp'], atol=0, rtol=1.e-11)
            separation = angle(j, other['all_tag']['j_xyz'])
        rows.append(dict(model=model, epoch=epoch, z=t['z'], j=gas['j'],
                         j_over_initial=gas['j']/initial['j'], turn_deg=angle(j, initial['j_xyz']),
                         angle_to_q_deg=separation, gain_pct=100*gas['gain'],
                         fit_pct=100*gas['full_fit'], shear_projection=gas['shear_projection'],
                         rotation_projection=gas['skew_projection'],
                         centre_gain_pct=100*gas['centre_sample_gain'],
                         high_purity_gain_pct=100*inner['gain'], high_purity_j=inner['j'],
                         high_purity_turn_deg=angle(j, inner['j_xyz']),
                         excluded_mass_pct=100*(1-inner['mass']/gas['mass'])))
    return sorted(rows, key=lambda r:(r['model'], -r['z']))


def draw(rows):
    plt.rcParams.update({'font.size':10, 'font.family':'DejaVu Sans', 'axes.labelsize':10,
                         'axes.linewidth':.8, 'xtick.direction':'in', 'ytick.direction':'in',
                         'pdf.fonttype':42, 'mathtext.fontset':'dejavusans'})
    fig, axes = plt.subplots(2, 1, figsize=(6.45, 5.35), sharex=True, gridspec_kw={'hspace':0})
    for ax, key, title, ylabel in zip(axes, ('j','gain_pct'),
            ('a   Specific angular momentum','b   Adding rigid rotation'),
            (r'$|\mathbf{j}|$  (kpc km s$^{-1}$)', r'$\Delta R^2$  (%)'), strict=True):
        values = []
        for model, label, color, mark in [('l','ΛCDM','#175883','o'),('q','QUMOND','#b54318','s'),
                                           ('n','Newtonian gas','#237054','^')]:
            group = [r for r in rows if r['model'] == model]
            if not group:
                continue
            x = [r['z'] for r in group]
            y = [r[key] for r in group]
            selected = [r['high_purity_'+key] for r in group]
            assert min(selected)>0
            values.extend(y+selected)
            ax.plot(x, y, marker=mark, markersize=5.5, lw=1.6, color=color, label=label,
                    markeredgecolor='white', markeredgewidth=.6)
            ax.plot(x, selected, marker=mark, markersize=8.3, ls='none', markeredgewidth=1.05,
                    markerfacecolor='none', markeredgecolor=color, zorder=3)
        low, high = np.log10([min(values), max(values)])
        span = max(high-low, .6)
        ax.set_yscale('log')
        ax.set_ylim(10**(low-.13*span), 10**(high+.50*span))
        ax.text(.021,.91,title,transform=ax.transAxes,ha='left',va='top',weight='semibold',
                bbox=dict(facecolor='white', edgecolor='none', pad=1.2))
        ax.set_ylabel(ylabel)
        ax.grid(which='major',axis='y',color='#dce4e8',lw=.65)
        ax.tick_params(top=True, right=True, which='both')
        ax.set_axisbelow(True)
    axes[0].legend(loc='upper right', frameon=False, ncol=2, handlelength=1.5,
                   columnspacing=1.1, handletextpad=.45)
    samples = [Line2D([], [], ls='-', color='.24', marker='o', markersize=5, label='All tagged gas'),
               Line2D([], [], ls='none', color='.24', marker='o', markersize=7,
                      markerfacecolor='none', label='≥99% tagged')]
    axes[1].legend(handles=samples, loc='upper right', ncol=2, handlelength=1.5, columnspacing=.75,
                   handletextpad=.4, borderaxespad=.55, framealpha=1., edgecolor='none')
    ticks = []
    for z in sorted({r['z'] for r in rows}, reverse=True):
        if not ticks or abs(z-ticks[-1]) > 1.e-5:
            ticks.append(z)
    axes[1].set_xticks(ticks, [f'{z:.1f}'.removesuffix('.0') for z in ticks])
    axes[1].set_xlim(ticks[0]+2, ticks[-1]-2)
    axes[1].set_xlabel(r'Redshift $z$')
    for suffix in ('png', 'pdf'):
        fig.savefig('angular.'+suffix, bbox_inches='tight', dpi=190, pad_inches=.08)
    plt.close(fig)


if __name__ == '__main__':
    rows = summarize(sorted(Path('.').glob('data_*.json')))
    with open('angular.csv', 'x') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    draw(rows)
