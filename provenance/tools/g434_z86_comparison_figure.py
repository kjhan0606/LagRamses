#!/usr/bin/env python3
"""Plot archived three-arm early-density and gas-resolution diagnostics."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def main(sites_path, jeans_path, output):
    sites = json.loads(sites_path.read_text())
    jeans = json.loads(jeans_path.read_text())
    if sites['grid'] != 256 or sites['marked_cells'] != 15116:
        raise ValueError('Unexpected parent mesh or comparison region')
    if not np.isclose(sites['aexp'], 0.0115111480417948, rtol=1e-12):
        raise ValueError('Unexpected matched epoch')
    cross = sites['final_cross_history']['rms_contrast_difference']
    fixed = sites['newton_vs_qumond_fixed_initial_conditions']['rms_contrast_difference']
    if min(cross, fixed) <= 0:
        raise ValueError('Nonpositive RMS density differences')
    fractions = {}
    for model in ('lcdm', 'qumond'):
        if not np.isclose(jeans[model]['scale_factor'], sites['aexp'], rtol=1e-11):
            raise ValueError('Unmatched gas-resolution epoch')
        group = jeans[model]['resolution_sampling']['initial_zoom_mask']['below_jeans_samples']
        fractions[model] = [100 * float(group[str(n)]['gas_mass_fraction']) for n in (4, 8)]
        if any(not 0 <= value <= 100 for value in fractions[model]):
            raise ValueError('Invalid gas mass fraction')
    plt.rcParams.update({'font.size': 10, 'axes.labelsize': 10, 'xtick.labelsize': 9,
                         'ytick.labelsize': 9, 'legend.fontsize': 10, 'pdf.fonttype': 42})
    fig, (left, right) = plt.subplots(1, 2, figsize=(7.1, 3.0))
    left.bar([0, 1], [cross, fixed], width=.56, color=['#406b9b', '#a26d36'])
    left.set_yscale('log')
    left.set_ylim(1e-4, .3)
    left.set_xticks([0, 1], [r'$\Lambda$CDM–QUMOND'+'\nDifferent initial fields',
                             'Newton gas–QUMOND\nSame initial fields'])
    left.set_ylabel('RMS density-contrast difference')
    left.text(.04, .95, 'Original zoom mask', transform=left.transAxes,
              ha='left', va='top', fontsize=10)
    for x, value in enumerate((cross, fixed)):
        left.text(x, value*1.20, f'{value:.3g}', ha='center', va='bottom', fontsize=9)
    x = np.arange(2)
    width = .33
    for offset, model, label, color in ((-width/2, 'lcdm', r'$\Lambda$CDM', '#406b9b'),
                                         (width/2, 'qumond', 'QUMOND', '#b06c31')):
        rects = right.bar(x+offset, fractions[model], width, label=label, color=color)
        for rect, value in zip(rects, fractions[model], strict=True):
            text = f'{value:.1f}' if value < 99.95 else '100'
            right.text(rect.get_x()+rect.get_width()/2, value+2, text,
                       ha='center', va='bottom', fontsize=9)
    right.set_xticks(x, ['<4 cells', '<8 cells'])
    right.set_ylim(0, 120)
    right.set_ylabel('Gas mass fraction (per cent)')
    right.text(.04, .96, 'Newtonian gas Jeans proxy', transform=right.transAxes,
               ha='left', va='top', fontsize=10)
    right.legend(loc='upper left', bbox_to_anchor=(.01, .83), frameon=False)
    for ax in (left, right):
        ax.tick_params(direction='in', top=True, right=True)
    fig.subplots_adjust(left=.09, right=.985, bottom=.20, top=.94, wspace=.37)
    fig.savefig(output, metadata={'Creator': 'Paper II analysis', 'CreationDate': None, 'ModDate': None})
    plt.close(fig)


if __name__ == '__main__':
    if len(sys.argv) != 4:
        raise SystemExit('usage: g434_z86_comparison_figure.py SITES_JSON JEANS_JSON OUTPUT_PDF')
    main(*(Path(arg) for arg in sys.argv[1:]))
