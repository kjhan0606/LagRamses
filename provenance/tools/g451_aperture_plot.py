"""Plot fractional changes in fully covered, fixed, comoving G451 apertures."""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import MaxNLocator


def series():
    report = json.loads(Path('history.json').read_text())
    n = report['parent_centres']
    epochs = report['paired_stages']
    info = report['metadata']
    assert n == 2015 and epochs[:4] == ['initial', 'epoch', 'resume', 'extend']
    assert report['fields'][0] == 'density'
    with np.load('series.npz', allow_pickle=False) as src:
        names = src['labels']
        assert names[-4:].tolist() == ['l_peak_2','q_peak_2','l_peak_4','q_peak_4']
        a = np.array([[info[f'{s}_{m}']['aexp'] for s in epochs] for m in 'lq'])
        np.testing.assert_allclose(*a, rtol=1.e-11, atol=0)
        values = np.array([[src[f'{s}_{m}'][:, 0] for s in epochs] for m in 'lq'])
    use = np.isfinite(values[:, :, :n]).all(axis=(0,1))
    assert names[:n][~use].tolist() == report['excluded_parent_ids']
    assert use.sum() == report['included']
    keep = values[:, :, :n][:, :, use]
    peaks = values[:, :, n:n+2]
    assert (keep > 0).all() and (peaks > 0).all()
    frac = keep/keep[:, :1, :] - 1.
    q = np.quantile(frac, [.1, .5, .9], axis=2).transpose(1, 2, 0)
    given = [report['growth'][m]['fractional_change_quantiles_10_50_90'] for m in 'lq']
    np.testing.assert_allclose(q[:, -1], given, atol=1.e-14, rtol=1.e-10)
    series = 100*np.concatenate([q, peaks/peaks[:, :1, :]-1.], axis=2)
    z = 1/a[0]-1
    assert (np.diff(z) < 0).all()
    with open('growth.csv','x',newline='') as file:
        out = csv.writer(file)
        out.writerow(['model','stage','redshift','covered','q10_pct','median_pct','q90_pct',
                      'lcdm_peak_pct','qumond_peak_pct','lcdm_peak_density_over_mean',
                      'qumond_peak_density_over_mean','trace_centres_gaining'])
        for i, m in enumerate(('LCDM','QUMOND')):
            for j, s in enumerate(epochs):
                win = int((frac[i,j] > 0.).sum())
                assert win == report['density_history'][s][m[0].lower()+'_gaining']
                out.writerow([m,s,z[j],int(use.sum()),*series[i,j],*peaks[i,j],win])
    # Exact decomposition in the difference of densities normalized by each
    # model's own mean gas density, with identical spatial sampling.
    with open('difference.csv','x',newline='') as file:
        out = csv.writer(file)
        out.writerow(['centre','stage','redshift','initial_difference','subsequent_difference',
                      'total_difference','lcdm_over_qumond'])
        for label, x in [('trace_mean', keep.mean(axis=-1)), ('lcdm_peak', peaks[:,:,0]),
                         ('qumond_peak', peaks[:,:,1])]:
            initial = x[0,0]-x[1,0]
            change = x-x[:,:1]
            extra = change[0]-change[1]
            total = x[0]-x[1]
            np.testing.assert_allclose(total, initial+extra, rtol=0, atol=1.e-14)
            for j, s in enumerate(epochs):
                out.writerow([label,s,z[j],initial,extra[j],total[j],x[0,j]/x[1,j]])
    return z, series, int(use.sum())


def plot(z, data, count):
    plt.rcParams.update({'font.size': 11, 'legend.fontsize': 11, 'axes.labelsize': 11,
                         'xtick.labelsize': 10, 'ytick.labelsize': 10, 'pdf.fonttype': 42,
                         'axes.spines.top': True, 'axes.spines.right': True,
                         'axes.edgecolor': '#314658', 'axes.linewidth': .85})
    fig, axes = plt.subplots(2, 1, figsize=(7.25, 6.8), sharex=True)
    fig.subplots_adjust(hspace=0, left=.157, right=.977, bottom=.101, top=.977)
    span = z[0]-z[-1]
    for i, (ax, name, v) in enumerate(zip(axes, (r'$\Lambda$CDM', 'QUMOND'), data)):
        lo, mid, hi, l, q = v.T
        limits = v.min(), v.max()
        width = limits[1]-limits[0]
        assert width > 0
        lower, upper = limits[0]-.1*width, limits[1]+.54*width
        ax.set_ylim(lower, upper)
        ax.set_xlim(z[0]+span*.037, z[-1]-span*.037)
        ax.set_axisbelow(True)
        ax.axhline(0., lw=.8, color='#728595', ls=':')
        ax.fill_between(z, lo, hi, color='#dde5ec', label='10th–90th percentiles')
        ax.plot(z, mid, color='#364958', lw=1.5, ls='--', label='Median')
        ax.plot(z, l, lw=1.65, color='#af4814', marker='o', ms=5., label=r'$\Lambda$CDM peak')
        ax.plot(z, q, lw=1.65, color='#086984', marker='s', ms=5.2, markerfacecolor='white',
                markeredgewidth=1.25, label='QUMOND peak')
        ax.set_ylabel(r'$\Delta M_{\rm gas}$ (%)')
        ax.yaxis.set_major_locator(MaxNLocator(nbins=6, min_n_ticks=3, prune='both'))
        ax.tick_params(which='both', direction='in', top=True, right=True)
        ax.text(.028,.932, name, va='top', ha='left', transform=ax.transAxes,
                color='#162837', fontsize=11, fontweight='bold')
        if i == 0:
            ax.legend(loc='upper right', frameon=False, ncol=2, columnspacing=1.2,
                      handlelength=1.85, borderaxespad=.36, handletextpad=.55)
        else:
            ax.text(.977,.943, f'{count:,} common positions, 2 kpc at '+r'$z=58.83$',
                    transform=ax.transAxes, va='top', ha='right', color='#364958')
            ax.text(.977,.851, 'Fixed comoving radius', transform=ax.transAxes,
                    va='top', ha='right', color='#364958')
    axes[-1].set_xticks(z, [f'{k:.2f}'.rstrip('0').rstrip('.') for k in z])
    axes[-1].set_xlabel(r'Redshift $z$')
    fig.align_ylabels()
    fig.savefig('growth.pdf', metadata={'CreationDate':None, 'ModDate':None})
    fig.savefig('growth.png', dpi=175)
    plt.close(fig)


if __name__ == '__main__':
    assert __debug__
    plot(*series())
