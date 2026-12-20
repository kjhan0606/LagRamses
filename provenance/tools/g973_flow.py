"""Compare large-scale phases across epochs, using the total-matter DMO parent."""
import json
from pathlib import Path
import sys
import numpy as np
from scipy.fft import rfftn

sys.path.insert(0,str(Path.cwd()))
from lcdm_g434_mode_pairs import fields, metrics, parent_modes, ratios, music_amplitudes, EDGES
from lcdm_g434_trace_density import grid

base = Path('/gpfs/kjhan/RAR_QUMOND/initial_conditions')
dmo = base/'dmo_parent_z49_n512_1754998'
old = base/'lcdm_g973_l12_1757119'
trial = base/'g973_tf9_1794390'
fb = .0493017/.315


def sample_parent(wave):
    # All FFTs use z,y,x order. Compare only common modes below 1/2
    # of the coarse Nyquist frequency. No amplitude equality across z.
    kx,ky,kz = np.rint(np.array(wave)*25/(2*np.pi)).astype(int)
    assert ((kx>=0)&(kx<64)).all()
    phase = np.exp(0.5j*np.pi*(kx+ky+kz)/256.)
    shift = json.loads((old/'audit.json').read_text())['shift_xyz']
    phase *= np.exp(-2j*np.pi*sum(s*k for s,k in zip(shift,(kx,ky,kz)))/256.)
    def component(name):
        data, origin = grid(dmo/'ics/level_009'/('ic_'+name),49,9)
        assert data.shape==(512,)*3 and not origin.any()
        return rfftn(data.astype(float),workers=1)[kz%512,ky%512,kx]*phase/512**3
    return {key:sum(-1j*k*component(prefix+axis) for axis,k in zip('xyz',wave))
            for key,prefix in [('density','posc'),('flow','velc')]}


def phase_fit(x,y,w):
    fit = metrics(x,y,w)
    # Estimate the gain independently within a shell. Its value is
    # neither a fitted cosmology nor a test of the physical growth rate.
    gain = fit['gain']
    fit['fraction_after_gain'] = float(np.sqrt(np.sum(w*abs(x-gain*y)**2)/np.sum(w*abs(x)**2)))
    return fit


def main():
    select, weight, radius, k, wave = parent_modes()
    source = sample_parent(wave)
    report = {}
    runs = [('original',old)]
    if sys.argv[1]=='paired':
        runs.append(('trial',trial))
    for name,root in runs:
        dc = {}
        zoom = fields(root,99,select,wave,dc)
        signed, vfact = ratios(root,99,k,work='g973')
        amp = music_amplitudes(root,k,signed,vfact,work='g973')
        total = {key:(1-fb)*zoom['cdm_'+suffix]+fb*zoom['gas_'+suffix]
                 for key,suffix in [('density','density'),('flow','velocity')]}
        rows = []
        for lo,hi in zip(EDGES[:-1],EDGES[1:]):
            use = (radius>=lo)&(radius<hi)
            w = weight[use]
            ref = zoom['gas_density'][use]/amp['gas_density'][use]
            check = {key:metrics(zoom[key][use],ref*amp[key][use],w)
                     for key in ['cdm_density','gas_velocity','cdm_velocity']}
            row = dict(n=int(w.sum()), limits=[int(lo),int(hi)], signed=check)
            for key in source:
                row[key] = phase_fit(total[key][use],source[key][use],w)
                shifted = source[key][use]*np.exp(-1j*wave[0][use]*25/256)
                row[key]['shifted_x_correlation'] = metrics(total[key][use],shifted,w)['correlation']
            rows.append(row)
        report[name] = dict(zero=dc, shells=rows)
    Path('flow.json').write_text(json.dumps(report,allow_nan=False,indent=2)+'\n')
    for run in report.values():
        assert run['zero']['consistent_with_zero']
        for row in run['shells']:
            assert min(m['gain'] for m in row['signed'].values())>0
            for key in source:
                assert row[key]['gain']>0
                assert row[key]['correlation']>row[key]['shifted_x_correlation']
    original = json.loads((old/'density_velocity.json').read_text())
    for row, saved in zip(report['original']['shells'],original['shells'],strict=True):
        assert row['n']==saved['full_mode_count']
        for key in row['signed']:
            np.testing.assert_allclose(row['signed'][key]['correlation'],saved['metrics'][key]['correlation'],
                                       atol=1e-12,rtol=0)


if __name__=='__main__':
    main()
