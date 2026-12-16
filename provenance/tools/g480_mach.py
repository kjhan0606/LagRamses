"""Raw z=99 GRAFIC gas velocity and pressure scales, before AMR selection."""
import csv
import json
from pathlib import Path
import re
import struct
import sys
import numpy as np
from lcdm_g434_trace_density import grid


def stats(v, rho, select, periodic, cs):
    w = rho[select]
    assert len(w)>0 and np.all(w>0)
    means = np.array([np.average(x[select],weights=w) for x in v])
    energy = sum(x[select]**2 for x in v)
    rms = np.sqrt(np.average(energy,weights=w))
    dispersion = np.sqrt(np.average(sum((x[select]-m)**2 for x,m in zip(v,means)),weights=w))
    np.testing.assert_allclose(rms**2,dispersion**2+means@means,rtol=1e-12)
    pairs = compression = expansion = 0
    diff2 = 0.
    for axis,x in enumerate(v[::-1]):
        valid = select & np.roll(select,-1,axis)
        if not periodic:
            edge = [slice(None)]*3
            edge[axis] = -1
            valid[tuple(edge)] = False
        delta = (np.roll(x,-1,axis)-x)[valid]/cs
        compression += int(np.count_nonzero(delta < -1))
        expansion += int(np.count_nonzero(delta > 1))
        diff2 += np.sum(delta**2)
        pairs += len(delta)
    assert pairs>0
    return [len(w),rms,dispersion,rms/cs,dispersion/cs,
            .5*(5/3)*(2/3)*(rms/cs)**2,pairs,np.sqrt(diff2/pairs),
            compression/pairs,expansion/pairs]


def run(ic,zoom):
    log = (zoom/'run.log').read_text()
    temp, = re.findall(r'Starting with T/mu \(K\)\s*=\s*(\S+)',log)
    temp = float(temp)
    deck = (zoom/'effective.nml').read_text()
    assert 'gamma=1.666666666666667d0' in deck and 'cooling=.true.' in deck
    # Match the constants in the compiled cooling_module and units.
    cs = np.sqrt((5/3)*1.3806200e-16*temp/1.6600000e-24)/1e5
    assert 1<cs<2
    # A linear compression along x should have no transverse jumps.
    z = np.zeros((3,4,5))
    m = stats([-2*cs*np.indices(z.shape)[2],z,z],z+1,z==0,False,cs)
    assert m[6]==133 and np.isclose(m[8],48/133) and m[9]==0
    rows = []
    scale = []
    for level in range(8,12):
        folder = ic/'ics'/f'level_{level:03d}'
        assert f'File ic{level}/ic_tempb not found' in log
        assert not (zoom/f'ic{level}/ic_tempb').exists()
        fields = []
        for name in ['deltab','refmap','velbx','velby','velbz']:
            p = folder/f'ic_{name}'
            assert (zoom/f'ic{level}'/p.name).samefile(p)
            with p.open('rb') as stream:
                header = stream.read(56)
            if not fields:
                first = header
            label = 'ic_pvar_00013' if name=='refmap' else p.name
            assert header==first and f'Reading file ic{level}/{label}' in log
            if name=='refmap':
                assert (zoom/f'ic{level}'/label).samefile(folder/'ic_pvar_00001')
            x,_ = grid(p,99,level)
            assert np.isfinite(x).all()
            fields.append(x.astype(float))
        dx,_,_,_,a,om,ol,h0,ob = struct.unpack('<4i9fi',first)[4:13]
        if level==8:
            box = dx*256
        # At a=astart, dfact=1 and vfact(1)/vfact(level)=a/H0.
        conversion = (a/h0)/2**level/dx * (box*h0/a)
        assert abs(conversion-1)<2e-6
        scale.append(conversion)
        gas,mask,*v = fields
        rho = 1+gas
        assert rho.min()>.1
        for scope,select in [('rectangle',rho>0),('marked',mask==1)]:
            rows.append([level,scope,*stats(v,rho,select,level==8,cs)])
    Path('units.json').write_text(json.dumps(dict(T_over_mu_K=temp,sound_kms=cs,
        velocity_conversion=scale),indent=2)+'\n')
    with open('scales.csv','w') as out:
        w = csv.writer(out,lineterminator='\n')
        w.writerow('level selection cells rms_kms dispersion_kms rms_mach dispersion_mach kinetic_over_thermal pairs normal_jump_rms_mach compressive_gt_cs expansive_gt_cs'.split())
        w.writerows(rows)


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))
