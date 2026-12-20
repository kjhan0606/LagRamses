"""Transfer off-source noise correlations from other NGC 4636 TR1 cutouts."""
import csv
import hashlib
from io import BytesIO
import json
from pathlib import Path
import sys
from urllib.parse import urlparse
from urllib.request import urlopen

import numpy as np
from astropy.io import fits
from scipy.ndimage import distance_transform_edt

sys.path.insert(0,'.')
from archive import maps


def read(name):
    with open(name+'.csv') as f:
        return list(csv.DictReader(f))


def get_control(rec, chan, excluded):
    name = rec['name']
    assert name not in excluded and name == chan['name'] and 'J124433' not in name
    assert chan['team_release']=='NGC 4636 TR1' and float(rec['sep_deg']) >= .25
    assert chan['plane']=='ivo://cadc.nrc.ca/WALLABY?'+name.replace(' ','_')+'/source_data_NGC_4636_TR1'
    expected = name.replace(' ','_')+'_NGC_4636_TR1_cube.fits'
    link, = maps(chan['plane'], '_cube.fits')
    url = link['access_url']
    loc = urlparse(url)
    assert loc.scheme=='https' and loc.hostname.endswith('.canfar.net')
    assert Path(loc.path).name==expected and not loc.query
    size = int(link['content_length'])
    assert 0 < size <= 96*1024**2
    with urlopen(url,timeout=30) as f:
        raw = f.read(size+1)
    assert len(raw)==size and raw.startswith(b'SIMPLE  =')
    path = Path('DR1_counts')/chan['file']
    assert hashlib.sha256(path.read_bytes()).hexdigest()==rec['count_hash']==chan['sha256']
    count,h = fits.getdata(path,header=True)
    count=count.squeeze()
    with fits.open(BytesIO(raw),memmap=False) as hdus:
        header=hdus[0].header
        assert header["BUNIT"].lower().replace(" ","")=="jy/beam", header["BUNIT"]
        for k in ('CRPIX1','CRPIX2','CDELT1','CDELT2','CRVAL1','CRVAL2'):
            np.testing.assert_allclose(header[k],h[k],rtol=0,atol=1e-8)
        assert header.get('CUNIT3','Hz').lower()=='hz'
        assert abs(header['BMAJ']*3600-float(rec['beam']))<.01
        assert abs(abs(header['CDELT3'])-18518.5185)<.01 and header['CTYPE3'].startswith('FREQ')
        dist=distance_transform_edt(np.isfinite(count)&(count==0))*6./float(rec['beam'])
        data=hdus[0].data.squeeze()
        assert data.ndim==3 and data.shape[1:]==count.shape
        blank=dist>=2
        # Only off-source samples may enter downstream statistics.
        out=np.zeros(data.shape,float)
        out[:,blank]=data[:,blank]
    return out,blank,url,hashlib.sha256(raw).hexdigest()


def moments(a,kmax):
    # One or more placements by frequency by ring. Zero population mean.
    return np.stack([np.einsum('pti,ptj->ij',a[:,:a.shape[1]-k],a[:,k:]) /
                     (len(a)*(a.shape[1]-k)) for k in range(kmax+1)])


def contract(c,v):
    result = c[0]*(v@v)
    for k,lag in enumerate(c[1:],1):
        result += (lag+lag.T)*(v[:-k]@v[k:])
    return result


def describe(c):
    diag = c.diagonal()
    out = dict(cov=c.tolist(),eigenvalues=np.linalg.eigvalsh(c).tolist())
    if np.all(diag>0):
        out.update(rms=np.sqrt(diag).tolist(),correlation=(c/np.sqrt(np.outer(diag,diag))).tolist())
    return out


def analyse(rec, chan, excluded, w, v, ref):
    cube, empty, url, digest = get_control(rec,chan,excluded)
    nz,ny,nx = cube.shape
    assert nz>16 and int(rec["ny"])==ny and int(rec["nx"])==nx
    y0,x0 = int(rec["y"]),int(rec["x"])
    mask = (w!=0).any(0)
    yy,xx = np.nonzero(mask)
    # Keep the preselected maximum-clearance footprint. Add disjoint copies
    # in row order. All selections precede any variance measurement.
    pos = []
    free = empty.copy()
    for y,x in [(y0,x0)]+[(a,b) for a in range(ny-mask.shape[0]+1) for b in range(nx-mask.shape[1]+1)]:
        if free[yy+y,xx+x].all():
            pos.append((y,x))
            free[yy+y,xx+x]=False
    assert pos[0]==(y0,x0)
    sample = np.stack([cube[:,yy+y,xx+x] for y,x in pos])
    assert np.isfinite(sample).all() and np.all(sample.std((1,2))>0)
    sample /= float(rec['rms'])
    # Unit noise relative to each source catalogue. Use the target flux
    # correction once when converting the dipoles to velocity units.
    a = sample@w[:,mask].T*(ref['rms_corrected']*18518.5185)
    np.testing.assert_allclose(a[0,0], (cube[0,y0:y0+w.shape[1],x0:x0+w.shape[2]]*w).sum((1,2))
                              *ref['rms_corrected']*18518.5185/float(rec['rms']),rtol=1e-10)
    lag = moments(a,12)
    corr = (lag.diagonal(axis1=1,axis2=2)/lag[0].diagonal()).mean(1)
    record = dict(name=rec['name'],sep_deg=rec['sep_deg'],margin=rec['margin'],placements=len(pos),
                  channels=nz,sample_rms=float(np.sqrt(np.mean(sample**2))),catalogue_rms=rec['rms'],
                  rho1=corr[1],rho2=corr[2],rho3=corr[3],sha256=digest,url=url)
    extra = dict(positions=pos,correlations=corr.tolist(),lags=lag.tolist())
    if nz>=len(v):
        direct = np.lib.stride_tricks.sliding_window_view(a,len(v),axis=1)@v
        extra["direct"] = moments(direct,0)[0].tolist()
    return record,extra,moments(a[:1],12)


def main():
    ref = json.loads(Path("reference.json").read_text())
    z = np.load('weights.npz',allow_pickle=False)
    w,v = z["weights"], z["velocity"]
    assert len(v)==103 and w.shape==(3,14,30)
    # Verify a two-lag response by explicit matrix contraction.
    lags = np.array([np.eye(3)*r for r in [1,2/3,1/6]])
    kernel = np.choose(np.minimum(abs(np.subtract.outer(np.arange(103),np.arange(103))),3),[1.,2/3,1/6,0])
    np.testing.assert_allclose(contract(lags,v),np.eye(3)*(v@kernel@v))
    controls = [r for r in read("placements") if float(r["margin"])>=2 and float(r["qflag"])==0]
    assert len(controls)==6
    excluded = {r["name"] for f in ("DR1_targets","DR1extra_targets","rings") for r in read(f)}
    chan = {r["name"]:r for r in read("DR1_chan")}
    rows, stats, first = [], {}, []
    for r in controls:
        name = r["name"]
        print('control',name,flush=True)
        rec, details, single = analyse(r,chan[name],excluded,w,v,ref)
        rows.append(rec)
        stats[name] = details
        first.append(single)
        print('placements',rec['placements'],'channels',rec['channels'],flush=True)
    with open('fields.csv','x') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    stack=np.array([s["lags"] for s in stats.values()])
    assert stack.shape==(6,13,3,3)
    means=stack.mean(0)
    pooled={str(k):describe(contract(means[:k+1],v)) for k in (0,1,2,4,8,12)}
    leave_out={name:describe(contract(np.delete(stack,i,axis=0).mean(0)[:3],v))
               for i,name in enumerate(stats)}
    direct=[s['direct'] for s in stats.values() if 'direct' in s]
    result=dict(fields=stats,pooled=pooled,leave_out=leave_out,
                single=describe(contract(np.mean(first,axis=0)[:3],v)),direct_fields=len(direct),
                direct=describe(np.mean(direct,axis=0)) if direct else None,
                limits="Equal weight per control, correlated windows and spatial placements. No target spectra.")
    Path("noise.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(pooled["2"],flush=True)
    np.linalg.cholesky(pooled["2"]["cov"])


if __name__=='__main__':
    main()
