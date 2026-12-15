"""Development comparison of DDO 168 moment-map kinematics and static bend predictions."""
from pathlib import Path
import sys
import numpy as np
from rar_relative_angle import read, root
from ddo168_field import R,W,PA,SCALE,fits,WCS,SkyCoord,write_table


def maps(src,name,centre):
    arrays = []
    for suffix in ('X0_P_R','XMOM1','XMOM2'):
        a,h = fits.getdata(src/f'DDO168_{name}_{suffix}.FITS',header=True)
        w = WCS(h).celestial
        assert a.squeeze().shape==(1024,1024)
        assert h['BUNIT'].strip()==('JY/B*M/S' if not arrays else 'METR/SEC')
        if not arrays:
            w0 = w
        else:
            assert w0.wcs.compare(w.wcs, tolerance=1e-8)
        arrays.append(a.squeeze().astype(float))
    y,x = np.indices(arrays[0].shape)
    x0,y0 = w0.world_to_pixel(centre)
    e,n = w0.pixel_scale_matrix@np.array([(x-x0).ravel(),(y-y0).ravel()])*3600*SCALE
    keep = np.hypot(e,n)<5
    I,v,s = [a.ravel()[keep] for a in arrays]
    mask = np.isfinite(I+v+s)&(I>0)&(s>0)&(v>0)
    return e[keep],n[keep],np.where(mask,I,0.),v/1000,s/1000


def pressure(r,I,s,h):
    # Smoothed mean of I*s^2 over complete annuli. Inverse r removes the area factor.
    k = np.exp(-.5*((r-R[:,None])/h)**2)/np.maximum(r,.015)
    dk = (r-R[:,None])*k/h**2
    p = I*np.where(I>0,s,0.)**2
    slope = (dk@p)/(k@p)-dk.sum(1)/k.sum(1)
    sigma2 = (k@p)/(k@I)
    return -R*sigma2*slope, np.sqrt(sigma2)


def fit(r,t,I,v,inc,width,m):
    speeds,noncirc,cover,condition = [],[],[],[]
    for radius in R:
        use = (I>0)&(abs(r-radius)<width)
        phi = t[use]
        cover.append(np.mean(np.histogram(phi,bins=36,range=(-np.pi,np.pi))[0]>0))
        X = np.column_stack([np.ones_like(phi)]+[fn(j*phi) for j in range(1,m+1)
                                                for fn in (np.cos,np.sin) if m>1 or fn==np.cos])
        beta,_,rank,sv = np.linalg.lstsq(X,v[use],rcond=None)
        assert rank==X.shape[1]
        condition.append(sv[0]/sv[-1])
        speeds.append(beta[1]/np.sin(np.deg2rad(inc)))
        noncirc.append(np.linalg.norm(beta[2:]))
    speeds = np.array(speeds)
    assert np.all(speeds*speeds[0]>0)
    return abs(speeds),noncirc,cover,condition


if __name__=="__main__":
    base,out,src = map(Path,sys.argv[1:])
    out.mkdir()
    row, = [d for d in read(root/'ddo168_light_1755630/products/summary.csv') if d['method']=='all']
    centre = SkyCoord(float(row['ra']),float(row['dec']),unit='deg')
    rows,profiles = [],[]
    for name in ('NA','R'):
        e,n,I,v,s = maps(src,name,centre)
        for i in range(8):
            ref, = [d for d in read(base/f'ddo168_inclinations_1756144_{i}/products/summary.csv')
                    if d['map']==name and d['centre']=='origin' and d['cells']=='512' and float(d['rho'])==0]
            inc = float(ref['inc'])
            x = e*np.sin(PA)+n*np.cos(PA)
            y = (e*np.cos(PA)-n*np.sin(PA))/np.cos(np.deg2rad(inc))
            r,t = np.hypot(x,y),np.arctan2(y,x)
            for width in (.16,.24):
                for m in (1,3):
                    rot,harm,coverage,cond = fit(r,t,I,v,inc,width,m)
                    raw = W@np.log10(rot**2/R)
                    for h in (.25,.40):
                        dp,disp = pressure(r,I,s,h)
                        assert np.all(rot**2+dp>0)
                        vc = np.sqrt(rot**2+dp)
                        corrected = W@np.log10(vc**2/R)
                        key = dict(map=name,inc=inc,width=width,order=m,smoothing=h)
                        rows.append(dict(**key,coverage=min(coverage),condition=max(cond),raw=raw,
                                         corrected=corrected,shift=corrected-raw,sparc=float(ref['obs']),
                                         q=float(ref['qumond']),halo=float(ref['nfw'])))
                        for j,rad in enumerate(R):
                            profiles.append(dict(**key,r=rad,rotation=rot[j],width_rms=disp[j],
                                                 pressure_v2=dp[j],vc=vc[j],other_los=harm[j],
                                                 coverage=coverage[j],condition=cond[j]))
    assert len(rows)==128 and all(np.isfinite(d['corrected']) for d in rows)
    write_table(out/'summary.csv',rows)
    write_table(out/'profiles.csv',profiles)
