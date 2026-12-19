"""Gas density, peculiar velocity and signed compression on the 100 Mpc/h parent."""
import csv
import json
from pathlib import Path
import sys
import h5py
import numpy as np
from scipy.fft import rfftn
from scipy.io import FortranFile
from g434_matched_density import grafic_density
from rar_zoom_source import CHILD, grid_parent_coordinates
from ramses_snapshot_units import physical_units, M_PER_KPC

N=256
L=100.
a=np.rint(np.fft.fftfreq(N)*N).astype(int)
f=[a[:,None,None],a[None,:,None],np.arange(129)[None,None,:]]
s=sum(k*k for k in f)
keep=(s>0)&(s<=112**2)
modes=s[keep]
k2=modes*(2*np.pi/L)**2
weights=np.broadcast_to(np.where(f[2]==0,1.,2.),s.shape)[keep]
edges=[1,2,4,8,16,32,48,64,80,96,112]
bins=np.searchsorted(np.square(edges[1:]),modes,side="right").clip(max=len(edges)-2)
def total(x):
    return np.bincount(bins,weights=weights*x)
counts=total(1.)
def modes_of(x):
    assert x.shape==(N,)*3 and np.isfinite(x).all()
    ft=rfftn(x)/N**3
    np.testing.assert_allclose(np.mean(x*x),np.sum(abs(ft)**2*np.where(f[2]%128==0,1,2)),rtol=1e-11)
    return ft[keep]

def fields(d,velocity):
    rho=modes_of(d)
    theta=np.zeros_like(rho)
    power=np.zeros_like(k2)
    components=[]
    for k,v in zip(f,velocity,strict=True):
        ft=modes_of(v)
        components.append(ft)
        power+=abs(ft)**2
        theta-=1j*(2*np.pi/L)*np.broadcast_to(k,s.shape)[keep]*ft
    # Project each mode before squaring to avoid subtracting nearly equal powers.
    transverse=np.zeros_like(k2)
    for k,ft in zip(f,components,strict=True):
        transverse+=abs(ft-1j*(2*np.pi/L)*np.broadcast_to(k,s.shape)[keep]*theta/k2)**2
    np.testing.assert_allclose(total(power),total(transverse+abs(theta)**2/k2),rtol=1e-11)
    sol=total(transverse)/total(power)
    assert sol.min()>=0 and sol.max()<=1.
    return rho,theta,total(power),sol

def initial(folder):
    d,meta=grafic_density(folder/"ic_deltab")
    np.testing.assert_allclose(meta["cell_mpc"]*N*meta["h0"]/100,L,rtol=1e-6)
    with FortranFile(folder/"ic_deltab","r") as h:
        header=h.read_record(np.uint8)
    bounds=[]
    def velocity():
        for axis in "xyz":
            with FortranFile(folder/("ic_velb"+axis),"r") as h:
                np.testing.assert_array_equal(h.read_record(np.uint8),header)
                v=np.stack([h.read_reals("<f4").reshape(N,N) for i in range(N)]).T.astype(float)
                # Maximum half spacing in either direction, including powers of two.
                ex=np.frexp(v)[1]
                half=np.ldexp(1.,np.where(v==0,-150,np.maximum(ex-25,-150)))
                bounds.append(float(np.mean(half**2)))
                yield v
    result=fields(d,velocity())
    # Weak bands can be dominated by the binary32 GRAFIC quantization floor.
    fraction=np.average(result[3],weights=result[2])
    print(folder,"IC transverse",result[3],"power",result[2],"weighted",fraction,file=sys.stderr,flush=True)
    # Parseval transfers the full 3D error budget to any subset of modes.
    bound=sum(bounds)
    transverse_power=float(result[3]@result[2])
    assert transverse_power<=bound and fraction<1e-10
    return result,meta,bound,transverse_power

def final(root,summary):
    path=root/"output_00001/data_00001.h5"
    m=summary["saved"]
    units=physical_units(path,m["aexp"],m["boxlen_ini"],m["h0"],m["omega_m"])
    kms=units.box_kpc*M_PER_KPC/units.time_seconds/1000
    with h5py.File(path) as h:
        amr=h["amr/level_8"]
        assert amr["son_flag"].size==N**3 and not np.any(amr["son_flag"][:])
        parent=grid_parent_coordinates(np.column_stack([amr[f"xg_{j}"][:] for j in (1,2,3)]),8)
        positions=(parent[:,None,:]*2+CHILD).reshape(-1,3)
        index=np.ravel_multi_index(positions.T,(N,)*3)
        assert np.all(np.bincount(index,minlength=N**3)==1)
        del positions
        def grid(j):
            x=np.empty((N,)*3)
            x.ravel()[index]=h[f"hydro/level_8/uold_{j}"][:]
            return x
        density=grid(1)
        assert density.min()>0
        np.testing.assert_allclose(density.mean(),m["gas_mass_code"],rtol=1e-11)
        delta=density/density.mean()-1
        sites=tuple(np.array(summary["sites_xyz"]).T)
        np.testing.assert_allclose(delta[sites],summary["final"]["contrast"],rtol=1e-10,atol=1e-14)
        vel=[grid(j)*kms/density for j in (2,3,4)]
        speed=np.sqrt(np.mean(density*sum(v*v for v in vel))/density.mean())
        return fields(delta,vel),float(speed)

def corr(x,y):
    return total((x*y.conj()).real)/np.sqrt(total(abs(x)**2)*total(abs(y)**2))

if __name__ == "__main__":
    rows=[]
    reports={}
    samples={}
    for arg in sys.argv[1:]:
        model,folder=arg.split("=",1)
        root=Path(folder)
        info=json.loads((root/"summary.json").read_text())
        start,meta,bound,transverse=initial(root/"ic8")
        end,speed=final(root,info)
        for key in ("omega_m","omega_b","h0"):
            np.testing.assert_allclose(meta[key],info["saved"][key],rtol=2e-6)
        if model!="old_n":
            samples[model] = (start[:2],end[:2])
        if model=="old_n":
            expected=json.loads(Path("energy.json").read_text())["rms_speed_kms"]
            np.testing.assert_allclose(speed,expected,rtol=1e-10)
        reports[model]=dict(a=info["aexp"],rms_speed_kms=speed,
                            ic_velocity_rounding_bound_sq=bound,ic_transverse_power=transverse)
        columns=dict(ic_velocity_relative_rms_bound=np.sqrt(bound/start[2]))
        for label,(d,t,p,v) in (("ic",start),("end",end)):
            columns.update({label+"_Pdelta":L**3*total(abs(d)**2)/counts,
                            label+"_Pvelocity":L**3*p/counts,
                            label+"_Pcompression":L**3*total(abs(t)**2)/counts,
                            label+"_transverse_fraction":v,label+"_density_compression_r":corr(d,t)})
        for j,field in enumerate(("density","compression")):
            columns[field+"_epoch_r"]=corr(start[j],end[j])
        assert np.isfinite(list(columns.values())).all()
        for i,count in enumerate(counts):
            rows.append(dict(model=model,lo=edges[i],hi=edges[i+1],modes=int(count),
                             k_h_mpc=(total(np.sqrt(k2))/counts)[i],**{key:value[i] for key,value in columns.items()}))
    np.testing.assert_allclose([x["a"] for x in reports.values()],next(iter(reports.values()))["a"],rtol=1e-10,atol=0)
    with open("bands.csv","x",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=rows[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(json.dumps(reports,indent=2,allow_nan=False))

    # Resolve changes in mode amplitude separately from pattern alignment.
    cross=[]
    shells=[]
    for left,right in (("q","l"),("q","n"),("qfine","fine"),("qfine","q"),("fine","l")):
        if not {left,right}.issubset(samples):
            continue
        for j,name in enumerate(("density","compression")):
            x,y = samples[left],samples[right]
            for tag,u,v in (("initial",x[0][j],y[0][j]),("final",x[1][j],y[1][j]),
                            ("change",x[1][j]-x[0][j],y[1][j]-y[0][j])):
                p,r=total(abs(u)**2),total(abs(v)**2)
                c=corr(u,v)
                diff=total(abs(u-v)**2)
                amplitude=(np.sqrt(p)-np.sqrt(r))**2
                pattern=2*np.sqrt(p*r)*(1-c)
                np.testing.assert_allclose(diff,amplitude+pattern,atol=2e-13*(p+r).max(),rtol=1e-9)
                assert np.isfinite(c).all() and max(abs(c))<=1+1e-12
                if name=="density" and tag!="change":
                    # A common isotropic transfer can reverse the sign between exact radii.
                    # Split r into radial weight overlap, within-radius coherence and cancellation.
                    def shell_sum(z):
                        return np.bincount(modes,weights=weights*z)
                    sx,sy,sc = (shell_sum(z) for z in (abs(u)**2,abs(v)**2,(u*v.conj()).real))
                    shell_bins = np.searchsorted(np.square(edges[1:]),np.arange(len(sx)),side="right").clip(max=len(edges)-2)
                    def aggregate(z):
                        return np.bincount(shell_bins,weights=z)
                    overlap = aggregate(np.sqrt(sx*sy))
                    coherent = aggregate(abs(sc))
                    aligned = coherent/overlap
                    support = overlap/np.sqrt(p*r)
                    signed = aggregate(sc)/coherent
                    np.testing.assert_allclose(aligned*support*signed,c,atol=1e-12)
                    assert max(aligned)<=1+1e-10 and max(support)<=1+1e-10
                    for i in range(len(counts)):
                        shells.append(dict(left=left,right=right,epoch=tag,lo=edges[i],hi=edges[i+1],
                            correlation=c[i],radial_overlap=support[i],absolute_shell_correlation=aligned[i],
                            signed_fraction=signed[i],negative_weight_fraction=(1-signed[i])/2))
                for i in range(len(counts)):
                    cross.append(dict(left=left,right=right,field=name,epoch=tag,lo=edges[i],hi=edges[i+1],
                        rms_ratio=np.sqrt(p[i]/r[i]),correlation=c[i],
                        rms_difference_over_right=np.sqrt(diff[i]/r[i]),
                        difference_variance=diff[i],amplitude_variance=amplitude[i],
                        pattern_variance=max(0.,pattern[i])))
    if cross:
        with open("cross.csv","x",newline="") as stream:
            writer=csv.DictWriter(stream,fieldnames=cross[0],lineterminator="\n")
            writer.writeheader()
            writer.writerows(cross)

    if shells:
        with open("shells.csv","x",newline="") as stream:
            writer=csv.DictWriter(stream,fieldnames=shells[0],lineterminator="\n")
            writer.writeheader()
            writer.writerows(shells)

    if "q" in samples and "l" in samples:
        from peak_growth_projection import measure
        measure(samples,Path(dict(arg.split("=",1) for arg in sys.argv[1:])["q"]),
                modes,weights,total,edges,modes_of,grafic_density)
