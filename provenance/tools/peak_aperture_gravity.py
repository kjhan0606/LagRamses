"""Weighted gravitational monopoles on fixed common L8 or L14 apertures."""
import json
from pathlib import Path
import sys
import h5py
import numpy as np
from scipy.spatial import cKDTree
from scipy.ndimage import binary_erosion, generate_binary_structure
from lcdm_g205_spatial_refinement_z49 import grid_parent_coordinates,CHILD_BITS
from peak_uniform_force import forces
from ramses_snapshot_units import physical_units,M_PER_KPC

model=sys.argv[1]
fixed=sys.argv[2:]==["fixed"]
interior=sys.argv[2:]==["interior"]
assert sys.argv[2:] in ([], ["fixed"], ["interior"])
if fixed: assert model=="l"
if interior: assert model in ("qzoom", "nzoom")
assert model in ('q','l','qzoom','early','nzoom')
# Both qzoom and nzoom contain baryonic gas only, with native gravity fields.
q=model in ('q','qzoom','nzoom')
parent=model in ('q','l')
n=256 if parent else 16384
target=json.loads(Path('target.json').read_text())
assert target['site']=='l_PP'
centre=(np.array(target['original_xyz'])+.5)/256 if parent else np.array(target['shifted_box'])
origin=np.floor(n*centre).astype(int)
bias=origin+.5-n*centre
centres=(np.indices((7,)*3).reshape(3,-1).T-3)*16
limit=68
shape=(2*limit+1,)*3
coverage=np.zeros(shape)
rho=np.zeros(shape)
force=np.zeros((3,)+shape)
if parent:
    full=np.zeros((256,)*3)
    dm=np.zeros_like(full)

def deposit(grid,x,m):
    lower=np.floor(x).astype(int)
    t=x-lower
    for i in np.ndindex(2,2,2):
        idx=tuple(((lower+i)%len(grid)).T)
        np.add.at(grid,idx,m*np.where(i,t,1-t).prod(1))

path=Path('run/output_00001/data_00001.h5')
with h5py.File(path) as h:
    def attr(k):
        return np.asarray(h['header'].attrs[k]).item()
    a,box,h0,om,ob=[attr(k) for k in ('aexp','boxlen_ini','h0','omega_m','omega_b')]
    np.testing.assert_allclose([a,box,h0,om,ob],[.020007157295234 if parent else .01007596192292711,
        100,67.36,.0493017 if q else .315,.0493017],rtol=1e-7,atol=0)
    units=physical_units(path,a,box,h0,om)
    unit=units.box_kpc*M_PER_KPC/units.time_seconds**2
    mass=0.
    volume=0.
    for level in range(8,attr('nlevelmax')+1):
        key=f'level_{level}'
        if key not in h['amr']:continue
        grid=h['amr'][key]
        for start in range(0,len(grid['xg_1']),32768):
            sl=slice(start,start+32768)
            block=slice(start*8,sl.stop*8)
            base=grid_parent_coordinates(np.column_stack([grid[f'xg_{k}'][sl] for k in (1,2,3)]),level)
            rows=np.flatnonzero(grid['son_flag'][block]==0)
            d=h['hydro'][key]['uold_1'][block][rows].astype(float)
            assert np.all(d>0)
            mass+=d.sum()/8**level
            volume+=len(d)/8**level
            if 2**level<n:continue
            scale=2**level//n
            cell=(2*base[rows//8]+CHILD_BITS[rows%8])//scale
            if parent:
                assert scale==1
                full[tuple(cell.T)]=d
            offset=(cell-origin+n//2)%n-n//2
            keep=(abs(offset)<=limit).all(1)
            if not keep.any():continue
            ix=tuple((offset[keep]+limit).T)
            np.add.at(coverage,ix,1./scale**3)
            np.add.at(rho,ix,d[keep]/scale**3)
            if q:
                for k in range(3):
                    v=h['gravity'][key][f'f_{k+1}'][block][rows[keep]]
                    np.add.at(force[k],ix,v/scale**3)
    assert volume==1
    np.testing.assert_allclose(mass,ob/om,rtol=1.e-5)
    if not q:
        particles=h['particles']
        count=len(particles['mass'])
        assert count==(n**3 if parent else 49970817)
        chunks=[]
        total=0.
        cic=np.zeros(shape)
        for i in range(0,count,200000):
            sl=slice(i,i+200000)
            m=particles['mass'][sl].astype(float)
            assert np.all(m>0) and np.all(particles['ptypep'][sl]==0)
            total+=m.sum()
            x=np.column_stack([particles[f'x_{j}'][sl] for j in (1,2,3)]).astype(float)*n
            if parent:deposit(dm,x-.5,m*n**3)
            pos=(x-centre*n+n/2)%n-n/2
            keep=(abs(pos)<=limit-1).all(1)
            if not keep.any():continue
            chunks.append(np.column_stack([pos[keep],m[keep]*n**3]))
            deposit(cic,pos[keep]-bias+limit,m[keep]*n**3)
        np.testing.assert_allclose(total,1-ob/om,rtol=1e-6)
        particles=np.vstack(chunks)
        tree=cKDTree(particles[:,:3])
coef=1.5*om*a
if parent:
    assert full.min()>0 and np.all(coverage==1)
    source=(full-mass)*coef
    loc=tuple((origin[:,None,None,None]+np.indices(shape)-limit)%n)
    if q:
        _,actual,_,_,extra=forces(source,1.2e-10/unit,return_extra=True)
        ref=actual[(slice(None),)+loc]
        assert np.linalg.norm(ref-force)<1.e-7*np.linalg.norm(ref)
        source+=extra
    else:
        if fixed:
            _,qfield,_,_,phantom=forces(source,1.2e-10/unit,return_extra=True)
            qlocal=qfield[(slice(None),)+loc]
            qsource=(source+phantom)[loc]
            del qfield,phantom
        source+=(dm-total)*coef
        np.testing.assert_allclose(cic[3:-3,3:-3,3:-3],dm[loc][3:-3,3:-3,3:-3],rtol=1e-10,atol=1e-11)
        from scipy.fft import rfftn,irfftn
        k=-4*n**2*np.sin(np.pi*np.arange(n)/n)**2
        lap=k[:,None,None]+k[None,:,None]+k[None,None,:n//2+1]
        lap[0,0,0]=1
        modes=rfftn(source)/lap
        modes[0,0,0]=0
        pot=irfftn(modes)
        for j in range(3):
            force[j]=((np.roll(pot,1,j)-np.roll(pot,-1,j))*n/2)[loc]
    exact=source[loc]
# W=(1-r^2/R^2)^3. The radial weight -4*pi*r^2*dW/dr integrates to pi*R^2.
# Integrating g.grad(W) cancels a uniform acceleration on the full patch.
report=dict(a=a,dx_kpc=units.box_kpc/n,mode=model,interface_exclusion_cells=2 if interior else 0)
if interior:
    # Keep cells at least two six-neighbour steps inside the finest-level patch.
    interior_mask=binary_erosion(coverage==1,structure=generate_binary_structure(3,1),iterations=2,border_value=0)
rows=[]
shared=[]
for R in (8,16):
    x=np.indices((2*R+5,)*3).reshape(3,-1).T-R-2
    y=x+bias
    b=np.maximum(0,1-(y*y).sum(1)/R**2)
    W=b**3
    grad=-6*y*b[:,None]**2/R**2
    np.testing.assert_allclose(grad.sum(0),0,atol=1.e-11)
    den=np.pi*R**2
    np.testing.assert_allclose(W.sum(),64*np.pi*R**3/315,rtol=1e-3)
    # Linear acceleration field with a known divergence.
    np.testing.assert_allclose(((2-y)*grad).sum(),3*W.sum(),rtol=.002)
    block=[]
    for c in centres:
        idx=tuple((x+c+limit).T)
        if not np.all(coverage[idx][b>0]==1):continue
        if interior and not np.all(interior_mask[idx][b>0]):continue
        gas=W@(rho[idx]-mass)*coef*unit/(n*den)
        if q or parent:
            g=force[(slice(None),)+idx].T
            flux=((g-g.mean(0))*grad).sum()*unit/den
        if q:
            main=flux
            # Alternative centred difference of the window, including guard cells.
            w=W.reshape((2*R+5,)*3)
            altgrad=np.stack([(.5*(np.roll(w,-1,i)-np.roll(w,1,i))).ravel() for i in range(3)],axis=1)
            if not np.all(coverage[idx][(abs(altgrad)>0).any(1)]==1):continue
            if interior and not np.all(interior_mask[idx][(abs(altgrad)>0).any(1)]):continue
            alt=((g-g.mean(0))*altgrad).sum()*unit/den
        else:
            p=particles[tree.query_ball_point(c,R)]
            if not len(p) or np.any(p[:,3]>1.001*total):continue
            weights=np.maximum(0,1-((p[:,:3]-c)**2).sum(1)/R**2)**3
            main=gas+(weights@p[:,3]-total*64*np.pi*R**3/315)*coef*unit/(n*den)
            alt=gas+W@(cic[idx]-total)*coef*unit/(n*den)
        row=[*c,R,gas,main,alt]
        if parent:
            reference=W@exact[idx]*unit/(n*den)
            if not q:np.testing.assert_allclose(alt,reference,rtol=1.e-9,atol=1.e-24)
            row.extend([reference,flux])
            if fixed:
                f=qlocal[(slice(None),)+idx].T
                qflux=((f-f.mean(0))*grad).sum()*unit/den
                qref=W@qsource[idx]*unit/(n*den)
                shared.append([*c,R,gas,flux,qflux,reference,qref,main])
        block.append(row)
    t=np.asarray(block)
    assert len(t)>0 and np.isfinite(t).all()
    rows.extend(block)
    def relative(v,w):
        return np.linalg.norm(v-w)/np.linalg.norm(w)
    item=dict(n=len(t),excluded=len(centres)-len(t),positive=int(sum((t[:,4]>0)&(t[:,5]>0))),
              alternative_l2=relative(t[:,6],t[:,5]),median_abs_gas=np.median(abs(t[:,4])),
              median_abs_total=np.median(abs(t[:,5])))
    if parent:
        assert len(t)==343
        item.update(flux_vs_source=relative(t[:,8],t[:,7]),main_vs_source=relative(t[:,5],t[:,7]))
    report[str(R)]=item
np.savetxt('gravity.tsv',rows,delimiter='\t',header='x y z R gas main alternative'+(' source flux' if parent else ''))
if fixed:
    table=np.asarray(shared)
    assert table.shape==(686,10) and np.isfinite(table).all()
    np.savetxt("fixed.tsv",table,delimiter="\t",header="x y z R gas l_flux q_flux l_source q_source l_particles")
    for radius in (8,16):
        a=table[table[:,3]==radius,4:]
        gas,l,qm,ls,qs,lp=a.T
        inward=(gas>0)&(l>0)&(qm>0)
        common=inward&(ls>0)&(qs>0)&(lp>0)
        assert common.any()
        ratios=np.log10(np.column_stack([qm[common]/l[common],qs[common]/ls[common],qs[common]/lp[common]]))
        report[str(radius)]["shared"]=dict(
            inward_gas=int(sum(gas>0)),inward=int(sum(inward)),common=int(sum(common)),
            flux_errors=[relative(l,ls),relative(qm,qs)],
            log10_q_over_l_percentiles=np.percentile(ratios,[10,50,90],axis=0).tolist(),
            always_higher=int(sum((ratios>0).all(1))),always_lower=int(sum((ratios<0).all(1))))
    small,large=table[:343],table[343:]
    np.testing.assert_array_equal(small[:,:3],large[:,:3])
    keep=(small[:,4:]>0).all(1)&(large[:,4:]>0).all(1)
    report["both_radii"]=dict(n=int(sum(keep)))
    if keep.any():
        # Remove any radius-independent multiplicative acceleration offset.
        change=np.log10(large[keep,5:]/small[keep,5:])
        diff=change[:,[1,3,3]]-change[:,[0,2,4]]
        report["both_radii"].update(
            outer_minus_inner_dex=np.percentile(diff,[10,50,90],axis=0).tolist(),
            always_rising=int(sum((diff>0).all(1))),always_falling=int(sum((diff<0).all(1))))
print(json.dumps(report,indent=2,allow_nan=False))
