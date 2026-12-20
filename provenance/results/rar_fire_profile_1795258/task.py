"""Spherical mass census of the FIRE-2 Core z=0 hosts, independent of target kinematics."""
import csv
import json
import sys
import h5py
from pathlib import Path
import numpy as np

sys.path.insert(0,'.')
from remote import BASE, Remote, RUNS

# Wetzel et al. 2023 Table 1. Values are rounded. R200m in kpc and masses in solar masses.
published = dict(m11i=(133,7.77e10,9.2e8,39000.,40.), m11e=(171,1.68e11,1.4e9,39000.,40.),
                 m11h=(184,2.07e11,3.6e9,39000.,40.), m11d=(213,3.23e11,3.9e9,39000.,40.),
                 m11b=(114,4.65e10,4.5e7,10000.,26.))


class Snapshot(Remote):
    block=8*1024**2


def read_host(run,ledger,remote):
    url=BASE+run+'/track/host_coordinates.hdf5'
    with Remote(url,ledger,16*1024**2) as stream,h5py.File(stream,'r') as f:
        assert (stream.etag,stream.size)==remote[url]
        assert np.asarray(f['snapshot.index'][()]).reshape(-1)[-1]==600
        center=f['host.position'][600,0].astype(float)
        assert center.shape==(3,) and np.isfinite(center).all()
        return center


def profile(f,num,center,h,a,box,radii):
    g=f['PartType'+str(num)]
    n=int(f['Header'].attrs['NumPart_ThisFile'][num])
    assert g['Coordinates'].shape==(n,3) and g['Masses'].shape==(n,)
    count=np.zeros(len(radii)+1,np.int64)
    mass=np.zeros(len(count))
    smallest,largest,nearest=np.inf,0.,np.inf
    star_center=np.zeros(3)
    for i in range(0,n,524288):
        sl=slice(i,i+524288)
        offset=g['Coordinates'][sl].astype(float)/h-center
        offset=(offset-box*np.rint(offset/box))*a
        dist=np.sqrt((offset*offset).sum(axis=1))
        m=g['Masses'][sl].astype(float)*(1e10/h)
        assert np.isfinite(m).all() and np.isfinite(dist).all() and m.min()>0
        nearest=min(nearest,float(dist.min()))
        smallest=min(smallest,float(m.min()))
        largest=max(largest,float(m.max()))
        idx=np.searchsorted(radii,dist,side='left')
        count+=np.bincount(idx,minlength=len(count))
        mass+=np.bincount(idx,weights=m,minlength=len(count))
        if num==4:
            inner=dist<=2.
            star_center+=(m[inner,None]*offset[inner]).sum(axis=0)
    assert count.sum()==n
    count=count[:-1].cumsum()
    mass=mass[:-1].cumsum()
    report=dict(snapshot_n=n,particle_mass_range=[smallest,largest],closest_kpc=nearest,
                n_inside=int(count[-1]),mass_inside=float(mass[-1]))
    if num==4:
        report['centroid_offset_2kpc']=float(np.linalg.norm(star_center)/mass[np.searchsorted(radii,2.)])
    return report,count,mass


def main(run):
    assert run in RUNS
    radius,m200,mstar,mp,eps=published[run.split('_')[0]]
    grid=np.r_[np.arange(1,5001)/100.,radius]
    assert np.all(np.diff(grid)>0)
    pins={}
    with open('probe.tsv') as stream:
        for url,tag,size,*_ in csv.reader(stream,delimiter='\t',quoting=csv.QUOTE_NONE):
            assert pins.setdefault(url,(tag,int(size)))==(tag,int(size))
    data=dict(radius=grid)
    result=dict(run=run,r200m_approx_kpc=radius,reference_M200m=m200,reference_Mstar90=mstar,
                softening_dm_pc=eps,particles={})
    with open('ranges.tsv','x') as ledger:
        center=read_host(run,ledger,pins)
        url=BASE+run+'/output/snapshot_600.hdf5'
        with Snapshot(url,ledger,3*1024**3) as stream,h5py.File(stream,'r') as f:
            assert (stream.etag,stream.size)==pins[url]
            hdr=f['Header'].attrs
            h,a=float(hdr['HubbleParam']),float(hdr['Time'])
            assert abs(a-1)<1e-7 and abs(hdr['Redshift'])<1e-7 and 0.65<h<0.73
            assert hdr['NumFilesPerSnapshot']==1 and set(f)=={'Header','PartType0','PartType1','PartType2','PartType4'}
            box=float(hdr['BoxSize'])/h
            assert (center>=0).all() and (center<box).all()
            result.update(center_ckpc=center.tolist(),h=h,scale_factor=a,box_ckpc=box)
            for num,key in [(4,'star'),(1,'dm'),(2,'coarse'),(0,'gas')]:
                info,c,m=profile(f,num,center,h,a,box,grid)
                result['particles'][key]=info
                data[key+'_count']=c
                data[key+'_mass']=m
                print(key,info,flush=True)
            result['bytes_read']=sum(map(len,stream.cache.values()))
    mass90=.9*data['star_mass'][np.searchsorted(grid,20.)]
    actual=sum(v['mass_inside'] for v in result['particles'].values())
    result.update(Mstar90=float(mass90),approx_M200m=actual)
    Path('host.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    np.testing.assert_allclose(result['particles']['dm']['particle_mass_range'],mp,rtol=.06)
    assert abs(mass90/mstar-1)<.1 and abs(actual/m200-1)<.1
    assert result['particles']['star']['centroid_offset_2kpc'] < 0.5
    assert result['particles']['dm']['n_inside']>=1000000
    # Never use an enclosed mass that contains a low-resolution particle.
    # Record failure of the original 50 kpc test even on a truncated export.
    nearest=result['particles']['coarse']['closest_kpc']
    keep=(grid<=50.) & (grid<nearest)
    assert keep.any() and not data['coarse_count'][keep].any()
    result.update(clean_to_50_kpc=bool(nearest>50.),last_clean_kpc=grid[keep][-1])
    Path('host.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    np.savez_compressed('enclosed.npz',**{key:v[keep] for key,v in data.items()})
    Path("coverage.txt").write_text(("FULL_50" if nearest>50 else "PARTIAL_ONLY")+"\n")


if __name__=='__main__':
    main(sys.argv[1])
