"""Repartition the pre-stellar G451 z=58.832 restarts without changing any field."""
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import shutil
import sys

import h5py
import numpy as np

from g451_hilbert import BITS, FSM, SPAN, hilbert

BASE = 8
SHIFT = 3*(BITS-BASE)
LEVELS = range(1, 13)
BLOCK = 262144
P_FIELDS = {'birth_epoch','identity','indtab','levelp','mass','metallicity','mp0','ptypep','tpp',
            'x_1','x_2','x_3','v_1','v_2','v_3'}


def old_cuts(f, ranks):
    # Recover the first integer key of each domain in the original quad precision layout.
    domain = f['domain']
    layers = [domain['bound_key'+s][:] for s in ('','_middle','_low')]
    assert all(len(x)==ranks+1 for x in layers)
    cuts = []
    for parts in zip(*layers):
        value = sum(Fraction(float(x)) for x in parts)
        cuts.append(-(-value.numerator//value.denominator))
    assert cuts[0]==0 and cuts[-1]==SPAN and all(x<y for x,y in zip(cuts,cuts[1:]))
    return np.array(cuts[1:-1], dtype=np.int64)


def layout(f, old, ranks):
    # Keep base cells intact. Finer cells and particles then have one unambiguous owner.
    cuts = old_cuts(f, old)
    tree = {}
    hist = np.zeros(1 << (3*BASE), dtype=np.int64)
    expected = 1
    counts = []
    for level in LEVELS:
        mesh = f[f'amr/level_{level}']
        saved = mesh['ngrid_per_cpu'][:]
        n = int(saved.sum())
        assert n==expected==mesh.attrs['ngrid_total'].item()
        assert saved.shape==(old,) and min(saved)>=0
        keys = np.empty(n,dtype=np.int64)
        for start in range(0, n, BLOCK):
            sl = slice(start,min(n,start+BLOCK))
            keys[sl] = hilbert(mesh,level,sl)
        np.testing.assert_array_equal(np.searchsorted(cuts,keys,side='right'), np.repeat(np.arange(old), saved))
        assert np.unique(keys).size==n
        flags = mesh['son_flag'][:]
        assert np.all((flags==0)|(flags==1))
        expected = int(flags.sum())
        tree[level] = (keys >> SHIFT).astype(np.int32)
        np.add.at(hist,tree[level],1)
        counts.append(saved)
    assert expected==0
    cdf = hist.cumsum()
    assert int(cdf[-1])==int(np.sum(counts))
    return tree, balanced_cuts(cdf, ranks), np.sum(counts,axis=0)


def balanced_cuts(cdf, ranks):
    target = (np.arange(1,ranks)*cdf[-1]+ranks-1)//ranks
    boundaries = np.searchsorted(cdf,target)+1
    assert np.all(np.diff(np.r_[0,boundaries,len(cdf)])>0)
    return boundaries


def base_lookup(cuts):
    # Look up all 256^3 base cells. The Hilbert prefix does not depend on later bits.
    n = 1 << BASE
    # RAMSES owners are one-based. Rank 256 must never wrap to zero.
    assert 1 <= len(cuts) < np.iinfo(np.uint16).max
    lookup = np.empty((n,n,n),dtype=np.uint16)
    for start in range(0,n,8):
        x,y,z = np.ogrid[start:start+8,:n,:n]
        state = np.zeros((8,n,n),dtype=np.uint8)
        code = np.zeros_like(state,dtype=np.int32)
        for k in range(BASE-1,-1,-1):
            digit = (((x>>k)&1)*4+((y>>k)&1)*2+((z>>k)&1)).astype(np.uint8)
            code = code*8 + FSM[state,1,digit]
            state = FSM[state,0,digit]
        lookup[start:start+8] = np.searchsorted(cuts,code,side='right')+1
    assert int(lookup.min()) == 1 and int(lookup.max()) == len(cuts)+1
    return lookup


def owner(lookup, xyz):
    assert all(np.all((x>=0.) & (x<1.)) for x in xyz)
    return lookup[tuple((x*(1<<BASE)).astype(np.int32) for x in xyz)]


def resize(group, key, values):
    before = group[key]
    assert before.ndim==1 and not len(before.attrs)
    dtype = before.dtype
    del group[key]
    group.create_dataset(key,data=np.asarray(values,dtype=dtype))


def permutation(owners, ranks):
    counts = np.bincount(owners.astype(np.int32)-1,minlength=ranks)
    p = np.argsort(owners,kind='stable')
    assert len(counts)==ranks and len(p)==counts.sum()
    np.testing.assert_array_equal(owners[p],np.repeat(np.arange(1,ranks+1),counts))
    return counts,p


def reorder(src, dest, order, width, hashes):
    assert src.shape==dest.shape==(len(order)*width,) and src.dtype==dest.dtype
    values = src[:]
    hashes[src.name] = hashlib.sha256(values).hexdigest()
    if len(order):
        dest[:] = values.reshape(-1,width)[order].reshape(-1)


def verify(data, order, width, hashes):
    # Undo the permutation after reopening the file and compare bytes in the old order.
    values = data[:]
    restored = np.empty_like(values)
    restored.reshape(-1,width)[order] = values.reshape(-1,width)
    if hashlib.sha256(restored).hexdigest()!=hashes.pop(data.name):
        raise ValueError(data.name)


def cpu_map(mesh, level, lookup, owners):
    if level>BASE:
        return np.repeat(owners,8)
    xyz = [mesh[f'xg_{k}'][:] for k in (1,2,3)]
    np.testing.assert_array_equal(owner(lookup,xyz),owners)
    out = np.empty((len(owners),8),dtype=np.int32)
    for j in range(8):
        out[:,j] = owner(lookup,[x+(((j>>i)&1)-.5)*2.**(-level) for i,x in enumerate(xyz)])
    return out.reshape(-1)


def particles(p,lookup):
    n = p.attrs['npart_total'].item()
    assert set(p)==P_FIELDS|{'npart_per_cpu','stellar_source_model_values'}
    assert p['npart_per_cpu'][:].sum()==n and p.attrs['nstar_tot'].item()==0
    result = np.empty(n,dtype=lookup.dtype)
    for start in range(0,n,BLOCK):
        sl = slice(start,start+BLOCK)
        assert np.all(p['ptypep'][sl]==0) and np.all(p['mass'][sl]>0)
        result[sl] = owner(lookup,[p[f'x_{k}'][sl] for k in (1,2,3)])
    return result


def rows(f,level):
    name = f'level_{level}'
    for k in ('xg_1','xg_2','xg_3'):
        yield f'amr/{name}/{k}',1
    yield f'amr/{name}/son_flag',8
    for group in ('gravity','hydro'):
        for k in sorted(f[group][name]):
            yield f'{group}/{name}/{k}',8


def check_schema(f,model,old,step):
    assert set(f)=={'amr','header','hydro','gravity','domain','coarse','particles','sinks'}
    h = f['header'].attrs
    assert [h[k].item() for k in ('ncpu','ndim','levelmin','nlevelmax','nstep_coarse','ncoarse','boxlen')]==[old,3,8,20,step,1,1.]
    assert f['sinks'].attrs['nsink'].item()==0 and not len(f['sinks'])
    assert f['particles'].attrs['npart_total'].item()==(51043042 if model=='l' else 0)
    if model=='q':
        assert h['qumond_source_generation'].item()==step and h['qumond_force_enabled'].item()==1
    else:
        assert 'qumond_sync_schema' not in h
    assert set(f['domain'])=={'bound_key','bound_key_middle','bound_key_low'}
    assert set(f['coarse'])=={'cpu_map','flag1','son'}
    for group in ('amr','gravity','hydro'):
        assert set(f[group])=={f'level_{level}' for level in LEVELS}
    for level in LEVELS:
        name=f'level_{level}'
        assert set(f['amr'][name])=={'cpu_map','ngrid_per_cpu','son_flag','xg_1','xg_2','xg_3'}
        assert set(f['gravity'][name])=={'f_1','f_2','f_3','phi'}
        assert set(f['hydro'][name])=={f'uold_{k}' for k in range(1,h['nvar'].item()+1)}


def main(model,ranks):
    old, step = {'l':(8,572),'q':(16,480)}[model]
    assert ranks in (32,64,128,256,512)
    parent = Path('original')
    out = Path('output_00003')
    out.mkdir()
    name = 'data_00003.h5'
    src = parent/name
    dst = out/name
    hashes = {}
    stats = dict(model=model, step=step, original=old, ranks=ranks, by_level={})
    with h5py.File(src,'r') as f:
        check_schema(f,model,old,step)
        tree, cuts, original = layout(f,old,ranks)
        bounds = np.r_[0,cuts,1<<(3*BASE)].astype(float)*(1<<SHIFT)
        lookup = base_lookup(cuts)
        stats['old_octs']=original.tolist()
        stats['cuts_base']=cuts.tolist()
        gridmax = ((40000000//ranks+63)//64)*64
        partmax = (256000000 if model=='l' else 4194304)//ranks
        per_cpu = np.zeros(ranks,dtype=np.int64)
        print('Verified original owners. Repacking',model,old,ranks,flush=True)
        shutil.copyfile(src,dst)
        with h5py.File(dst,'r+') as d:
            d['header'].attrs.modify('ncpu',ranks)
            d['header'].attrs.modify('ngridmax',gridmax)
            for key in list(d['domain']):
                resize(d['domain'],key,bounds if key=='bound_key' else np.zeros_like(bounds))
            for level in LEVELS:
                owners = np.searchsorted(cuts,tree[level],side='right')+1
                count, order = permutation(owners,ranks)
                stats['by_level'][level]=count.tolist()
                per_cpu += count
                group = d[f'amr/level_{level}']
                resize(group,'ngrid_per_cpu',count)
                for key,width in rows(f,level):
                    reorder(f[key],d[key],order,width,hashes)
                newowners = owners[order]
                assert np.array_equal(owner(lookup,[group[f'xg_{i}'][:] for i in (1,2,3)]),newowners)
                group['cpu_map'][:] = cpu_map(group,level,lookup,newowners)
                if level==1:
                    d['coarse/cpu_map'][:] = newowners
                print('level',level,len(order),int(max(count)),flush=True)
            stats['new_octs'] = per_cpu.tolist()
            assert sum(per_cpu)==sum(original) and max(per_cpu)*2<gridmax
            # Number of owned octs on the first rank, excluding runtime ghost cells.
            d['header'].attrs.modify('ngrid_current',int(per_cpu[0]))
            count, order = permutation(particles(f['particles'],lookup),ranks)
            assert max(count)*2 < partmax
            stats['new_particles']=count.tolist()
            resize(d['particles'],'npart_per_cpu',count)
            for key in sorted(P_FIELDS):
                reorder(f['particles'][key],d['particles'][key],order,1,hashes)
        Path('fields.json').write_text(json.dumps(hashes,indent=2)+'\n')
        print('Verifying reverse permutation',len(hashes),'arrays',flush=True)
        with h5py.File(dst,'r') as d:
            check_schema(d,model,ranks,step)
            np.testing.assert_array_equal(old_cuts(d,ranks),cuts<<SHIFT)
            np.testing.assert_array_equal(d['particles/npart_per_cpu'][:],count)
            np.testing.assert_array_equal(particles(d['particles'],lookup),np.repeat(np.arange(1,ranks+1),count))
            for key in sorted(P_FIELDS):
                verify(d['particles'][key],order,1,hashes)
            for key in ('particles/stellar_source_model_values','coarse/son','coarse/flag1'):
                assert f[key][:].tobytes()==d[key][:].tobytes()
            for level in LEVELS:
                owners = np.searchsorted(cuts,tree[level],side='right')+1
                count, order = permutation(owners,ranks)
                group = d[f'amr/level_{level}']
                np.testing.assert_array_equal(group['ngrid_per_cpu'][:],count)
                np.testing.assert_array_equal(group['cpu_map'][:],cpu_map(group,level,lookup,owners[order]))
                if level==1:
                    np.testing.assert_array_equal(d['coarse/cpu_map'][:],owners[order])
                for key,width in rows(d,level):
                    verify(d[key],order,width,hashes)
            assert not hashes
            def compare_attrs(key):
                a,b=f[key].attrs,d[key].attrs
                assert set(a)==set(b)
                for k in a:
                    if key=='header' and k in ('ncpu','ngridmax','ngrid_current'):
                        continue
                    assert np.asarray(a[k]).tobytes()==np.asarray(b[k]).tobytes(),(key,k)
            f.visit(compare_attrs)
    info = (parent/'info_00003.txt').read_text().splitlines()
    header = next(i for i,line in enumerate(info) if line.strip().startswith('DOMAIN'))
    assert len(info)==header+1+old
    info = info[:header+1]
    for k,val in [('ncpu',ranks),('ngridmax',gridmax)]:
        i, = [j for j,line in enumerate(info) if line.startswith(k+' ')]
        info[i]=f'{k:<12}= {val:10d}'
    info.extend(f'{i+1:8d}{a:24.15E}{b:24.15E}' for i,(a,b) in enumerate(zip(bounds,bounds[1:])))
    (out/'info_00003.txt').write_text('\n'.join(info)+'\n')
    stats.update(bytes=dst.stat().st_size,gridmax=gridmax,partmax=partmax,
                 oct_ratio=float(per_cpu.max()/per_cpu.mean()),previous_ratio=float(original.max()/original.mean()))
    Path('layout.json').write_text(json.dumps(stats,indent=2)+'\n')
    shutil.copyfile(parent/'COMPLETE',out/'COMPLETE')
    print(model,'peak/mean',stats['previous_ratio'],stats['oct_ratio'],'bytes',stats['bytes'])


if __name__=='__main__':
    main(sys.argv[1],int(sys.argv[2]))
