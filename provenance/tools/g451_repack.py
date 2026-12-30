"""Repartition G451 and its stellar restart controls, then undo every permutation."""
from dataclasses import dataclass
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import shutil
import sys

import h5py
import numpy as np

from g451_hilbert import BITS, FSM, hilbert

BASE = 8
SHIFT = 3*(BITS-BASE)
LEVELS = range(1, 13)
BLOCK = 262144
P_FIELDS = {'birth_epoch','identity','indtab','levelp','mass','metallicity','mp0','ptypep','tpp',
            'x_1','x_2','x_3','v_1','v_2','v_3'}


@dataclass(frozen=True)
class Mesh:
    levelmin: int = BASE
    bits: int = BITS
    levels: range = LEVELS
    prefix: int = BASE
    grids: int = 40000000
    particles: int = 4194304
    stars: int = 0
    clouds: int = 0
    sinks: int = 0
    cdm: int = 0


ZOOM = {'l': Mesh(particles=256000000, cdm=51043042), 'q': Mesh()}
# Only these two archived star-forming states are admitted. The gas-only
# gravity test can split the dense peak. For the live black hole, keep
# each levelmin oct and all its descendants together during cloud rebuild.
STELLAR = {'q': Mesh(3, 11, range(1, 8), 5, 120000, 65536, stars=83),
           'l': Mesh(3, 11, range(1, 5), 2, 15000, 65536, stars=75,
                     clouds=2109, sinks=1, cdm=960)}


def old_cuts(f, ranks, bits=BITS):
    # Recover the first integer key of each domain in the original quad precision layout.
    domain = f['domain']
    layers = [domain['bound_key'+s][:] for s in ('','_middle','_low')]
    assert all(len(x)==ranks+1 for x in layers)
    cuts = []
    for parts in zip(*layers):
        value = sum(Fraction(float(x)) for x in parts)
        cuts.append(-(-value.numerator//value.denominator))
    assert cuts[0]==0 and cuts[-1]==1 << (3*bits) and all(x<y for x,y in zip(cuts,cuts[1:]))
    return np.array(cuts[1:-1], dtype=np.int64)


def layout(f, old, ranks, spec=Mesh()):
    # Gas and particles below each Hilbert prefix share an owner.
    assert 2 <= spec.prefix <= spec.bits <= BITS
    if spec.sinks:
        assert spec.prefix < spec.levelmin
    cuts = old_cuts(f, old, spec.bits)
    tree = {}
    hist = np.zeros(1 << (3*spec.prefix), dtype=np.int64)
    expected = 1
    counts = []
    for level in spec.levels:
        mesh = f[f'amr/level_{level}']
        saved = mesh['ngrid_per_cpu'][:]
        n = int(saved.sum())
        assert n==expected==mesh.attrs['ngrid_total'].item()
        assert saved.shape==(old,) and min(saved)>=0
        keys = np.empty(n,dtype=np.int64)
        for start in range(0, n, BLOCK):
            sl = slice(start,min(n,start+BLOCK))
            keys[sl] = hilbert(mesh,level,sl) >> (3*(BITS-spec.bits))
        np.testing.assert_array_equal(np.searchsorted(cuts,keys,side='right'), np.repeat(np.arange(old), saved))
        assert np.unique(keys).size==n
        flags = mesh['son_flag'][:]
        assert np.all((flags==0)|(flags==1))
        expected = int(flags.sum())
        tree[level] = (keys >> (3*(spec.bits-spec.prefix))).astype(np.int32)
        np.add.at(hist,tree[level],1)
        counts.append(saved)
    assert expected==0
    cdf = hist.cumsum()
    assert int(cdf[-1])==int(np.sum(counts))
    cuts = balanced_cuts(cdf, ranks)
    return tree, cuts, np.sum(counts,axis=0)


def balanced_cuts(cdf, ranks):
    target = (np.arange(1,ranks)*cdf[-1]+ranks-1)//ranks
    boundaries = np.searchsorted(cdf,target)+1
    # A massive indivisible oct can span two targets. In that case allocate
    # at least one occupied prefix per rank, including the final rank.
    if np.any(np.diff(np.r_[0,boundaries,len(cdf)]) <= 0):
        occupied = np.flatnonzero(np.diff(np.r_[0,cdf]) > 0) + 1
        assert len(occupied) >= ranks
        prev = -1
        for i, b in enumerate(boundaries):
            j = int(np.searchsorted(occupied, b))
            prev = min(max(j, prev+1), len(occupied)-ranks+i)
            boundaries[i] = occupied[prev]
    assert np.all(np.diff(np.r_[0,boundaries,len(cdf)])>0)
    return boundaries


def base_lookup(cuts, prefix=BASE):
    # The Hilbert prefix does not depend on later bits.
    assert 2 <= prefix <= BASE
    n = 1 << prefix
    # RAMSES owners are one-based. Rank 256 must never wrap to zero.
    assert 1 <= len(cuts) < np.iinfo(np.uint16).max
    lookup = np.empty((n,n,n),dtype=np.uint16)
    stride = min(n, 8)
    for start in range(0,n,stride):
        x,y,z = np.ogrid[start:start+stride,:n,:n]
        state = np.zeros((stride,n,n),dtype=np.uint8)
        code = np.zeros_like(state,dtype=np.int32)
        for k in range(prefix-1,-1,-1):
            digit = (((x>>k)&1)*4+((y>>k)&1)*2+((z>>k)&1)).astype(np.uint8)
            code = code*8 + FSM[state,1,digit]
            state = FSM[state,0,digit]
        lookup[start:start+stride] = np.searchsorted(cuts,code,side='right')+1
    assert int(lookup.min()) == 1 and int(lookup.max()) == len(cuts)+1
    return lookup


def owner(lookup, xyz):
    assert all(np.all((x>=0.) & (x<1.)) for x in xyz)
    return lookup[tuple((x*len(lookup)).astype(np.int32) for x in xyz)]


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


def stored_values(data):
    """Read integer payloads with the file's own HDF5 memory type, like RAMSES.

    H5Tset_size on H5T_NATIVE_INTEGER gave the legacy identity dataset eight
    bytes of storage but only 32 precision bits. HDF5 numeric conversion can
    discard the upper word. Preserve all bytes even for negative sink IDs.
    """
    if data.name != '/particles/identity':
        return data[:]
    t = data.id.get_type()
    assert t.get_size()==8 and t.get_offset()==0 and t.get_precision() in (32,64)
    assert data.dtype==np.dtype('<i8') and t.get_order()==h5py.h5t.ORDER_LE
    result = np.empty(data.shape, dtype='<i8')
    if result.size:
        data.id.read(h5py.h5s.ALL, h5py.h5s.ALL, result, mtype=t)
    return result


def reorder(src, dest, order, width, hashes):
    assert src.shape==dest.shape==(len(order)*width,) and src.dtype==dest.dtype
    values = stored_values(src)
    hashes[src.name] = hashlib.sha256(values).hexdigest()
    if len(order):
        reordered = values.reshape(-1,width)[order].reshape(-1)
        if src.name == '/particles/identity':
            t = src.id.get_type()
            assert t == dest.id.get_type()
            dest.id.write(h5py.h5s.ALL, h5py.h5s.ALL, np.ascontiguousarray(reordered), mtype=t)
        else:
            dest[:] = reordered


def verify(data, order, width, hashes):
    # Undo the permutation after reopening the file and compare bytes in the old order.
    values = stored_values(data)
    restored = np.empty_like(values)
    restored.reshape(-1,width)[order] = values.reshape(-1,width)
    if hashlib.sha256(restored).hexdigest()!=hashes.pop(data.name):
        raise ValueError(data.name)


def cpu_map(mesh, level, lookup, owners):
    if 1 << level > len(lookup):
        return np.repeat(owners,8)
    xyz = [mesh[f'xg_{k}'][:] for k in (1,2,3)]
    np.testing.assert_array_equal(owner(lookup,xyz),owners)
    out = np.empty((len(owners),8),dtype=np.int32)
    for j in range(8):
        out[:,j] = owner(lookup,[x+(((j>>i)&1)-.5)*2.**(-level) for i,x in enumerate(xyz)])
    return out.reshape(-1)


def particles(p,lookup,spec=None):
    n = p.attrs['npart_total'].item()
    assert set(p)==P_FIELDS|{'npart_per_cpu','stellar_source_model_values'}
    assert p['npart_per_cpu'][:].sum()==n
    assert p.attrs['nstar_tot'].item()==(0 if spec is None else spec.stars)
    if spec is not None and spec.stars:
        kinds = p['ptypep'][:]
        np.testing.assert_array_equal(np.bincount(kinds, minlength=3),
                                      [spec.cdm, spec.stars, spec.clouds])
        # Cloud particles can share a sink ID. CDM and stellar ID spaces overlap.
        words = stored_values(p['identity'])
        for kind in (0,1):
            ids = words[kinds == kind]
            assert len(np.unique(ids)) == len(ids)
        assert (words[kinds == 1] > 0).all()
        if spec.clouds:
            assert spec.sinks == 1 and np.all(words[kinds == 2] == -1)
        assert (p['mp0'][:][kinds == 1] > 0).all()
    result = np.empty(n,dtype=lookup.dtype)
    for start in range(0,n,BLOCK):
        sl = slice(start,start+BLOCK)
        if spec is None or not spec.stars:
            assert np.all(p['ptypep'][sl]==0) and np.all(p['mass'][sl]>0)
        else:
            assert np.all(np.isfinite(p['mass'][sl])) and np.all(p['mass'][sl]>=0)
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


def check_schema(f,model,old,step,spec=None):
    spec = ZOOM[model] if spec is None else spec
    assert set(f)=={'amr','header','hydro','gravity','domain','coarse','particles','sinks'}
    h = f['header'].attrs
    assert [h[k].item() for k in ('ncpu','ndim','levelmin','nlevelmax','nstep_coarse','ncoarse','boxlen')]==[old,3,spec.levelmin,spec.bits-1,step,1,1.]
    assert f['sinks'].attrs['nsink'].item()==spec.sinks
    assert bool(len(f['sinks'])) == bool(spec.sinks)
    assert f['particles'].attrs['npart_total'].item()==spec.cdm+spec.stars+spec.clouds
    assert f['particles'].attrs['nstar_tot'].item()==spec.stars
    if model=='q':
        assert h['qumond_source_generation'].item()==step and h['qumond_force_enabled'].item()==1
    else:
        assert 'qumond_sync_schema' not in h
    assert set(f['domain'])=={'bound_key','bound_key_middle','bound_key_low'}
    assert set(f['coarse'])=={'cpu_map','flag1','son'}
    for group in ('amr','gravity','hydro'):
        assert set(f[group])=={f'level_{level}' for level in spec.levels}
    for level in spec.levels:
        name=f'level_{level}'
        assert set(f['amr'][name])=={'cpu_map','ngrid_per_cpu','son_flag','xg_1','xg_2','xg_3'}
        assert set(f['gravity'][name])=={'f_1','f_2','f_3','phi'}
        assert set(f['hydro'][name])=={f'uold_{k}' for k in range(1,h['nvar'].item()+1)}


def source_record(f, model, spec, ranks):
    """Validate the actual stellar data and the entire build-specific MPI suffix."""
    # stellar_ramses_runtime.f90 phase0_source_identity. Both active builds
    # consume the same 5,459,848 doubles through the final Pop III yield.
    values = f['particles/stellar_source_model_values'][:]
    n = 5459848
    if model == 'q':
        suffix = [15, 1]
    else:
        birth, mass = ((4, 4.11858723958333358e-4) if spec == STELLAR['l']
                       else (20, 2.45486929391821240e-11))
        suffix = [16, 1, ranks, spec.levelmin, spec.bits-1, 1, 18, birth,
                  .5, .5, mass, 1, .15, 1., 0, 1, 1, 1, 1, 1]
    assert f['header'].attrs['ncpu'].item() == ranks
    assert f['particles'].attrs['stellar_source_model_enabled'].item() == 1
    assert values.shape == (n+len(suffix),) and values.dtype == np.dtype('<f8')
    digest = hashlib.sha256(values[:n]).hexdigest()
    if digest != 'a69c395b338ae24fa852f9646a75d4bf3dbb42ecca6e0c997e7d15ba0c36c4a4':
        raise ValueError('Stellar yield table or source contract changed')
    np.testing.assert_array_equal(values[n:], suffix)
    return digest, values


def verify_source(src, dst, model, spec, old, ranks):
    digest, a = source_record(src,model,spec,old)
    _, b = source_record(dst,model,spec,ranks)
    # Reversing the declared change must recover every byte, including
    # the source model, metallicity tables, feedback and AMR settings.
    result = dict(stellar_sha256=digest, source_count=len(a))
    if model == 'l':
        result.update(old_mpi=int(a[-18]), new_mpi=int(b[-18]), index=len(a)-18)
        b[-18] = old
    if a.tobytes() != b.tobytes():
        raise ValueError('Unexpected change to stellar checkpoint values')
    return result


def main(model,ranks,stellar=False):
    assert not sys.flags.optimize
    if stellar:
        old, step = {'l':(8,2),'q':(4,192)}[model]
        assert ranks==2*old
        spec = STELLAR[model]
        number = '00001'
    else:
        old, step = {'l':(8,572),'q':(16,480)}[model]
        assert ranks in (32,64,128,256,512)
        spec = ZOOM[model]
        number = '00003'
    repartition(model,old,step,ranks,spec,number)


def repartition(model,old,step,ranks,spec,number):
    """Redistribute one complete checkpoint in a new directory without advancing it."""
    assert not sys.flags.optimize and model in ('q','l')
    assert number.isdigit() and len(number)==5 and int(number)>0
    assert 1 <= old <= 512 and 2 <= ranks <= 512
    assert spec.particles % ranks == 0
    shift = 3*(spec.bits-spec.prefix)
    parent = Path('original')
    out = Path('output_'+number)
    out.mkdir()
    name = 'data_'+number+'.h5'
    src = parent/name
    dst = out/name
    hashes = {}
    stats = dict(model=model, step=step, original=old, ranks=ranks, by_level={})
    with h5py.File(src,'r') as f:
        check_schema(f,model,old,step,spec)
        source_record(f,model,spec,old)
        tree, cuts, original = layout(f,old,ranks,spec)
        bounds = np.r_[0,cuts,1<<(3*spec.prefix)].astype(float)*(1<<shift)
        lookup = base_lookup(cuts,spec.prefix)
        stats['prefix_bits_per_axis'] = spec.prefix
        stats['old_octs']=original.tolist()
        stats['cuts_base']=cuts.tolist()
        gridmax = ((spec.grids//ranks+63)//64)*64
        partmax = spec.particles//ranks
        per_cpu = np.zeros(ranks,dtype=np.int64)
        print('Verified original owners. Repacking',model,old,ranks,flush=True)
        shutil.copyfile(src,dst)
        with h5py.File(dst,'r+') as d:
            d['header'].attrs.modify('ncpu',ranks)
            d['header'].attrs.modify('ngridmax',gridmax)
            for key in list(d['domain']):
                resize(d['domain'],key,bounds if key=='bound_key' else np.zeros_like(bounds))
            for level in spec.levels:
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
            if model == 'l':
                # The LCDM v16.1 suffix carries its own MPI count. Update
                # only the verified rank entry in this new private copy.
                d['particles/stellar_source_model_values'][-18] = float(ranks)
            pp = f['particles']
            owners = particles(pp,lookup,spec)
            if spec.stars:
                oldowners = np.repeat(np.arange(1,old+1),pp['npart_per_cpu'][:])
                stats['particles_by_type'] = {}
                for kind,label in enumerate(('cdm','stars','clouds')):
                    mask = pp['ptypep'][:]==kind
                    stats['particles_by_type'][label] = dict(
                        old=np.bincount(oldowners[mask],minlength=old+1)[1:].tolist(),
                        new=np.bincount(owners[mask],minlength=ranks+1)[1:].tolist(),
                        changed_rank_number=int(np.count_nonzero(oldowners[mask]!=owners[mask])))
            count, order = permutation(owners,ranks)
            assert max(count)*2 < partmax
            stats['new_particles']=count.tolist()
            resize(d['particles'],'npart_per_cpu',count)
            for key in sorted(P_FIELDS):
                reorder(f['particles'][key],d['particles'][key],order,1,hashes)
        Path('fields.json').write_text(json.dumps(hashes,indent=2)+'\n')
        print('Verifying reverse permutation',len(hashes),'arrays',flush=True)
        with h5py.File(dst,'r') as d:
            check_schema(d,model,ranks,step,spec)
            np.testing.assert_array_equal(old_cuts(d,ranks,spec.bits),cuts<<shift)
            np.testing.assert_array_equal(d['particles/npart_per_cpu'][:],count)
            np.testing.assert_array_equal(particles(d['particles'],lookup,spec),np.repeat(np.arange(1,ranks+1),count))
            for key in sorted(P_FIELDS):
                verify(d['particles'][key],order,1,hashes)
            stats['source'] = verify_source(f,d,model,spec,old,ranks)
            for key in ('coarse/son','coarse/flag1'):
                assert f[key][:].tobytes()==d[key][:].tobytes()
            assert set(f['sinks']) == set(d['sinks'])
            for key in f['sinks']:
                assert f['sinks'][key][:].tobytes()==d['sinks'][key][:].tobytes(),key
            stats['unchanged_sink_arrays'] = len(f['sinks'])
            for level in spec.levels:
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
    info = (parent/f'info_{number}.txt').read_text().splitlines()
    header = next(i for i,line in enumerate(info) if line.strip().startswith('DOMAIN'))
    assert len(info)==header+1+old
    info = info[:header+1]
    for k,val in [('ncpu',ranks),('ngridmax',gridmax)]:
        i, = [j for j,line in enumerate(info) if line.startswith(k+' ')]
        info[i]=f'{k:<12}= {val:10d}'
    info.extend(f'{i+1:8d}{a:24.15E}{b:24.15E}' for i,(a,b) in enumerate(zip(bounds,bounds[1:])))
    (out/f'info_{number}.txt').write_text('\n'.join(info)+'\n')
    stats.update(bytes=dst.stat().st_size,gridmax=gridmax,partmax=partmax,
                 oct_ratio=float(per_cpu.max()/per_cpu.mean()),previous_ratio=float(original.max()/original.mean()))
    Path('layout.json').write_text(json.dumps(stats,indent=2)+'\n')
    # Preserve the parent predictor choice. Never synthesize a valid marker.
    marker = parent/'POISSON_PHI_VALID'
    if marker.is_file():
        shutil.copyfile(marker, out/marker.name)
        assert marker.read_bytes() == (out/marker.name).read_bytes()
    shutil.copyfile(parent/'COMPLETE',out/'COMPLETE')
    print(model,'peak/mean',stats['previous_ratio'],stats['oct_ratio'],'bytes',stats['bytes'])


if __name__=='__main__':
    if len(sys.argv) not in (3,4) or (len(sys.argv)==4 and sys.argv[3]!='--stellar-control'):
        raise SystemExit('usage: g451_repack.py MODEL RANKS [--stellar-control]')
    main(sys.argv[1],int(sys.argv[2]),len(sys.argv)==4)
