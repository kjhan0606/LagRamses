"""One-rank z49 diagnostic for the fixed 16/32 through 128/256 adiabatic parent pair."""
import json
from pathlib import Path
import re
import sys

import numpy as np
from scipy.io import FortranFile


def settings(template,branch):
    """One complete adiabatic step, with identical gas files for both gas-only controls."""
    if branch not in ("newtonian","qumond","lcdm"):
        raise ValueError("Unknown parent branch")
    mixed = branch=="lcdm"
    omega = .315 if mixed else .0493017
    updates = {" pic=.false.":" pic=.true." if mixed else " pic=.false.",
               " nparttot=0":" nparttot=10000" if mixed else " nparttot=0",
               " omega_b=0.0493017":f" omega_b={float(np.float32(.0493017)):.17g}",
               " omega_m=0.0493017":f" omega_m={float(np.float32(omega)):.17g}",
               " omega_l=0.9506983":f" omega_l={float(np.float32(1-omega)):.17g}",
               " nstepmax=@STEPS@":" nstepmax=1",
               " use_mond=@MOND@":" use_mond=.true." if branch=="qumond" else " use_mond=.false.",
               " levelmin=3":" levelmin=4",
               " g_ext_mond=0.,6d-9,0.":" g_ext_mond=0.,0.,0.",
               " initfile(1)='../ic3'":None," initfile(2)='../ic4'":" initfile(1)='../ic4'",
               " initfile(3)='../ic5'":" initfile(2)='../ic5'"}
    lines = template.splitlines()
    for key in updates:
        if lines.count(key)!=1:
            raise ValueError(f"Changed template setting {key}")
    out = [updates.get(line,line) for line in lines if updates.get(line,line) is not None]
    for key in ("cosmo=.true.","hydro=.true.","poisson=.true.","use_fftw=.true.",
                "abort_on_mg_nonconvergence=.true.","levelmax=5","ic_refmap_fixed=.true.",
                "noutput=1","aout=1.1","tout=1.0d100","foutput=1000000000","fbackup=1000000000",
                "cooling=.false.","metal=.false.","sink=.false.","rt=.false.","dust_mass_enabled=.false.",
                "t_star=0.","eps_star=0.","nsubcycle=3*1"):
        if out.count(" "+key)!=1 or sum(x.strip().startswith(key.split("=")[0]+"=") for x in out)!=1:
            raise ValueError(f"Unexpected first-step policy {key}")
    return "\n".join(out)+"\n"


def reference(folder,branch,*,leaf_density=None,base=4,box_mpc_h=25.):
    """Integrate original GRAFIC records over leaves before any gas kicks."""
    if not np.isfinite(box_mpc_h) or box_mpc_h <= 0 or (branch != "shear" and box_mpc_h != 25.):
        raise ValueError("Only zero-force tests vary the comoving box")
    omega = {"lcdm":.315,"shear":.315,"qumond":.0493017,"newtonian":.0493017}[branch]
    total = np.zeros(4)
    absolute = np.zeros(4)
    if base not in (4,5,6,7) or (base==7 and branch not in ("qumond","newtonian")):
        raise ValueError("Unsupported AMR pair")
    for lev in (base,base+1):
        n = 2**lev
        header = np.float32([box_mpc_h/.6736/n,0,0,0,.02,omega,1-omega,67.36,.0493017]).astype(float)
        def read(key):
            path = folder/f"ic{lev}"/("ic_"+key)
            if path.stat().st_size!=56+n*(8+4*n*n):
                raise ValueError("Unexpected GRAFIC size")
            with FortranFile(path,"r") as stream:
                raw = stream.read_record("u1")
                np.testing.assert_array_equal(raw[:12].view("<i4"),[n]*3)
                np.testing.assert_array_equal(raw[12:].view("<f4"),header)
                field = np.stack([stream.read_reals("<f4").reshape(n,n) for _ in range(n)])
            if not np.isfinite(field).all():
                raise ValueError("Nonfinite GRAFIC field")
            return field.astype(float)
        inside = np.zeros((n,)*3,bool)
        i = n//8
        inside[3*i:5*i,3*i:5*i,3*i:5*i] = True
        mask = read("refmap")
        np.testing.assert_array_equal(mask,inside if lev==base else np.zeros_like(inside))
        use = ~inside if lev==base else inside
        delta = read("deltab")
        if delta.min()<=-.9:
            raise ValueError("Unexpected density floor")
        if leaf_density is not None:
            # GRAFIC planes are indexed z,y,x. Export centres are x,y,z.
            leaf_density[lev] = (1.+delta.T)*header[-1]/header[5]
        gas = (1.+delta[use])*header[-1]/header[5]/n**3
        unit = header[7]*header[0]*n/header[4]
        fields = np.vstack([gas]+[gas*read("velb"+d)[use]/unit for d in "xyz"])
        total += fields.sum(axis=1)
        absolute += abs(fields).sum(axis=1)
    return total,absolute,0. if branch=="shear" else 1.-header[-1]/header[5]


def initial_gas_pair(folder,q,n):
    """Check each source address and the common first Poisson solution."""
    if q.shape!=(4544,13) or n.shape!=q.shape or not np.isfinite([q,n]).all():
        raise ValueError("Invalid initial composite fields")
    np.testing.assert_array_equal(q[:,:8],n[:,:8])
    density = {}
    reference(folder,"qumond",leaf_density=density)
    result = {}
    for lev,field in density.items():
        rows = q[q[:,1]==lev]
        size = 2**lev
        index = np.floor(rows[:,2:5]*size).astype(int)
        np.testing.assert_array_equal(rows[:,2:5]*size,index+.5)
        mask = np.zeros_like(field,dtype=bool)
        mask[3*size//8:5*size//8,3*size//8:5*size//8,3*size//8:5*size//8] = True
        ordered = index[np.lexsort(index.T[::-1])]
        np.testing.assert_array_equal(ordered,np.argwhere(mask if lev==5 else ~mask))
        expected = field[tuple(index.T)]
        np.testing.assert_allclose(rows[:,6],expected,atol=0.,rtol=2.e-12,
                                   err_msg="Initial gas density differs from GRAFIC")
        result[str(lev)] = dict(leaves=len(rows),max_abs_error=float(np.max(abs(rows[:,6]-expected))))
    return dict(density_by_level=result,identical_newtonian_potential=True)


def mass64(record,position,cold,serial):
    """Check the independent sum, mass classes, and the measured child-list size."""
    tok=record.split()
    phase='paired_end' if position%2 else 'paired_begin'
    if len(tok)!=11 or tok[:2]!=['RAR_CDM_EXACT_V2',phase]:
        raise ValueError('Wrong inventory stage')
    step,coarse,fine,child,repeat,stale,tails=map(int,tok[2:9])
    if step!=position//2 or (coarse,fine)!=(258048,32768) or not 0<=child<=coarse+fine:
        raise ValueError('Wrong particle counts')
    if repeat!=(child if position else 0):
        raise ValueError('Incorrect ancestor visits')
    if not 0<=stale<=repeat or (position%2 and stale):
        raise ValueError('Unexpected repeated address within a merged child list')
    # V2 halts on any invalid parent link, nonzero bad address, or
    # invalid fresh child list. The only exception is the zero sentinel in
    # retired fine lists at paired_begin after the parent list is rebuilt.
    if not 0<=tails<=4096 or (tails and (position==0 or position%2)):
        raise ValueError('Null tail outside a retired fine list')
    precise,ordinary=map(float,tok[-2:])
    if not np.isfinite([precise,ordinary,serial,cold]).all() or cold<=0:
        raise ValueError('Invalid reported mass')
    np.testing.assert_allclose(precise,cold,rtol=2.e-12,atol=0.)
    np.testing.assert_allclose(ordinary,serial,rtol=2.e-15,atol=0.)
    # The sum of n positive binary64 numbers incurs at most gamma_(n-1).
    nu=(coarse+fine-1)*2.**-53
    if abs(ordinary-precise)>abs(precise)*nu/(1.-nu):
        raise ValueError('Serial sum outside roundoff bound')
    return repeat,precise,tails


def verify(log,folder,branch,*,steps=1,base=4,box_mpc_h=25.):
    expected,budget,cold = reference(folder,branch,base=base,box_mpc_h=box_mpc_h)
    factor = 8**(base-4)
    # The last pass starts, then update_time stops before its endpoint.
    if steps<1:
        raise ValueError("Expected at least one complete step")
    parts = re.split(r"RAR_GLOBAL_INVENTORY_V1\s*(paired_begin|paired_end)\s+",log)
    if parts[1::2]!=["paired_begin","paired_end"]*steps+["paired_begin"] or "Run completed" not in parts[-1]:
        raise ValueError("Missing or out-of-order paired inventory")
    records = []
    witness = []
    if base==6 and branch=="lcdm":
        import os
        path = os.environ.get("RAR_CDM64_WITNESS")
        if not path:
            raise ValueError("The 64/128 LCDM inventory requires a matched precision replay")
        witness=Path(path).read_text().splitlines()
        if len(witness)!=2*steps+1:
            raise ValueError("Incomplete mass and child-list witness")
    for position,chunk in enumerate(parts[2::2]):
        step=position//2
        tokens = chunk.replace("D","E").split()
        if len(tokens)<3 or int(tokens[0])!=step or int(tokens[2])!=18:
            raise ValueError("Unexpected adiabatic inventory layout")
        epoch = float(tokens[1])
        values = np.array(tokens[3:33],float)
        if len(values)!=30 or not np.isfinite(values).all() or not 0<epoch<1:
            raise ValueError("Invalid inventory")
        leaves,count,mass = values[18:21]
        # merge_tree_fine attaches fine particle lists to parents without
        # clearing the child list. The ledger counts repeated visits separately.
        # In this fixed two-level fixture the central patch holds one particle per fine leaf initially.
        expected_visits=512*factor if branch=="lcdm" and records else 0
        audit_mass=mass
        null_tails=0
        if witness:
            expected_visits,audit_mass,null_tails=mass64(witness[position],position,cold,mass)
        if (leaves!=4544*factor or count!=(4544*factor if branch=="lcdm" else 0)
                or values[26]!=expected_visits or np.any(values[21:26]!=0) or values[27]!=null_tails or np.any(values[28:]!=0)):
            raise ValueError("Incorrect leaf count, particle family or tree integrity")
        np.testing.assert_allclose(audit_mass,cold,atol=0,rtol=2.e-12)
        if values[0]<=0 or values[4]<=0:
            raise ValueError("Invalid integrated mass or energy")
        if not records:
            np.testing.assert_allclose(epoch,float(np.float32(.02)),rtol=1.e-10,atol=0)
            if np.any(abs(values[:4]-expected)>2.e-11*budget+1.e-18):
                raise ValueError("Wrong gas mass or momentum at initialization")
        records.append(dict(step=step,a=epoch,gas=values[:5].tolist(),cdm_mass=audit_mass,original_sum=mass,ancestor_visits=int(values[26]),retired_null_tails=int(values[27])))
    for left,end,right in zip(records[::2][:-1],records[1::2],records[2::2],strict=True):
        if not left["a"]<end["a"] or end["a"]!=right["a"]:
            raise ValueError("Unexpected step clock")
        np.testing.assert_allclose(end["gas"],right["gas"],atol=2.e-18,rtol=2.e-12)
    return dict(branch=branch,reference=expected.tolist(),records=records,
                relative_gas_mass_change=[row["gas"][0]/expected[0]-1 for row in records],
                scope="Initial mass and momentum check. Later gas mass changes are measurements.")


if __name__=="__main__":
    path,folder,branch = sys.argv[1:]
    print(json.dumps(verify(Path(path).read_text(),Path(folder),branch),indent=2,allow_nan=False))
