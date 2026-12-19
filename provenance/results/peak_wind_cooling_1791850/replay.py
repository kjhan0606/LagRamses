"""Isolated replay of measured young wind deliveries in the native solver."""
from collections import defaultdict
import csv
import json
import math
from pathlib import Path
import shlex
import struct
import subprocess
import sys


def prepare(build):
    # Take only the original compiler flags. Resolve paths to the verified
    # build and never run the log as a shell command.
    src=build/"source"
    lines=(build/"make.log").read_text().splitlines()
    flags,=[shlex.split(l) for l in lines if l.startswith("mpiifx ") and
            " -c ../patch/cuRamses/cooling_fine.kjhan.f90 " in l]
    link,=[shlex.split(l) for l in lines if l.startswith("mpiifx -qopenmp amr_parameters.") and
           " -o ramses_final3d " in l]
    assert link.count("cooling_fine.kjhan.o")==1
    index=link.index("-o")
    assert all(x.endswith(".o") and Path(x).name==x for x in link[2:index])
    for j in range(2,index):
        if link[j]!="cooling_fine.kjhan.o":
            link[j]=str(src/"bin"/link[j])
    flags=flags[:flags.index("-c")]
    flags[flags.index("-I../patch/lagRamses")]="-I"+str(src/"patch/lagRamses")
    flags.extend(["-I"+str(src/"bin"),"-c","diagnostic.f90","-o","cooling_fine.kjhan.o"])
    pure=(src/"patch/cuRamses/cooling_fine.kjhan.f90").read_text()
    anchor="           thermal_cells(5)=thermal_cells(5)+batch_extended"
    assert pure.count(anchor)==1
    hook="""           if(.not.batch_failed.and.ilevel==7.and.nstep_coarse>=194) &
                call wind_cooling_replay(nleaf,ind_leaf,nH,T2,Zsolar,boost,dtcool,delta_T2,scale_T2,vol_loc)
"""
    Path("diagnostic.f90").write_text(pure.replace(anchor,hook+anchor)+"\n"+Path("probe.f90").read_text())
    Path("commands.txt").write_text(shlex.join(flags)+"\n"+shlex.join(link)+"\n")
    for args in (flags,link):
        subprocess.run(args,check=True)


def targets(folder):
    events=json.loads(Path("precision.json").read_text())["continuous"]["enriched"]
    traced={(row["id"],row["step"]):row for row in events}
    assert len(traced)==len(events)==12
    cells=defaultdict(list)
    seen=set()
    for r in range(4):
        with (folder/f"rank_{r}.log").open() as stream:
            for line in stream:
                if not line.startswith("RAR_RETURN_ROW_V1 "):
                    continue
                _,rank,i,k,c,*raw=line.split()
                k,i,c=int(k),int(i),int(c)
                assert int(rank)==r+1
                v,m,*data=[struct.unpack(">d",bytes.fromhex(h))[0] for h in raw]
                assert len(data)==57
                rem=0.
                if (i,k) in traced:
                    assert (i,k) not in seen
                    seen.add((i,k))
                    rem=traced[i,k]["residual_msun"]/(v*m)
                    assert math.isclose(data[19+5]*v*m,traced[i,k]["metal_field_msun"],rel_tol=1e-12)
                cells[r+1,k,c].append((i,rem,data[38],data[43],v*m))
    assert seen==traced.keys()
    result=[]
    for key,items in sorted(cells.items()):
        remove=math.fsum(t[1] for t in items)
        if remove<=0:
            continue
        _,_,rho,z,unit=items[-1]
        assert 0<remove<z
        result.append((*key,rho,z,remove,unit*rho))
    assert result
    return result


def mixtures():
    with open("grid.csv") as stream:
        rows=[r for r in csv.DictReader(stream) if int(r["age_yr"])==1000000]
    assert len(rows)==11
    triples=[]
    for row in rows:
        # At fixed total gas mass, replace the same fraction with winds from
        # a coeval stellar population with birth mass 1% of the gas mass.
        z=float(row["z"])
        eject=0.01*float(row["wind_per_initial"])
        assert 0<eject<1
        base=z*(1-eject)
        triples.append((z,base+eject*float(row["effective_z"]),base+eject*float(row["tracked_z"])))
    return triples


def check():
    with open("targets.txt") as stream:
        count=int(next(stream))
        expected=[list(map(float,line.split())) for line in stream]
    assert count==len(expected)
    rows=[]
    seen=set()
    inputs={}
    mix={}
    def number(h):
        return struct.unpack(">d",bytes.fromhex(h))[0]
    for rank in range(4):
        with open(f"run/rank_{rank}.log") as stream:
            for line in stream:
                if line.startswith("RAR_WIND_MIX_V1 "):
                    _,j,l,*out=line.split()
                    key=(int(j),int(l))
                    assert key not in mix and len(out)==3
                    mix[key]=list(map(float,out))
                if line.startswith("RAR_WIND_INPUT_V1 "):
                    _,r,k,c,x,y,a,b=line.split()
                    key=(r,k,c)
                    assert key not in inputs and x==y
                    # The seed search converts the passive metal density
                    # to a fraction and back, even with no accepted seed.
                    rho,actual,previous=map(number,(x,a,b))
                    assert actual==(previous/rho)*rho,(key,x,a,b)
                    inputs[key]=(rho,actual,previous)
                if not line.startswith("RAR_WIND_COOL_V1 "):
                    continue
                _,r,k,c,j,*fields=line.split()
                j=int(j)
                assert j not in seen and 1<=j<=count and int(r)==rank+1
                seen.add(j)
                target=expected[j-1]
                assert target[:3]==list(map(int,[r,k,c]))
                density,pre_cool,post_return=inputs[r,k,c]
                assert density==target[3] and post_return==target[4]
                values=list(map(float,fields))
                assert all(map(math.isfinite,values))
                nh,t,b,dt,z,lo,live,unit,volume,gas,full,omit,zero,solar,hot,hotomit,hotsolar,zref=values
                assert min(nh,t,dt,unit,gas)>0 and b==1 and volume==2**-21
                assert 0<=lo<z and gas==target[6]
                assert math.isclose(zref,struct.unpack("f",struct.pack("f",.02))[0],rel_tol=1e-14),zref
                assert math.isclose(z,pre_cool/density/zref,rel_tol=1e-14)
                assert math.isclose(lo,(pre_cool-target[5])/density/zref,rel_tol=1e-14)
                assert abs(full-live)<1.e-12*t and min(t+full,t+omit,t+zero,t+solar)>0
                rows.append(dict(target=j,rank=int(r),step=int(k),cell=int(c),gas_msun=gas,nH=nh,
                                 seed_ulp=(pre_cool-post_return)/math.ulp(post_return),
                                 T_over_mu_K=t,seconds=dt,z_full=z*zref,z_omit=lo*zref,
                                 live_delta_K=live,repeat_minus_live_K=full-live,
                                 delta_K=full,omit_delta_K=omit,zero_delta_K=zero,solar_delta_K=solar,
                                 change_K=omit-full,rel_thermal=abs(omit-full)/(t+full),
                                 hot_K=hot,hot_omit_K=hotomit,hot_solar_K=hotsolar))
    assert len(rows)==len(inputs)==count
    assert len(mix)==11*count
    with open("mixtures.csv","w",newline="") as stream:
        w=csv.writer(stream,lineterminator="\n")
        w.writerow(["z","z_full","z_tracked","max_abs_change_K","max_rel_thermal","max_abs_full_vs_birth_K"])
        for l,abundances in enumerate(mixtures(),1):
            responses=[]
            for row in rows:
                a,b,c=mix[row["target"],l]
                T=row["T_over_mu_K"]
                assert all(math.isfinite(x) and T+x>0 for x in (a,b,c))
                responses.append((abs(b-c),abs(b-c)/(T+b),abs(b-a)))
            w.writerow([*abundances,*map(max,zip(*responses))])
    with open("cool.csv","w",newline="") as stream:
        w=csv.DictWriter(stream,fieldnames=rows[0].keys(),lineterminator="\n")
        w.writeheader()
        w.writerows(sorted(rows,key=lambda e:(e["step"],e["cell"])))
    report=dict(cells=count,active=sum(row["change_K"]!=0 for row in rows),
                seed_conversion_count=sum(row["seed_ulp"]!=0 for row in rows),
                max_seed_ulp=max(abs(row["seed_ulp"]) for row in rows),
                rel_to_actual_step=max(abs(row["change_K"]/row["delta_K"]) for row in rows if row["delta_K"]),
                max_all_metal_change_K=max(abs(row["zero_delta_K"]-row["delta_K"]) for row in rows),
                solar_change_K=max(abs(row["solar_delta_K"]-row["delta_K"]) for row in rows),
                hot_change_K=max(abs(row["hot_omit_K"]-row["hot_K"]) for row in rows),
                hot_solar_change_K=max(abs(row["hot_solar_K"]-row["hot_K"]) for row in rows))
    for name in ("gas_msun","nH","T_over_mu_K","seconds","z_full","z_omit","live_delta_K",
                 "repeat_minus_live_K","change_K","rel_thermal"):
        report[name]=[min(row[name] for row in rows),max(row[name] for row in rows)]
    print(json.dumps(report,indent=2,allow_nan=False))


if sys.argv[1]=="prepare":
    data=targets(Path(sys.argv[2])/"continuous")
    with open("targets.bin","wb") as writer:
        writer.write(struct.pack("<i",len(data)))
        for a in data:
            writer.write(struct.pack("<iii4d",*a))
        for column in zip(*mixtures()):
            writer.write(struct.pack("<11d",*column))
    with open("targets.txt","w") as writer:
        print(len(data),file=writer)
        for a in data:
            print(*a,file=writer)
    prepare(Path(sys.argv[3]))
elif sys.argv[1]=="check":
    check()
else:
    raise ValueError(sys.argv)
