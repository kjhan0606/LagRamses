"""Planning bounds on the nonvirial stellar branch, not measurements of evolved cells."""
from pathlib import Path
import hashlib
import json
import math
import re
from lcdm_g434_holdback import ordinary_ceiling, release_scale_factor

RESULTS=Path(__file__).resolve().parents[1]/"results"
MSUN=1.98847e33
MPC=3.08e24
X=.76
MH=1.66e-24
RHOC=1.88e-29


def limits(level,a,mean_n0,delta,nstar,quantum,sph,refine,box,eps):
    """Right-hand limit at the strict density boundary for a cold marked leaf."""
    dx=a*box/2**level
    per_n=(dx*MPC)**3*MH/(X*MSUN)
    physical=max(nstar,delta*mean_n0/a**3)
    density_mass=per_n*physical
    single=2*quantum/per_n
    score=refine*sph/per_n
    return dict(level=level,a=a,proper_kpc=dx*1.e3,threshold_nH=physical,
                threshold_gas_msun=density_mass,one_quantum_nH=single,
                limiting_nH=max(single,physical),gas_only_refinement_nH=score,
                max_quanta_at_threshold=math.floor(.5*density_mass/quantum),
                nominal_quanta_per_freefall=eps*density_mass/quantum)


def plan():
    path=RESULTS/"lcdm_g434_stellar_start_1752536/zoom/effective.nml"
    digest=hashlib.sha256(path.read_bytes()).hexdigest()
    if digest!="14b4b74c21065d4e3e5c975f463d7b2aa60d2b445057fad99fce4f8f7eb34136":
        raise ValueError("The physical branch or effective deck changed")
    def value(key):
        text,=re.findall(r"(?m)^\s*"+key+r"=(\S+)",path.read_text())
        return float(text.split("*")[-1].replace("d","e"))
    gas,matter,h=value("omega_b"),value("omega_m"),value("h0")/100
    geometry=json.loads((RESULTS/"g434_cool13_1752272/adaptive/header.json").read_text())
    box=geometry["levels"]["8"]["dx_mpc"]*256
    if not math.isclose(box*h,25.,rel_tol=1e-6):
        raise ValueError("Unexpected box")
    pilot=json.loads((RESULTS/"ddo154_force_grid_1749741/profile.json").read_text())
    radii=[pilot["field_radii_kpc"][i] for i in pilot["scored_indices"]]
    gap=min(y-x for x,y in zip(radii,radii[1:]))
    mass_unit=matter*RHOC*h*h*(box*MPC)**3/MSUN
    sph=mass_unit*gas/matter/2**36
    quantum=value("m_star")*sph
    mean=gas*RHOC*h*h*X/MH
    def row(level,a):
        return limits(level,a,mean,value("del_star"),value("n_star"),quantum,sph,
                      value("m_refine"),box,value("eps_star"))
    cases=[]
    for cap in (13,17,18,19,20,21):
        release=release_scale_factor(cap,cap)
        epochs=sorted(set([.01,.02,.05,.1,.2,.5,1.]+([release] if release else [])))
        sequence=[row(ordinary_ceiling(a,cap),a) for a in epochs]
        last=sequence[-1]
        cases.append(dict(cap=cap,first_allowed_a=release,permitted_ceiling=sequence,
                          diagonal_below_gap_z0=math.sqrt(3)*last["proper_kpc"]<gap))
    return dict(deck_sha256=digest,box_mpc=box,gas_L12_msun=sph,stellar_quantum_msun=quantum,
                CDM_L12_msun=mass_unit*(1-gas/matter)/2**36,
                switch_redshift=(value("n_star")/(mean*value("del_star")))**(1/3)-1,
                ddo154_min_gap_kpc=gap,initial_L12=row(12,.01),cases=cases)


if __name__=="__main__":
    data=plan()
    print(json.dumps(data,indent=2,allow_nan=False))
    with Path("bounds.tsv").open("x") as file:
        print("cap","z","level","proper_kpc","nH_threshold","nH_one_quantum","nH_gas_refine",
              "Mgas_threshold","cap_quanta","mean_quanta_per_tff",sep="\t",file=file)
        for group in data["cases"]:
            for r in group["permitted_ceiling"]:
                print(group["cap"],f'{1/r["a"]-1:.6g}',r["level"],
                      *(f'{r[k]:.7g}' for k in ("proper_kpc","threshold_nH","one_quantum_nH",
                        "gas_only_refinement_nH","threshold_gas_msun","max_quanta_at_threshold",
                        "nominal_quanta_per_freefall")),sep="\t",file=file)
