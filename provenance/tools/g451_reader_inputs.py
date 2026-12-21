"""Stage the gas composition and model-specific tracer slots in verified paired zoom ICs."""
import json
from pathlib import Path
import re
import sys

import numpy as np
from lcdm_g434_metal_layout import stage, uniform_files
from peak_r2_capacity import hierarchy


def deck(source, model, target="g451"):
    text = source.read_text()
    # The box is four times smaller than q_PP. Drop two IC and AMR levels
    # to preserve the physical cell widths and the stellar birth resolution.
    text = re.sub(r"^! L8-14 q_PP.*$", f"! {target.upper()} z=99 paired reader and first step.", text, flags=re.M)
    for index in (6, 7):
        text, n = re.subn(rf"(?m)^\s*initfile\({index}\)=['\"]ic{index+7}['\"]\s*\n", "\n",text)
        assert n == 1
    updates = dict(nstepmax="1",nsubcycle="13*1",levelmax="20",rar_birth_level="20",
                   aout="1.1",foutput="1000000000")
    if model == "q":
        updates.update(nexpand="13*0",m_refine="32768.,4096.,512.,64.,9*8.")
    else:
        # Two finest CDM masses in units of total box mass.
        mass = 2*(1-.0493017/.315)/8**12
        updates.update(match_aout=".false.",mass_cut_refine=f"{mass:.17e}")
    for key,value in updates.items():
        text,n=re.subn(rf"(?m)^([ \t]*{key}=)[^\n]+$",lambda m:m[1]+value,text)
        assert n==1,key
    settings = {line.strip().lower() for line in text.splitlines()}
    assert {"nrestart=0","levelmin=8","noutput=1","tout=1.0d100","fbackup=1000000000",
            "hydro=.true.","poisson=.true.","cosmo=.true.","use_fftw=.true.",
            "abort_on_mg_nonconvergence=.true.","metal=.true.","cooling=.true.",
            "eps_star=0.01","sink=.true.","agn=.true.","dust_mass_enabled=.false.",
            "radiation_transport='none'"} <= settings
    return text


def run(seed, target="g451"):
    if target not in ("g434", "g451", "g470", "g1059"):
        raise ValueError(f"Unsupported target {target}")
    levels = range(8,13)
    parent = {model:json.loads((seed/(model+".json")).read_text()) for model in "lq"}
    count = sum(1 for line in (seed/"points.txt").read_text().splitlines() if line.strip() and not line.lstrip().startswith("#"))
    assert count > 0
    assert parent["l"][-1]["fully_refined_trace_cells"] == parent["q"][-1]["fully_refined_trace_cells"] == count
    marked={r["level"]:dict(marked_cells=r["marked"]) for r in parent["l"]}
    assert {r["level"]:dict(marked_cells=r["marked"]) for r in parent["q"]}==marked
    rows=[s.replace("  l/","  ") for s in (seed/"fields.sha256").read_text().splitlines() if "  l/ics/" in s]
    Path("l/selected_inputs.sha256").write_text("\n".join(rows)+"\n")
    Path("l/matched.json").write_text(json.dumps(dict(marked,box_mpc_h=25,finest_ic=12))+"\n")
    # Three LCDM and four QUMOND uniform fields use the same plane layout.
    expected_bytes = 7 * sum((seed/"l/ics"/f"level_{i:03}"/"ic_refmap").stat().st_size
                             for i in levels)
    if expected_bytes >= 6*1024**3:
        raise ValueError(f"Composition fields exceed the staging budget: {expected_bytes} bytes")
    stage(Path("l"),seed/"l",primordial=True,levels=levels)
    budget=0
    for i in levels:
        q,l=[Path(m,f"ic{i}") for m in "ql"]
        q.mkdir()
        native=seed/"q/ics"/f"level_{i:03}"
        for field in ("refmap","deltab","velbx","velby","velbz"):
            (q/("ic_"+field)).symlink_to((native/("ic_"+field)).resolve(strict=True))
        (q/"ic_pvar_00014").symlink_to("ic_refmap")
        uniform_files(l,{1:0.})
        uniform_files(q,{1:0.,2:.76,3:.24,13:i/128.})
        for d,chem in ((l,{1:0.,2:.76,3:.24}),(q,{1:0.,2:.76,3:.24,13:i/128.})):
            uniform_files(d,chem,check=True)
            with (d/"ic_refmap").open("rb") as stream:
                hdr=stream.read(56)
            for field in d.iterdir():
                with field.open("rb") as stream:
                    assert stream.read(56)==hdr
                if not field.is_symlink():
                    budget+=field.stat().st_size
    assert budget == expected_bytes
    result=hierarchy(Path("."))
    assert result["octs"]<40000000 and result["cdm"]<256000000
    for b in "lq":
        Path(b,"effective.nml").write_text(deck(Path(f"donor_{b}.nml"),b,target))
    return dict(target=target, fully_refined_trace_cells=count, initial_lcdm_hierarchy=result, chemistry_bytes=budget,initial_ic_levels=[8,12],
                comoving_birth_cell_pc=25e6/.6736/2**20,initial_cdm_mass_msun=2.77536627e11*(.315-.0493017)*25**3/(.6736*8**12),
                tracer_slots={"l":{"mask":13},"q":{"mask":14,"initial_level_over_128":13}},
                scope="Predicted LCDM initial hierarchy. Confirmation requires the lagRamses reader.")


if __name__=="__main__":
    print(json.dumps(run(Path(sys.argv[1]), *sys.argv[2:]),indent=2))
