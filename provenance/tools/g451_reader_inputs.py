"""Stage the gas composition and model-specific tracer slots in verified paired zoom ICs."""
import json
from pathlib import Path
import re
import sys
import shutil

import numpy as np
from lcdm_g434_metal_layout import stage, uniform_files
from peak_r2_capacity import hierarchy


def allocation(hierarchy):
    """Reserve headroom above the predicted mesh and collisionless inventory."""
    octs = max(40_000_000, (5*hierarchy["octs"]+3)//4)
    cdm = max(256_000_000, (5*hierarchy["cdm"]+3)//4)
    return {"l": dict(ngridtot=octs, nparttot=cdm),
            "q": dict(ngridtot=octs, nparttot=4194304)}


def deck(source, model, target="g451", *, finest=12, capacity=None):
    text = source.read_text()
    # The box is four times smaller than q_PP. Drop two IC and AMR levels
    # to preserve the physical cell widths and the stellar birth resolution.
    text = re.sub(r"^! L8-14 q_PP.*$", f"! {target.upper()} z=99 paired reader and first step.", text, flags=re.M)
    for index in range(finest-6, 8):
        text, n = re.subn(rf"(?m)^\s*initfile\({index}\)=['\"]ic{index+7}['\"]\s*\n", "\n",text)
        assert n == 1
    updates = dict(nstepmax="1",nsubcycle="13*1",levelmax="20",rar_birth_level="20",
                   aout="1.1",foutput="1000000000")
    if model == "q":
        refinement = [f"{8**(finest+1-level)}." for level in range(8, finest)]
        refinement.append(f"{21-finest}*8.")
        updates.update(nexpand="13*0",m_refine=",".join(refinement))
    else:
        # Two finest CDM masses in units of total box mass.
        mass = 2*(1-.0493017/.315)/8**finest
        updates.update(match_aout=".false.",mass_cut_refine=f"{mass:.17e}")
    if capacity is not None:
        updates.update({key:str(value) for key,value in capacity.items()})
        if model == "l":
            updates.update(ngridmax="0", npartmax="0")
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


def run(seed, target="g451", mask_mode="native", finest=12):
    finest = int(finest)
    if target not in ("g434", "g451", "g470", "g1059", "g487", "g503"):
        raise ValueError(f"Unsupported target {target}")
    assert finest == 12 or (finest == 13 and target == "g451" and mask_mode == "native")
    levels = range(8,finest+1)
    parent = {model:json.loads((seed/(model+".json")).read_text()) for model in "lq"}
    assert all([row["level"] for row in receipt] == list(levels) for receipt in parent.values())
    count = sum(1 for line in (seed/"points.txt").read_text().splitlines() if line.strip() and not line.lstrip().startswith("#"))
    assert count > 0
    assert parent["l"][-1]["fully_refined_trace_cells"] == parent["q"][-1]["fully_refined_trace_cells"] == count
    marked={r["level"]:dict(marked_cells=r["marked"]) for r in parent["l"]}
    assert {r["level"]:dict(marked_cells=r["marked"]) for r in parent["q"]}==marked
    rows=[s.replace("  l/","  ") for s in (seed/"fields.sha256").read_text().splitlines() if "  l/ics/" in s]
    Path("l/selected_inputs.sha256").write_text("\n".join(rows)+"\n")
    if mask_mode not in ("native","compact"):
        raise ValueError(mask_mode)
    if target in ("g487","g503") and mask_mode != "compact":
        raise ValueError("Full rectangular mask exceeds reader capacity")
    file_bytes=sum((seed/"l/ics"/f"level_{i:03}"/"ic_refmap").stat().st_size for i in levels)
    expected_bytes=7*file_bytes
    planned=expected_bytes + (2*file_bytes if mask_mode=="compact" else 0)
    if shutil.disk_usage(".").free < planned + 2*1024**3:
        raise ValueError(f"Insufficient space for {planned} bytes of reader fields")
    mask_dir=None
    mask_info={}
    if mask_mode=="compact":
        from zoom_compact_mask import compact_masks
        counts,mask_info=compact_masks(seed,target)
        marked={i:dict(marked_cells=counts[i]) for i in levels}
        mask_dir=Path("compact/l")
        assert mask_info["trace_parent_cells"]==count
    Path("l/matched.json").write_text(json.dumps(dict(marked,box_mpc_h=25,finest_ic=finest))+"\n")
    stage(Path("l"),seed/"l",primordial=True,levels=levels,mask_dir=mask_dir)
    budget=0
    for i in levels:
        q,l=[Path(m,f"ic{i}") for m in "ql"]
        q.mkdir()
        native=seed/"q/ics"/f"level_{i:03}"
        for field in ("refmap","deltab","velbx","velby","velbz"):
            source=native/("ic_"+field)
            if field=="refmap" and mask_mode=="compact":
                source=Path("compact/q",f"mask_{i:03}")
            (q/("ic_"+field)).symlink_to(source.resolve(strict=True))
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
    if mask_mode=="compact":
        assert sum(f.stat().st_size for f in Path("compact").glob("*/*"))==2*file_bytes
    result=hierarchy(Path("."))
    if finest == 12:
        assert result["octs"]<40000000 and result["cdm"]<256000000
        capacities = {}
    else:
        capacities = allocation(result)
    for b in "lq":
        text = deck(Path(f"donor_{b}.nml"),b,target,finest=finest,capacity=capacities.get(b))
        Path(b,"effective.nml").write_text(text)
    if target in ("g487","g503"):
        baseline=json.loads(Path("mask_capacity.json").read_text())[target]["trace_pad_4"]
        for key in ("cdm","octs"):
            assert result[key]==baseline[key]
    return dict(target=target,mask_mode=mask_mode,mask_geometry=mask_info,planned_reader_bytes=planned, fully_refined_trace_cells=count, initial_lcdm_hierarchy=result, chemistry_bytes=budget,initial_ic_levels=[8,finest],
                comoving_birth_cell_pc=25e6/.6736/2**20,initial_cdm_mass_msun=2.77536627e11*(.315-.0493017)*25**3/(.6736*8**finest),
                **({"reader_capacity":capacities} if capacities else {}),
                tracer_slots={"l":{"mask":13},"q":{"mask":14,"initial_level_over_128":13}},
                scope="Predicted LCDM initial hierarchy. Confirmation requires the lagRamses reader.")


if __name__=="__main__":
    print(json.dumps(run(Path(sys.argv[1]), *sys.argv[2:]),indent=2))
