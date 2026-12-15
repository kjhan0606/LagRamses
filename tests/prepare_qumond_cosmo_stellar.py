"""Stage the bounded GRAFIC + effective SSP test from verified local inputs."""
import argparse
import hashlib
from pathlib import Path
import re
import shutil

from check_qumond_cosmo_step import write_fields

ARCHIVE = Path(__file__).resolve().parents[1]/"provenance/results/rar_native_stellar_1279381"
TABLES = ("phase0_yields.dat","history.nml","snia_effective_ssp_runtime.nml","legacy_yield_table_parser_only.asc")
# Z is also the O abundance. All four input values are exact in binary32.
Z = 1./512
PRIMORDIAL = {1:0., 2:.75, 3:.25, 6:0.}
ABUNDANCE = {1:Z, 2:.75, 3:.25-Z, 6:Z}


def digest(path):
    with path.open("rb") as stream:
        h = hashlib.sha256()
        for chunk in iter(lambda: stream.read(1<<20),b""):
            h.update(chunk)
        return h.hexdigest()


def namelist(mond):
    old = (ARCHIVE/"effective.nml").read_text()
    ssp, = re.findall(r"(?ims)^&stellar_enrichment_params\b.*?^/",old)
    ssp = re.sub(r"high_mass_history_path='[^']+'","high_mass_history_path='../ssp/history.nml'",ssp)
    template = Path(__file__).with_name("qumond_cosmo_step.nml.in").read_text()
    template,n = re.subn(r"(?ims)^&stellar_enrichment_params\b.*?^/",lambda m:ssp,template)
    if n!=1 or "/gpfs/" in template:
        raise ValueError("Unexpected SSP template")
    settings = {
        "@MOND@":".true." if mond else ".false.", "@STEPS@":"4",
        "pic=.false.":"pic=.true.", "nparttot=0":"nparttot=8192",
        "cooling=.false.":"""cooling=.true.
 cooling_method='original'
 cooling_varmax=256.
 haardt_madau=.true.
 J21=0.
 z_reion=8.5
 neq_chem=.false.
 delayed_cooling=.false.
 self_shielding=.false.""",
        "metal=.false.":"metal=.true.",
        "eps_star=0.":"""eps_star=0.3
 n_star=0.01
 del_star=0.
 m_star=0.1
 f_w=0.
 sf_virial=.false.
 sf_birth_properties=.false.""",
        "'no_yield_table.dat'":"'../ssp/legacy_yield_table_parser_only.asc'"}
    for key,value in settings.items():
        if template.count(key)!=1:
            raise ValueError("Unexpected template for "+key)
        template = template.replace(key,value)
    return template


def without_external(text):
    key = "g_ext_mond=0.,6d-9,0."
    if text.count(key)!=1 or text.count("g_ext_mond=")!=1:
        raise ValueError("Unexpected external field setting")
    return text.replace(key,"g_ext_mond=0.,0.,0.")


def stage(root, donor, *, zero=False, primordial=False):
    hashes = {name:key for key,name in (line.split() for line in (ARCHIVE/"inputs.sha256").read_text().splitlines())}
    if digest(ARCHIVE/"effective.nml")!=hashes["effective.nml"]:
        raise ValueError("SSP reference namelist changed")
    tables = root/"ssp"
    tables.mkdir()
    for name in TABLES:
        with (donor/name).open("rb") as src, (tables/name).open("xb") as dest:
            shutil.copyfileobj(src,dest)
        if digest(tables/name)!=hashes[name]:
            raise ValueError("SSP file mismatch for "+name)
    write_fields(root,127.,PRIMORDIAL if primordial else ABUNDANCE)
    for model in (["newtonian","qumond"] + (["qumond_zero"] if zero else [])):
        case = root/model
        case.mkdir()
        text = namelist(model!="newtonian")
        if primordial:
            text=text.replace(" nstepmax=4"," nstepmax=7").replace(" cooling_varmax=256."," cooling_varmax=4.")
        (case/"effective.nml").write_text(without_external(text) if model=="qumond_zero" else text)


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("root",type=Path)
    cli.add_argument("donor",type=Path)
    cli.add_argument("--zero-field",action="store_true")
    cli.add_argument("--primordial",action="store_true")
    args = cli.parse_args()
    stage(args.root,args.donor,zero=args.zero_field,primordial=args.primordial)
