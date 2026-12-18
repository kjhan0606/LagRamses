"""Extend the validated L13 diagnostic decks by one level at fixed box size."""
import sys
from pathlib import Path

model=sys.argv[1]
if model not in ("l","q","n"):
    raise ValueError("Select LCDM, QUMOND, or Newtonian baryons")
deck=Path(sys.argv[2]).read_text()
if model=="l":
    changes={
        "! Peak control, z=99 L8-13 ICs, L14 allowed.":"! Compact pilot, z=99 L8-14 ICs, L15 allowed.",
        "  initfile(6)='ic13'":"  initfile(6)='ic13'\n  initfile(7)='ic14'",
        "  levelmax=14":"  levelmax=15",
        "  rar_birth_level=13":"  rar_birth_level=14",
        # Twice the finest CDM particle mass in code units.
        "  mass_cut_refine=3.06858662690203076d-12":"  mass_cut_refine=3.83573328362753845d-13",
    }
else:
    # The IC mass unit decreases by eight. Keep the same overdensity
    # threshold at every level, including the new L13 -> L14 transition.
    changes={
        ' initfile(6)="ic13"':' initfile(6)="ic13"\n initfile(7)="ic14"',
        " levelmax=13":" levelmax=14",
        " nsubcycle=6*1":" nsubcycle=7*1",
        " nexpand=6*0":" nexpand=7*0",
        " m_refine=262144.,32768.,4096.,512.,64.":" m_refine=2097152.,262144.,32768.,4096.,512.,64.",
    }
    if model=="n":
        changes[" use_mond=.true."]=" use_mond=.false."
for old,new in changes.items():
    if deck.count(old+"\n")!=1:
        raise ValueError("Unexpected L13 deck at "+old)
    deck=deck.replace(old+"\n",new+"\n")
sys.stdout.write(deck)
