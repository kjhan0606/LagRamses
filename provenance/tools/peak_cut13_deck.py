"""Remove one refinement layer from the completed L14 experiment."""
from pathlib import Path
import sys

model,steps=sys.argv[1:3]
assert model in ('q','n') and steps in ('1','9','17','161')
s=Path(sys.argv[3]).read_text()
for old,new in [
    (' levelmax=14',' levelmax=13'),(' nsubcycle=7*1',' nsubcycle=6*1'),
    (' nexpand=7*0',' nexpand=6*0'),(' ngridtot=40000000',' ngridtot=16000000'),
    (' initfile(7)="ic14"',None),(' rar_birth_level=14',' rar_birth_level=13'),
    (' m_refine=2097152.,262144.,32768.,4096.,512.,64.',' m_refine=262144.,32768.,4096.,512.,64.'),
    (' use_mond=.true.',' use_mond=.'+('true' if model=='q' else 'false')+'.'),
    (' nstepmax=9',' nstepmax='+steps),
    (' foutput=8',' foutput='+('1000000000' if steps=='1' else str(int(steps)-1)))]:
    assert s.count(old+'\n')==1,old
    s=s.replace(old+'\n','' if new is None else new+'\n')
sys.stdout.write(s)
