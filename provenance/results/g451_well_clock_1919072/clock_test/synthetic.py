import sys, subprocess
from pathlib import Path
import numpy as np
from g451_well_native import refresh
root=Path.cwd()
mask=np.zeros((4,5,6),bool)
field=np.zeros((*mask.shape,11))
for i in (0,1,3,6,7):
    pos=(1+i%2,2+(i//2)%2,3+i//4)
    mask[pos]=True
    field[pos]=[2,0,0,0,3,0,i+1,0,0,0,1]
mask.ravel(order="F").tofile('well_mask.bin')
Path('well_grid.txt').write_text('572 19 58 97 4 5 6 5\n')
subprocess.run(['./mock_reader'],check=True)
audit=refresh(root,field,mask,step=572,aexp=.02,time=-21.,ranks=1)
assert audit['cells']==5 and audit['changed_phi']==audit['changed_force']==5
assert (field[mask][:,1]==1.).all()
print(audit)
