"""Generate private build data. No catalog contents belong in the repository."""
from pathlib import Path
import sys
from rar_popiii import load, M, T

def emit(f,name,values):
    print(f"real(stellar_dp),parameter :: {name}({len(values)})=[ &",file=f)
    for i,v in enumerate(values):
        print(f"  {float(v):.17e}_stellar_dp"+(", &" if i<len(values)-1 else "]"),file=f)

if __name__=="__main__":
    sha,m,data=load(Path(sys.argv[1]))
    y=data["S4",1.2,0.]
    with Path(sys.argv[2]).open("x") as f:
        print("! Private Table 8 S4 1.2 B unmixed "+sha,file=f)
        emit(f,"p3_mass",m)
        emit(f,"p3_life_mass",M)
        emit(f,"p3_life_myr",T)
        for i,col in enumerate(y.T):
            emit(f,"p3_col"+str(i),col)
        print("real(stellar_dp),parameter :: p3_grid(120,12)=reshape([ &",file=f)
        print(", &\n".join("p3_col"+str(i) for i in range(12))+"],[120,12])",file=f)
