"""Create the one-column Paper II mode comparison from independent shell sums."""
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

def main():
    data=np.genfromtxt("shells.csv",delimiter=",",names=True)
    j=data["upper"]
    np.testing.assert_array_equal(j,np.arange(1,16))
    if data['count'][:7].sum()!=1418 or data['count'][7:].sum()!=12728:
        raise ValueError("Bad mode bins")
    mpl.rcParams.update({'font.family':'DejaVu Serif','mathtext.fontset':'stix',
        'axes.linewidth':.65,'font.size':10,'xtick.labelsize':8.7,'ytick.labelsize':8.7,
        'axes.labelsize':11,'legend.fontsize':10,'pdf.fonttype':42,'xtick.direction':'in','ytick.direction':'in'})
    fig,(a,b)=plt.subplots(2,1,figsize=(3.43,4.1),sharex=True)
    fig.subplots_adjust(left=.18,right=.977,top=.979,bottom=.123,hspace=0)
    blue,red,gray="#006886","#b25018","#57545c"
    for ax in (a,b):
        ax.set_yscale("log")
        ax.set_xlim(.4,15.6)
        ax.set_xticks([1,3,5,7,9,11,13,15])
        ax.tick_params(which="both",top=True,right=True)
        ax.axvspan(7.5,15.6,color="#eceff0",lw=0,zorder=0)
    a.set_ylim(1.5e-9,7.e-5)
    a.set_yticks([1.e-8,1.e-7,1.e-6,1.e-5])
    a.set_ylabel("Contrast norm")
    a.plot(j,data["gap"],"o-",color=blue,lw=1.,ms=3.3,label=r"$\|\mathbf{D}\|$")
    a.plot(j,data["prediction"],"s",color=red,lw=.9,ms=5.3,mfc='none',mew=.8,label="Prediction")
    a.plot(j,data["newtonian_growth"],"^--",color=gray,lw=.8,ms=3.4,mfc='white',label="Newtonian growth")
    b.set_ylim(.012,250.)
    b.set_yticks([.1,1.,10.,100.],labels=["0.1","1","10","100"])
    b.set_ylabel("Distance (%)")
    b.set_xlabel(r"Shell upper limit $j$")
    b.plot(j,100*data["mesh"],"o-",color=blue,lw=1,ms=3.7,label="Mesh change")
    b.plot(j,100*data["taylor"],"s--",color=red,lw=1,ms=4.0,mfc="white",label="Prediction")
    a.legend(loc="upper right",frameon=False,borderaxespad=.16,handlelength=1.2,handletextpad=.32,labelspacing=.08)
    b.legend(loc="lower right",frameon=False,borderaxespad=.16,handlelength=1.2,handletextpad=.32,labelspacing=.08)
    for ax in (a,b):
        lo,hi=ax.get_ylim()
        for line in ax.lines:
            values=line.get_ydata()
            if not np.all((lo<values)&(values<hi)):
                raise ValueError("Plotted data clipped")
    fig.savefig("gas_modes.pdf",metadata={"CreationDate":None})
    fig.savefig("gas_modes.png",dpi=175)
    plt.close(fig)

if __name__=="__main__":
    main()
