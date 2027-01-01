"""Plot the verified ring table in units of 10^-12 m s^-2."""
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

plt.rcParams.update({'font.size':10, 'axes.labelsize':10, 'xtick.labelsize':9,
                     'ytick.labelsize':9,'legend.fontsize':10, 'pdf.fonttype':42,
                     'axes.edgecolor':'#364855','xtick.direction':'in','ytick.direction':'in',
                     'text.color':'#172f3e', 'axes.labelcolor':'#172f3e'})
with open("rings.csv") as f:
    rows = list(csv.DictReader(f))
curves = [
    ('N_total', '#23457b', 'o', '-', r'Newtonian, $\Lambda$CDM gas + CDM'),
    ('Q_L', '#bc5007', 's', '--', r'QUMOND, $\Lambda$CDM gas'),
    ('N_L', '#207565', '^', '-.', r'Newtonian, $\Lambda$CDM gas'),
    ('Q_Q', '#7d468c', 'D', ':', 'QUMOND, QUMOND gas')]
fig, axes = plt.subplots(2,2,figsize=(7.1,5.35),sharex=True,sharey=True)
fig.subplots_adjust(left=.099,bottom=.112,right=.992,top=.988,hspace=0,wspace=0)
for j,(name,z) in enumerate([('step621','48.98'),('z39','39')]):
    for i,(m,peak) in enumerate([('l',r'$\Lambda$CDM'),('q','QUMOND')]):
        ax=axes[i,j]
        subset = [r for r in rows if r['epoch']==name and r['peak']==m]
        assert len(subset)==6
        ax.set_xlim(7.15,16.85)
        ax.set_ylim(-10,10)
        ax.set_xticks([8,12,16])
        ax.set_yticks([-8,-4,0,4,8])
        ax.xaxis.set_minor_locator(MultipleLocator(1))
        ax.yaxis.set_minor_locator(MultipleLocator(1))
        ax.tick_params(which='both',top=True,right=True)
        ax.axhline(0,linewidth=.8,color='#8d9ea7')
        ax.text(.95,.946,peak+' peak'+r'$\quad z='+z+'$',
                transform=ax.transAxes,va='top',ha='right',fontsize=10)
        lines=[]
        for key,color,mark,style,label in curves:
            def values(n):
                rr=[r for r in subset if r['mesh']==n]
                assert [float(r['R_kpc']) for r in rr]==[8.,12.,16.]
                return [float(r[key])*1.e12 for r in rr]
            y,coarse=values('512'),values('256')
            assert max(map(abs,y+coarse)) < 9.6
            xs=[8,12,16]
            ax.fill_between(xs,y,coarse,color=color,alpha=.20,linewidth=0)
            line,=ax.plot(xs,y,style,marker=mark,markersize=4.8,linewidth=1.45,
                          markeredgecolor='white',markeredgewidth=.6,color=color,label=label)
            lines.append(line)
        if not i:
            ax.legend(handles=lines[2*j:2*j+2],loc='lower left',frameon=False,
                      handlelength=2.2,handletextpad=.6,borderaxespad=.65)
fig.text(.02,.55,r'$g_{\rm inward}\ (10^{-12}\ {\rm m\,s^{-2}})$',rotation=90,va='center')
fig.text(.544,.032,r'$R$ (proper kpc)',ha='center')
fig.savefig("g451_gravity.pdf",metadata={'CreationDate':None,'ModDate':None})
fig.savefig("g451_gravity.png",dpi=165)
