"""Plot DDO 52 paired gas symmetries at fixed radial masses."""
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.size":11,"font.family":"STIXGeneral","mathtext.fontset":"stix",
                     "xtick.direction":"in","ytick.direction":"in","pdf.fonttype":42})
with open("symmetry.csv") as f:
    s=list(csv.DictReader(f))
with open("rings.csv") as f:
    p=list(csv.DictReader(f))
if s and "nphi" in s[0]:
    if len(s)!=36 or len(p)!=432:
        raise ValueError("Incomplete nested grid")
    for count in (64,2048,4096):
        rows=[row for row in s if int(row["nphi"])==count]
        pairs={(row["n"],row["map"],row["order"]):float(row["Q_E"]) for row in rows}
        if len(pairs)!=12:
            raise ValueError("Missing angular pair")
        if count==4096:
            fine=pairs
        elif count==2048:
            medium=pairs
        else:
            sparse=pairs
    for group in (sparse,medium):
        print("Max change to 4096",max(abs(group[tag]-v) for tag,v in fine.items()))
    s=[row for row in s if row["nphi"]=="4096"]
    p=[row for row in p if row["nphi"]=="4096"]
if len(s)!=12 or len(p)!=144:
    raise ValueError("Incomplete grid")
fig,axes=plt.subplots(2,2,figsize=(8,6),sharey="row",gridspec_kw={"wspace":0,"hspace":.28})
for col,k in enumerate(("natural","robust")):
    top,bot=axes[:,col]
    top.text(.05,.90,"DDO 52    "+k.capitalize()+" weighting",transform=top.transAxes)
    for ax in (top,bot):
        ax.tick_params(right=True,top=True)
        ax.grid(axis="y",color=".88",lw=.5)
    for n in (256,512):
        gaps=[]
        for order,label,c,m in zip((1,2,4),("Original","Twofold","Fourfold"),("#234f82","#c05419","#16826e"),("o","s","^")):
            def match(row):
                return (row["map"],int(row["n"]),int(row["order"]))==(k,n,order)
            data=[row for row in p if match(row)]
            r,b,q=np.array([[float(row[x]) for x in ("arcsec","baryon_si","qumond_si")] for row in data]).T
            np.testing.assert_array_equal(r,np.arange(9,109,9))
            if min(b)<=0 or min(q)<=0:
                raise ValueError("Undefined radial log ratio")
            d=1000*np.log10(q*(-np.expm1(-np.sqrt(b/1.2e-10)))/b)
            gap=d[7]-np.interp(np.log(72),np.log([36,108]),d[[3,11]])
            row,=[row for row in s if match(row)]
            np.testing.assert_allclose(gap,1000*float(row["Q_E"]),atol=1e-8,rtol=0)
            gaps.append(gap)
            if n==512:
                top.plot(r,d,"-",marker=m,ms=4,lw=1.1,c=c,label=label)
        bot.plot(range(3),gaps,"o-" if n==512 else "s--",c="#234f82" if n==512 else "#c05419",
                 label=f"{64/n:g} kpc",ms=5)
    top.set_xticks([9,36,72,108])
    top.set_xlabel("Radius (arcsec)")
    bot.set_xticks(range(3),["Original","Twofold","Fourfold"])
    bot.set_xlim(-.32,2.32)
    bot.set_xlabel("Gas map")
    top.legend(loc="upper center",bbox_to_anchor=(.5,.88),ncol=3,frameon=False,
               columnspacing=.7,handlelength=1.3,handletextpad=.25)
    bot.legend(loc="upper center",ncol=2,frameon=False)
for ax,factor in zip(axes[:,0],(.50,.26)):
    low,high=ax.get_ylim()
    ax.set_ylim(low,high+factor*(high-low))
axes[0,0].set_ylabel(r"$10^3\log_{10}(g_{\rm Q}/g_{\rm RAR})$")
axes[1,0].set_ylabel("QUMOND − RAR bend (mdex)")
fig.subplots_adjust(left=.102,right=.99,bottom=.09,top=.988)
for ext in ("pdf","png"):
    fig.savefig("symmetry."+ext,dpi=145)
