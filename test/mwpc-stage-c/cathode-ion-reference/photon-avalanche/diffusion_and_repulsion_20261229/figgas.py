import csv,numpy as np; from gas import T,D
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':12.5}); f,a=plt.subplots(1,2,figsize=(13,5),constrained_layout=True); R=[5000,2000,1000,500,200,63.5]
for n,F,c,l in(('ch4_10',['cr_1.csv','cr_2.csv'],'#8a96a3','Ar/CH₄ 90:10 (Okuno)'),('ch4_30',['g_ch4_30.csv'],'#1d55d6','Ar/CH₄ 70:30'),('co2_30',['g_co2_30.csv'],'#c0392b','Ar/CO₂ 70:30 (ours)')):
    t=T[n]; a[0].semilogx(t[:,0],t[:,3],'o-',color=c,label=l); r=[x for q in F for x in csv.DictReader(open(q))]
    y=[D(np.array([float(x[k]) for x in r if x[k] and float(x[k])<900])) for k in('a5000','a2000','a1000','a500','a200','primary')]; a[1].semilogx(R,y,'o-',color=c,label=l); a[1].annotate(f'{y[-1]:.0f}°',(63.5,y[-1]),xytext=(8,-4),textcoords='offset points',color=c)
a[0].set(xlabel='electric field (V/cm)',ylabel='sideways spread after 1 cm of drift, SD (µm)',ylim=(0,700),title='Sideways diffusion (Magboltz)'); a[0].legend(frameon=False,loc='lower left',fontsize=11)
a[1].invert_xaxis(); a[1].set(xlabel='distance from the wire centre (µm)',ylabel='SD of the electron angles (deg)',ylim=(0,30),xlim=(8e3,40),title='Angular spread on the way to the wire (tracked electrons)'); a[1].legend(frameon=False,loc='upper left',fontsize=11)
f.suptitle('1 atm, 20 °C. Right: 25.4 µm wire, same field in all three gases, start 10 mm away',fontsize=12); f.savefig('/home/claude/out/gas_diffusion.png',dpi=140)
