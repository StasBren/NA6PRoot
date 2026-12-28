import sys; sys.path.insert(0,'.'); sys.path.insert(0,'/home/claude/w/repo/test/mwpc-stage-c/cathode-ion-reference/primary-lut'); sys.argv=['x','a/single_ion_plane_response.csv']
from circuit_demo import *; from atlas_style import style,plt
style(11); f,ax=plt.subplots(1,2,figsize=(12.8,5)); f.subplots_adjust(left=.07,right=.985,top=.83,bottom=.13,wspace=.24)
i=np.argmin(abs(t-200)); k=t<=1000
for (x,s,l,c) in ((None,1,'anode voltage held fixed','k'),(0,1,'anode floating, no bypass capacitor','#D7191C'),(1,1,'bypass capacitor = detector capacitance','#2C7FB8')):
    u,lo=(U,L) if x is None else response(x,np.inf)[:2]; ax[0].plot(t[k],u[k],c=c,label=l); ax[0].plot(t[k],lo[k],c=c,ls='--')
ax[0].axhline(0,c='.6',lw=.8); ax[0].set(xlabel='time [ns]',ylabel='induced charge on the whole plane [e]',ylim=(-.42,.22)); ax[0].legend(fontsize=9,loc='upper right',title='solid: plane on the ion side, dashed: other plane',title_fontsize=9)
X=np.geomspace(.01,100,80)
for s,l,c in ((1,'whole plane summed','#D7191C'),(.015,'cluster near the hit (1.5% of the wire length)','k')): ax[1].plot(X,[(lambda r:r[1][i]/r[0][i])(response(x,np.inf,share=s)) for x in X],c=c,label=l)
ax[1].axhline(0,c='.6',lw=.8); ax[1].set(xscale='log',xlabel='bypass capacitance at the wire / detector capacitance',ylabel='other plane / ion-side plane at 200 ns',ylim=(-1.1,1.25)); ax[1].legend(fontsize=9,loc='upper left')
f.text(.07,.94,'Opposite signs need floating wires, and even then only for the summed plane',fontsize=13.5,weight='bold'); f.text(.07,.885,'One ion plus its electron, 3+3 mm design cell, 2100 V, very large bias resistor. Illustrative: the real filter values are not known.',fontsize=9.5,color='.35')
f.savefig('/home/claude/out/cathode_circuit.png',dpi=140)
