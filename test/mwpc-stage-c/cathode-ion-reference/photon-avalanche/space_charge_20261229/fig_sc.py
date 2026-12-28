import sys; sys.path.insert(0,'/home/claude/w/repo/test/mwpc-stage-c/cathode-ion-reference/primary-lut'); sys.path.insert(0,'/home/claude/w/ok')
import numpy as np, os; from atlas_style import style,plt
style(11)
# gain, width at birth, width at the grid after drift with repulsion (dr.py / an.py output, one row per X-ray event; ph = photon transport)
E=[(7028,67.1,77.8,0),(7652,66.6,78.3,0),(8066,69.2,80.5,1),(7528,72.8,82.3,1),(21053,65.7,88.9,0),(17321,65.1,84.8,0),(23015,66.9,90.5,1),(22056,69.4,93.7,1),(48452,63.7,108.7,0),(55537,60.0,112.6,0),(56625,57.8,115.7,1),(65607,58.0,115.9,1)]
E=np.array(E); Q=np.array([.8,2.,4.9,10,15])*1e6; W=np.array([94,104,124,147,170.]); gm=2*Q/227
f,ax=plt.subplots(1,2,figsize=(13,5.2)); f.subplots_adjust(left=.065,right=.985,top=.83,bottom=.13,wspace=.2)
a=ax[0]; a.errorbar(gm,np.sqrt(W**2-400),yerr=8,fmt='s',c='#1A9641',ms=7,label='measured at the cathode ($^{55}$Fe)')
for p,m in ((0,'o'),(1,'^')):
    q=E[:,3]==p; t='with' if p else 'without'
    a.plot(E[q,0],E[q,2],m,c='#D7191C',ms=6,label=f'simulation at the cathode, {t} photons'); a.plot(E[q,0],E[q,1],m,mfc='none',c='k',ms=6,label=f'simulation at the wire, {t} photons')
a.set(xscale='log',xlabel='gain per electron',ylabel='angular width, FWHM [deg]',ylim=(0,215),xlim=(5e3,2e5),title='Okuno counter, Ar/CH$_4$ 90/10'); a.legend(fontsize=9,loc='upper left')
b=ax[1]
for m,c,l in (('D','k','measured Penning level, gain 38,000'),('C','#2C7FB8','full de-excitation, gain 105,000')):
    p=f'na60/{m}_drift.npy'
    if os.path.exists(p): o=np.load(p); d=o[:,2]-o[:,1]; b.plot(o[:,0],d,'o',ms=4,c=c,alpha=.6,label=f'{l}: {len(o)} avalanches\n  median width {np.median(o[:,1]):.1f}° → {np.median(o[:,2]):.1f}°')
b.axhline(0,c='.6',lw=.8); b.set(xscale='log',xlabel='ions in the avalanche',ylabel='extra width (SD) at 200 ns from repulsion [deg]',ylim=(-2,12),title='NA60+ cell, Ar/CO$_2$ 70:30, 2100 V'); b.legend(fontsize=9,loc='upper left')
f.text(.065,.945,'Repulsion widens the ion cloud on its way to the cathode, but hardly in the first 200 ns',fontsize=13.5,weight='bold')
f.text(.065,.9,'Left: 227 electrons per event, 20° resolution removed from the measured points. Right: single-electron avalanches, only the ion drift from birth to r = 125 µm is compared.',fontsize=9.2,color='.35')
f.savefig('/home/claude/out/space_charge.png',dpi=140)
