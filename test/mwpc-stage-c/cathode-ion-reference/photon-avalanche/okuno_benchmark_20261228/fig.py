import sys; sys.path.insert(0,'.'); sys.path.insert(0,'/home/claude/w/repo/test/mwpc-stage-c/cathode-ion-reference/primary-lut')
from analyse import *; from atlas_style import style,plt
style(10.5); S={}
for p in glob.glob('camp1/*_c10_*.csv'):
    a=load(p); m=p.split('/')[1][0]; S[m,a[0,0],a[0,1]]=(result(a),a[:,11:].sum(0))
C={'A':'k','B':'#2C7FB8','C':'#D7191C'}; N={'A':'A: measured Penning value','B':'B: + detailed argon de-excitation','C':'C: B + photon transport'}
f,ax=plt.subplots(1,3,figsize=(16,5.1)); f.subplots_adjust(left=.05,right=.99,top=.82,bottom=.13,wspace=.22)
# (1) low gain, wire diameter: 241Am points read from BNL-25258 Fig. 11 (+-5 deg reading), after the authors' 20 deg correction
w=[12.7,25.4,50.8,127]; ax[0].errorbar(w,[110,95,75,57],yerr=7,fmt='s',c='#1A9641',ms=6,label='measured, $^{241}$Am, low gain')
v=[(12.7,1150),(25.4,1300),(50.8,1550),(127,2100)]; R=[S[('A',)+k][0] for k in v]
ax[0].errorbar(w,[r['fit'] for r in R],yerr=[r['fiterr'] for r in R],fmt='o-',c='k',label='simulation A (diffusion only)\n2,500 electrons per point')
ax[0].set(xscale='log',xlabel='anode wire diameter [µm]',ylabel='angular width, FWHM [deg]',ylim=(0,150),title='low gain (55–100): diffusion'); ax[0].legend(fontsize=9)
# (2) 55Fe: Fig. 5(a), 10 % CH4; resolution of 20 deg subtracted in quadrature; true charge = 2 x collected (paper); 227 electrons
Q=np.array([.8,2.,4.9,10,15,26,42])*1e6; W=np.array([94,104,124,147,170,210,275.]); gm=2*Q/227
ax[1].errorbar(gm,np.sqrt(W**2-400),yerr=8,fmt='s',c='#1A9641',ms=6,label='measured, $^{55}$Fe (227 electrons)')
for m in 'ABC':
    k=sorted(x for x in S if x[0]==m and x[1]==25.4 and x[2]>=1800 and S[x][0]['n']>60); r=[S[x][0] for x in k]
    ax[1].errorbar([q['gain'] for q in r],[q['fit'] for q in r],xerr=[q['gerr'] for q in r],yerr=[q['fiterr'] for q in r],fmt='o-',c=C[m],ms=4,label=N[m])
ax[1].set(xscale='log',xlabel='gain per electron',ylabel='angular width, FWHM [deg]',ylim=(0,300),title='$^{55}$Fe, 25.4 µm wire: width'); ax[1].legend(fontsize=9,loc='upper left')
V=[1800,1900,2000]; ax[2].errorbar(V+[2050,2100],gm[:5],yerr=.15*gm[:5],fmt='s',c='#1A9641',ms=6,label='measured (true charge = 2 × collected)')
for m in 'ABC': 
    r=[S[m,25.4,x][0] for x in V if (m,25.4,x) in S]; ax[2].errorbar(V[:len(r)],[q['gain'] for q in r],yerr=[q['gerr'] for q in r],fmt='o-',c=C[m],ms=4,label=N[m])
ax[2].set(yscale='log',xlabel='anode voltage [V]  (grid at 500 V)',ylabel='gain per electron',ylim=(1e3,3e6),title='$^{55}$Fe, 25.4 µm wire: gain'); ax[2].legend(fontsize=9,loc='upper left')
f.text(.05,.95,'Benchmark against Okuno et al. (1978): Ar/CH$_4$ 90/10, 29.2 mm counter',fontsize=14,weight='bold')
f.text(.05,.905,'Simulation: microscopic tracking from 10 mm, no space charge, 760 Torr, 293 K. Measured points read from the published figures; error bars on them are reading estimates.',fontsize=9.5,color='.35')
f.savefig('/home/claude/out/okuno_benchmark.png',dpi=140)
for k in sorted(S): print(k,{a:round(b,3) for a,b in S[k][0].items() if a in('n','gain','gerr','fit','fiterr','opp','photon')})
print('measured gain',gm.round(-2),'width corr',np.sqrt(W**2-400).round())
