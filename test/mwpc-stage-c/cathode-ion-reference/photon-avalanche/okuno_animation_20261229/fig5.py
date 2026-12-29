import json,numpy as np; from cran import rd,D,E,B
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
g=lambda R,c:np.array([float(r[c]) for r in R if float(r[c])<900])
e5,b5=g(E,'primary'),g(B,'primary'); w=[np.array([float(x) for x in r['all'].split()]) for r in B if int(r['ncross'])>4]; print('within one primary at 5R: SD',np.median([D(x) for x in w]),'n',len(w)); print('68%%: %.1f, 95%%: %.1f, |a|>90: %.2f%%'%(*np.percentile(abs(b5),[68.27,95.45]),(abs(b5)>90).mean()*100))
plt.rcParams.update({'font.size':12}); f,a=plt.subplots(1,2,figsize=(13,5),constrained_layout=True); bn=np.arange(-125,126,10.)
n,_=np.histogram(e5,bn); c=(bn[1:]+bn[:-1])/2; a[0].hist(b5,bn,weights=np.full(len(b5),100/len(b5)),color='#a9c3f5',label=f'large sample: {len(b5)} electrons, SD {D(b5):.1f} ± 0.3°')
a[0].errorbar(c,n/len(e5)*100,np.sqrt(n)/len(e5)*100,fmt='o',color='#14181b',ms=5,label=f'the event in the app: {len(e5)} electrons, SD {D(e5):.1f} ± 1.1°')
a[0].set(xlabel='angle about the wire centre (deg), 0 = X-ray side',ylabel='share of electrons per 10° (%)',title='Electrons crossing 5 wire radii (63.5 µm from the centre)',ylim=(0,31),xlim=(-125,125)); a[0].legend(frameon=False,loc='upper left',fontsize=11)
r=[5000,2000,1000,500,200,63.5]; s=[D(g(B,k)) for k in('a5000','a2000','a1000','a500','a200','primary')]; a[1].semilogx(r,s,'o-',color='#1d55d6'); [a[1].annotate(f'{y:.1f}°',(x,y),xytext=(-42,7),textcoords='offset points') for x,y in zip(r,s)]
a[1].axvline(12.7,color='gray',lw=5,alpha=.5); a[1].text(14.5,1.5,'wire surface',color='gray',ha='right'); a[1].invert_xaxis(); a[1].set(xlabel='distance from the wire centre (µm)',ylabel='SD of the electron angles (deg)',ylim=(0,30),xlim=(1e4,11),title='How the spread grows on the way in')
f.suptitle('Simulated Okuno counter: Ar/CH4 90:10, 25.4 µm wire, 1900 V, start 10 mm away. One angle per starting electron',fontsize=12); f.savefig('/home/claude/out/electrons_5radii.png',dpi=140)
S=json.load(open('site/event.json')); 
for x,q in zip(S,E): x['c']=round(float(q['primary']),1) if float(q['primary'])<900 else None
open('site/event.json','w').write('[\n'+',\n'.join(json.dumps(x,separators=(',',':')) for x in S)+'\n]\n')
h,_=np.histogram(b5,np.arange(-120,121,10)); json.dump([round(v/len(b5),4) for v in h],open('ref.json','w'))
