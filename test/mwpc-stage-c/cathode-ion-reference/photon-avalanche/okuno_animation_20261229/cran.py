import csv,json,numpy as np
D=lambda a:np.degrees(np.sqrt(-2*np.log(abs(np.exp(1j*np.radians(a)).mean()))))
def rd(f): return list(csv.DictReader(open(f)))
E=rd('cr_event.csv'); B=rd('cr_1.csv')+rd('cr_2.csv'); rng=np.random.default_rng(1)
for n,R in(('event',E),('big',B)):
    for c in('a5000','a2000','a1000','a500','a200','primary'):
        a=np.array([float(r[c]) for r in R]); a=a[a<900]; print(n,c,len(a),'SD %.2f +- %.2f mean %.1f'%(D(a),np.std([D(rng.choice(a,len(a))) for _ in range(300)]),np.degrees(np.angle(np.exp(1j*np.radians(a)).mean()))))
    al=np.array([float(x) for r in R for x in r['all'].split()]); nc=np.array([int(r['ncross']) for r in R]); print(n,'all electrons',len(al),'SD %.2f'%D(al),'per primary',nc.mean(),'dist',np.bincount(nc)[:8])
ev=json.load(open('event.json'))['e']; a=np.radians(np.arange(72)*5-177.5); x=[];y=[]
for e,r in zip(ev,E):
    if e['n']>200 and float(r['primary'])<900: x.append(float(r['primary'])); y.append(np.degrees(np.angle((np.array(e['h'])*np.exp(1j*a)).sum())))
d=(np.array(y)-x+180)%360-180; print('entry vs avalanche centre: corr %.3f, SD diff %.1f'%(np.corrcoef(x,y)[0,1],d.std()))
