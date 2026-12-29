import csv,glob,re,numpy as np
D=lambda a:np.degrees(np.sqrt(-2*np.log(abs(np.exp(1j*np.radians(a)).mean()))))
rng=np.random.default_rng(1); K=228.62; Kd=0.151478*2100
T={}
for f in glob.glob('d_*.txt'):
    r=[list(map(float,re.findall(r'[-\d.]+',l.split(' ',2)[2]))) for l in open(f,errors='ignore') if l.startswith('RES')]; T[f[2:-4]]=np.array([[x[1],x[2],x[3],x[4]] for x in r])
def ang(t,K,r1,r2=.02):                               # radial field: d(phi^2) = DT(E)^2 dr / r^2
    r=np.geomspace(r2,r1,4000); d=np.interp(np.log(K/r),np.log(t[:,0]),t[:,3])*1e-4; f=d**2/r**2; return np.degrees(np.sqrt(np.trapezoid(f,r)))
for g,t in sorted(T.items()):
    print(g,'E,v,DL,DT',t.tolist()); print('  coefficient integral 10 mm->0.2 mm, Okuno 1900 V: %.1f deg ; 3 mm->0.2: %.1f ; NA60 design K 3 mm->0.2 mm %.1f, 1.5 mm %.1f'%(ang(t,K,1),ang(t,K,.3),ang(t,Kd,.3),ang(t,Kd,.15)))
for n,F in(('ch4_10',['cr_1.csv','cr_2.csv']),('ch4_30',['g_ch4_30.csv']),('co2_30',['g_co2_30.csv'])):
    R=[r for f in F for r in csv.DictReader(open(f))]; o=[]
    for c in('a5000','a2000','a1000','a500','a200','primary'):
        a=np.array([float(r[c]) for r in R if r[c] and float(r[c])<900]); o.append('%s %.1f+-%.1f (n%d)'%(c,D(a),np.std([D(rng.choice(a,len(a))) for _ in range(200)]),len(a)))
    print('tracked',n,'; '.join(o))
