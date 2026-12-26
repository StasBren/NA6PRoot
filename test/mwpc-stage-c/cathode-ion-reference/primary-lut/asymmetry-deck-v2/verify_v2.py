"""Second, separate calculation of the numbers quoted in the deck (does not import the analysis or figure scripts)."""
import csv, math, re, sys, collections
R=collections.defaultdict(list)
for r in csv.DictReader(open(sys.argv[1])):
    m=re.search(r"_d([+-]\d{4})_tu([+-]\d{2})_tw([+-]\d{2})_",r['id']); d,t,w=int(m[1])/1000,int(m[2]),int(m[3])
    if w==0 and d>=0: R[d,t].append({k:float(v) for k,v in r.items() if k in('N0','Q_aval_fC','Q_U_t500_fC','Q_V_t500_fC','A0','A_aval','A_UV_t500','Q_wire_ref+0_fC','Q_wire_ref+1_fC') and v!=''})
mean=lambda v:math.fsum(v)/len(v)
def fit(x,y): a,b=mean(x),mean(y); sxy=math.fsum((p-a)*(q-b) for p,q in zip(x,y)); sx=math.fsum((p-a)**2 for p in x); sy=math.fsum((q-b)**2 for q in y); return sxy/sx,b-sxy/sx*a,sxy/math.sqrt(sx*sy)
for (d,t),v in sorted(R.items()):
    c=lambda k:[r[k] for r in v]; k,b,r=fit(c('A_aval'),c('A_UV_t500')); u=mean([(q['Q_U_t500_fC']-q['Q_V_t500_fC'])/(q['Q_U_t500_fC']+q['Q_V_t500_fC']) for q in v])
    print(f"{d:4} {t:+3d} n={len(v)} N0 {mean(c('N0')):.1f} Q {mean(c('Q_aval_fC')):.0f} U {mean(c('Q_U_t500_fC')):.1f} V {mean(c('Q_V_t500_fC')):.1f} A0 {mean(c('A0')):+.3f} Aav {mean(c('A_aval')):+.3f} AUV {u:+.3f} k {k:.4f} b {b:+.4f} r {r:.3f} rA0av {fit(c('A0'),c('A_aval'))[2]:.2f} rA0UV {fit(c('A0'),c('A_UV_t500'))[2]:.2f} R {mean([(q['Q_U_t500_fC']+q['Q_V_t500_fC'])/q['Q_aval_fC'] for q in v]):.4f} entry {mean(c('Q_wire_ref+0_fC'))/mean(c('Q_aval_fC')):.2f}")
A=[q for v in R.values() for q in v]; print('N',len(A),'|A0|>0.4',round(mean([abs(q['A0'])>.4 for q in A]),3)); Z=[q for q in A if q['A0']]
print('same side aval-UV',round(mean([q['A_aval']*q['A_UV_t500']>0 for q in Z]),3),'A0-UV',round(mean([q['A0']*q['A_UV_t500']>0 for q in Z]),3))
