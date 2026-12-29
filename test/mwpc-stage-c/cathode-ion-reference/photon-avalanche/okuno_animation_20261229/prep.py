import json,numpy as np
d=json.load(open('event.json')); E=d['e']; print(len(E),'no ions',sum(x['n']==0 for x in E),'ne',np.bincount([x['ne'] for x in E]),'T',np.percentile([x['t'] for x in E],[0,5,50,95,100]),'dt av max',max(x['te']-x['t'] for x in E))
H=np.array([x['h'] for x in E],float); a=np.radians(np.arange(72)*5-177.5); e=np.exp(1j*a); m=(H*e).sum(1)/np.maximum(1,H.sum(1)); D=lambda r:np.degrees(np.sqrt(-2*np.log(r)))
ok=H.sum(1)>20; print('ions',H.sum(),'own',np.median(D(abs(m[ok]))),'landing',D(abs((m[ok]/abs(m[ok])).mean())),'all',D(abs((H*e).sum())/H.sum()),'max share',(H.sum(1)/H.sum()).max())
r=np.hypot(*np.array([v for x in E for v in x['i']]).reshape(-1,2).T); print('ion r um',np.percentile(r,[1,50,90,99]))
z=np.array([x['p'][-1] for x in E]); print('z sd um',z.std())
open('site/event.json','w').write('[\n'+',\n'.join(json.dumps({k:x[k] for k in('t','te','n','p','h','i')},separators=(',',':')) for x in E)+'\n]\n')
