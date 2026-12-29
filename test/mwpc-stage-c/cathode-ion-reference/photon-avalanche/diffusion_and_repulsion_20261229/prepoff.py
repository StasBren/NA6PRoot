# page data for "diffusion off": the 227 electrons share one path, the mean drift along the field line
import json,numpy as np
on=json.load(open('site/event.json')); off=json.load(open('off_event.json')); R=np.arange(9950,200,-25.); T=np.zeros((len(on),len(R)))
for k,e in enumerate(on):
    p=np.array(e['p']).reshape(-1,3); r=np.minimum.accumulate(np.hypot(p[:,0],p[:,1])); t=np.r_[np.arange(len(p)-1)*2.,e['t']]; T[k]=np.interp(-R,-r,t)
tm=np.r_[0,T.mean(0),np.mean([e['t'] for e in on])]; rr=np.r_[10000,R,200]; Tn=round(float(tm[-1]),2); g=np.r_[np.arange(0,Tn,2.),Tn]; P=[int(round(v)) for x in np.interp(g,tm,rr) for v in(x,0,0)]
json.dump({'t':Tn,'p':P,'e':[{'te':round(Tn+x['te'],2),**{k:x[k] for k in('n','c','h','i')}} for x in off]},open('site/event_no_diffusion.json','w'),separators=(',',':')); print(Tn,len(P)//3,max(x['te'] for x in off))
