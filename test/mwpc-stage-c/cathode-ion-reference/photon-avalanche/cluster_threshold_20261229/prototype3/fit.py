"""Scale fit on the lead-strip ADC spectrum only (sizes are not used). Then sizes are a prediction."""
import sys; from p3_compare import *; import functools
D=load_data(); bd=box(D); E=np.r_[90,100,110,120,135,150,170,190,215,245,280,320,370,430,500,600,750,1000]
def hist(x,W): h=np.histogram(x,E,weights=W)[0]; return h/h.sum()
HD=[hist(D['lead'][bd&(D['pl']==p)&(D['lead']<1000)],None) for p in(0,1)]; ND=[(bd&(D['pl']==p)&(D['lead']<1000)).sum() for p in(0,1)]
def run(f,g,p0,shift=0.,z=None,**k):
    cl,Nt=simulate(f,g,p0,shift,Q=z['Q'],Ntr=z['Ntr'],**k); w,wn,_=weights(cl,Nt); return cl,w,Nt
def chi(cl,w,rel=.05):
    c=0
    for p in(0,1):
        m=box(cl)&(cl['pl']==p)&(cl['lead']<1000); W=w[cl['ev'][m]]; h=hist(cl['lead'][m],W); v=np.histogram(cl['lead'][m],E,weights=W**2)[0]/W.sum()**2; c+=((h-HD[p])**2/(HD[p]/ND[p]+v+(rel*HD[p])**2)).sum()
    return c
L=np.arange(1,SZ+1)
if __name__=='__main__':
    for f in sys.argv[1:]:
        z=dict(np.load(f)); best=None
        for g in (1.5,2,2.5,3,3.5,4,4.5,5,6):
            cl,w,Nt=run(f,g,50.,z=z); c=chi(cl,w); best=min(best or (1e9,),(c,g))
        c,g=best; cl,w,Nt=run(f,g,50.,z=z); b=box(cl); print(f'\n{f} best g {g} chi2 {c:.0f} (32 bins) tracks/event {(w*Nt).sum()/w.sum():.1f}')
        for p in(0,1):
            m=b&(cl['pl']==p); W=w[cl['ev'][m]]; h=sizes(cl['n'][m],W); hd,_=data_sizes(p); hs=sizes(D['n'][bd&(D['pl']==p)]); print('  pl',p,'size MC %.2f all %.2f pairs %.2f'%((h*L).sum(),(hd*L).sum(),(hs*L).sum()),'\n   MC',h[:9].round(3),'>=10 %.3f'%h[9:].sum(),'\n   da',hd[:9].round(3),'>=10 %.3f'%hd[9:].sum(),'\n   pr',hs[:9].round(3),'>=10 %.3f'%hs[9:].sum()); print('   lead MC',hist(cl['lead'][m],W).round(3),'\n   lead da',HD[p].round(3))
