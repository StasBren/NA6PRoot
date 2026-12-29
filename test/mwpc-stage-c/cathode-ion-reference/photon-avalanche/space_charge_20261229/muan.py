import csv,sys,numpy as np
sys.path.insert(0,'/home/claude/w/repo/test/mwpc-stage-c/cathode-ion-reference/primary-lut')
def load(p): return {int(float(r['muon'])):{k:float(v) for k,v in r.items()} for r in csv.DictReader(open(p)) if r['r200n']}
if __name__=='__main__':
    from atlas_style import style,plt
    style(11); f,ax=plt.subplots(1,2,figsize=(13,5.2)); f.subplots_adjust(left=.075,right=.985,top=.83,bottom=.13,wspace=.24)
    for m,c,l in(('D','k','measured Penning level'),('C','#2C7FB8','full de-excitation')):
        a=load(f'/home/claude/w/sc/muon/run/{m}_sc1.csv'); b=load(f'/home/claude/w/sc/muon/run/{m}_sc0.csv'); v=lambda k:np.array([r[k] for r in a.values()])
        su,sn=v('QU200')+v('QL200'),v('QU200n')+v('QL200n'); d=100*(su/sn-1); A=(v('QU200')-v('QL200'))/su; An=(v('QU200n')-v('QL200n'))/sn; g=v('ions').sum()/v('electrons').sum()
        print(m,'n',len(a),'gain %.0f'%g,'electrons mean %.1f'%v('electrons').mean(),'| charge change %%: mean %.3f sd %.3f worst %.2f'%(d.mean(),d.std(),d[np.argmax(abs(d))]),'| 100 ns: %.3f'%(100*((v('QU100')+v('QL100'))/(v('QU100n')+v('QL100n'))-1)).mean())
        print('  asymmetry: rms %.4f, change mean %.5f rms %.5f worst %.4f, slope %.4f'%(An.std(),(A-An).mean(),(A-An).std(),abs(A-An).max(),np.polyfit(An,A,1)[0]),'| z centre change um: rms %.3f worst %.2f'%((v('z200')-v('z200n')).std(),abs(v('z200')-v('z200n')).max()),'| z rms %.1f -> %.1f'%(np.median(v('zrms200n')),np.median(v('zrms200'))),'| max field median %.0f max %.0f'%(np.median(v('maxEsc_kVcm')),v('maxEsc_kVcm').max()))
        k=sorted(set(a)&set(b)); 
        if k: x=np.array([a[i]['ions'] for i in k]); y=np.array([b[i]['ions'] for i in k]); r=[(x[j].sum()/y[j].sum()) for j in np.random.default_rng(1).integers(0,len(k),(2000,len(k)))]; print('  gain with/without repulsion, %d common muons: %.3f +- %.3f'%(len(k),x.sum()/y.sum(),np.std(r)))
        ax[0].plot(v('ions'),d,'o',c=c,ms=5,alpha=.7,label=f'{l}, mean gain {g:,.0f}: {len(a)} muons\n  mean change {d.mean():+.2f}%'); ax[1].plot(An,A,'o',c=c,ms=5,alpha=.7,label=f'{l}')
    ax[0].axhline(0,c='.6',lw=.8); ax[0].set(xscale='log',ylim=(-2,2),xlabel='ions made by the muon at one wire',ylabel='change of the cathode charge at 200 ns [%]'); ax[0].legend(fontsize=9.5)
    q=np.array([-.12,.12]); ax[1].plot(q,q,c='.6',lw=.8); ax[1].set(xlim=q,ylim=q,xlabel='upper–lower asymmetry without repulsion',ylabel='upper–lower asymmetry with repulsion'); ax[1].legend(fontsize=9.5,loc='upper left')
    f.text(.075,.945,'Whole muons: repulsion barely changes the cathode signal at 200 ns',fontsize=13.5,weight='bold'); f.text(.075,.895,'10 GeV muons perpendicular to the chamber (Heed), NA60+ design cell, Ar/CO$_2$ 70:30, 2100 V, one wire. Each ion is followed with and without repulsion.',fontsize=9.2,color='.35')
    f.savefig('/home/claude/out/muon_repulsion.png',dpi=140)
