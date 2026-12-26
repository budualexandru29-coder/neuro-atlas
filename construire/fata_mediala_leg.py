# Dupa refacerea fetei mediale (fata_mediala.py + taieturi2.py): ariile taiate de perforata.py isi pastreaza taietura, iar partea schimbata a ariei subcaloase vine din scoarta noua.
import pickle,sys,numpy as np
W='/home/user/w/';vechi=sys.argv[1] # b_cortex.pkl de dinainte
v0={(r['la'],r['side']):r for r in pickle.load(open(vechi,'rb'))};v1={(r['la'],r['side']):r for r in pickle.load(open(W+'out/b_cortex.pkl','rb'))}
PF=W+'out/rep_zzzzz_perforata.pkl';R=pickle.load(open(PF,'rb'))
key=lambda r:[tuple(sorted(map(tuple,t))) for t in np.round(np.asarray(r['v'],float)[r['f']],3)]
for k in R:
    if not isinstance(k,tuple) or k not in v1: continue
    a,b,c=v0[k],v1[k],R[k];ka,kb,kc=key(a),key(b),key(c);sa,sb,sc=set(ka),set(kb),set(kc);print(k,'fete vechi',len(ka),'noi',len(kb),'taiate',len(kc),'schimbate',len(sa-sb),len(sb-sa),'din cele schimbate, in taiata',len((sa-sb)&sc))
    if sa==sb: continue
    F1=np.array([x not in (sa-sb) for x in kc]);F2=np.array([x in (sb-sa) for x in kb]);V=[];F=[];N=[];A=[];n=0
    for r,m in((c,F1),(b,F2)):
        f=np.asarray(r['f'])[m];u,i=np.unique(f,return_inverse=True);V.append(np.asarray(r['v'],float)[u]);N.append(np.asarray(r['n'])[u]);A.append(np.asarray(r['ao'])[u] if r.get('ao') is not None else np.ones(len(u)));F.append(i.reshape(-1,3)+n);n+=len(u)
    V=np.concatenate(V);F=np.concatenate(F);N=np.concatenate(N);A=np.concatenate(A);_,j,i=np.unique(np.round(V,3),axis=0,return_index=True,return_inverse=True);i=i.ravel();F=i[F];F=F[(F[:,0]!=F[:,1])&(F[:,1]!=F[:,2])&(F[:,0]!=F[:,2])]
    R[k]=dict(c,v=V[j].astype(np.float32),f=F.astype(np.asarray(c['f']).dtype),n=N[j].astype(np.float32))
    if c.get('ao') is not None: R[k]['ao']=A[j]
    e=np.sort(np.concatenate([F[:,[0,1]],F[:,[1,2]],F[:,[2,0]]]),1);_,q=np.unique(e,axis=0,return_counts=True);print('   gata',len(j),len(F),'muchii de margine',int((q==1).sum()),'nemanifold',int((q>2).sum()))
pickle.dump(R,open(PF,'wb'))
