# Radiatia optica: fibrele atlasului HCP1065 care treceau pe langa corpul geniculat lateral si se terminau in talamusul medial se opresc acum in geniculat (locul sinapsei); cele care nu trec pe langa el se scot -> out/rep_zzzz_optica.pkl
import sys;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','nimic']
from common import *
from rep_n import umple
import pickle,numpy as np
from scipy.spatial import cKDTree as KD
W='/home/user/w/';R0=pickle.load(open(W+'out/rep_zy_cai.pkl','rb'));NT={sd:pickle.load(open(W+f'out/net_{sd}.pkl','rb'))['corpus-geniculatum-laterale-'+sd]['inch'] for sd in 'sd'};R={};rng=np.random.default_rng(5)
def rez(p,pas=.7): d=np.r_[0,np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1))];n=max(3,int(d[-1]/pas)+1);t=np.linspace(0,d[-1],n);return np.stack([np.interp(t,d,p[:,c]) for c in range(3)],1)
def rdp(p,e=.12):
    k=np.zeros(len(p),bool);k[[0,-1]]=1;st=[(0,len(p)-1)]
    while st:
        a,c=st.pop()
        if c<=a+1: continue
        d=p[c]-p[a];l=np.linalg.norm(d);q=p[a+1:c]-p[a];ds=np.linalg.norm(np.cross(q,d),axis=1)/l if l>1e-6 else np.linalg.norm(q,axis=1);i=ds.argmax()
        if ds[i]>e: k[a+1+i]=1;st+=[(a,a+1+i),(a+1+i,c)]
    return p[k]
for (la,sg),r in R0.items():
    if la!='Radiatio optica': continue
    sd={'l':'s','r':'d'}[sg];v,f=(np.asarray(a) for a in NT[sd]);h=.3;o=v.min(0)-1;n=np.ceil((v.max(0)+1-o)/h).astype(int);X=np.argwhere(umple(v.astype(float),f,o,n,h))[:,::-1]*h+o;K=KD(X);O=[];st=dict(neschimbate=0,oprite=0,scoase=0)
    for p in r['lines']:
        p=ap(Ti,np.asarray(p,float));p=p if p[0,1]<p[-1,1] else p[::-1] # capatul occipital primul
        q=rez(p);d,j=K.query(q);e=d[-1]
        if e<1.: O.append(q);st['neschimbate']+=1;continue
        k=int(np.flatnonzero(d<=max(d.min()+.8,1.2))[0]) # prima apropiere de geniculat, venind dinspre occipital
        if d[k]>7.5: st['scoase']+=1;continue
        t=X[rng.choice(K.query_ball_point(X[j[k]],1.8))];q=q[:k+1].copy();m=min(len(q)-3,int(12+d[k]*2.5));w=np.linspace(0,1,m)**2;q[-m:]+=(t-q[-1])*w[:,None];O.append(q);st['oprite']+=1
    E=np.array([K.query(p[[0,-1]])[0].min() for p in O]);R[la,sg]={**{k:x for k,x in r.items() if k not in('lines','cnt')},'lines':[ap(T,rdp(p)) for p in O],'cnt':len(O)};print(la,sg,len(r['lines']),'->',len(O),st,'cel mai departat capat de geniculat',E.max().round(1),'mm')
pickle.dump(R,open(W+'out/rep_zzzz_optica.pkl','wb'))
