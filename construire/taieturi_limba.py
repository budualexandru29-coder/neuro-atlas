# Fetele de taietura din emisfera stanga urmeaza impartirea din rest_subcalosal.py: bucata de sub limba ariei subcaloase tine de santul circular al insulei, partea anterioara (x < -24,3), iar restul ei, asezat pe substanta perforata anterioara,
# tine de aceasta. Unde bucatile se despart raman doua gaturi de cativa mm2, taiate drept si inchise cu cate o fata mica.      python3 taieturi_limba.py ; apoi taieturi.py scrie (se poate rula de mai multe ori)
import sys,os;sys.path.insert(0,'/home/user/w/scripts');os.environ.setdefault('ATLAS','/home/user/w/site/data/')
import numpy as np;from common import Ti,ap;from citire import S
W='/home/user/w/';z=dict(np.load(W+'out/tai_s.npz'));ids=[s['id'] for s in S];A,C,B=[ids.index(k) for k in('area-subcallosa-s','sulcus-circularis-insulae-pars-anterior-s','substantia-perforata-anterior-s')];f=z['f'];i=0;L=[]
X1,X2=-14.,-24.3;V,Q,N_=z['v'].astype(float),z['q'],z['n'];VX=ap(Ti,V)[:,0];E={A:[],B:[],C:[]};mut=0;sc=0 # medial de X1: aria subcaloasa; intre X1 si X2: substanta perforata; lateral de X2: santul circular
def taie(g,x0): # fetele care trec prin planul x = x0 se impart pe plan
    global V,Q,N_,VX
    x=VX-x0;k=(x[g].min(1)<-1e-3)&(x[g].max(1)>1e-3);out=[g[~k]];va,qa,na=[],[],[];nv=len(V)
    for t in g[k]:
        s=np.sign(np.where(np.abs(x[t])<1e-3,0,x[t]));j=[j for j in range(3) if s[j]!=0 and (s==s[j]).sum()==1][0];t=np.roll(t,-j);s=np.roll(s,-j);m=[]
        for j in(1,2):
            if s[j]==0: m.append(t[j]);continue
            w=x[t[0]]/(x[t[0]]-x[t[j]]);m.append(nv+len(va));va.append(V[t[0]]*(1-w)+V[t[j]]*w);qa.append(Q[t[0]]*(1-w)+Q[t[j]]*w);n=N_[t[0]]*(1-w)+N_[t[j]]*w;na.append(n/(np.linalg.norm(n)+1e-9))
        out.append([[t[0],m[0],m[1]]]+([[m[0],t[1],t[2]],[m[0],t[2],m[1]]] if s[1] and s[2] else [[m[0],t[1],t[2]]] if s[1] else [[m[1],t[1],t[2]]]))
    if va: V=np.r_[V,va];Q=np.r_[Q,qa];N_=np.r_[N_,na];VX=ap(Ti,V)[:,0]
    return np.concatenate([np.asarray(o,np.int64).reshape(-1,3) for o in out])
for t in z['p']:
    a,b,m=[int(k) for k in t[:3]];al=[int(k) for k in t[3:]];g=f[i:i+m].astype(np.int64);i+=m
    if A not in(a,b): L.append((a,b,al,g));continue
    g=taie(taie(g,X1),X2);x=VX[g].mean(1)
    for N,q in((A,x>=X1),(B,(x<X1)&(x>=X2)),(C,x<X2)):
        if not q.any(): continue
        if N in(a,b) and N!=A: sc+=q.sum() # intre bucata mutata si noua ei structura nu mai este hotar
        else: L.append((N if a==A else a,N if b==A else b,al,g[q]))
        mut+=q.sum() if N!=A else 0;E[N].append(g[q])
if mut<20: print('nimic de mutat');raise SystemExit
key=np.unique(np.round(V,2),axis=0,return_inverse=True)[1].ravel();first=np.unique(key,return_index=True)[1]
ed=lambda g:np.sort(np.r_[g[:,[0,1]],g[:,[1,2]],g[:,[2,0]]],1);U={N:np.unique(ed(key[np.concatenate(x)]),axis=0) for N,x in E.items()}
for lat,med,x0 in((B,A,X1),(C,B,X2)): # gaturile
    e=np.array(sorted(set(map(tuple,U[lat]))&set(map(tuple,U[med]))));e=e[(np.abs(VX[first][e]-x0)<.02).all(1)&(e[:,0]!=e[:,1])];n1,n2=np.unique(e,return_counts=True);o1=n1[n2==1];e=np.r_[e,o1[None]] if len(o1)==2 else e;print('capete deschise',ap(Ti,V[first[o1]]).round(1).tolist())
    ev=first[e];P=V[ev];c=P.mean((0,1));nv=len(V);w=ap(Ti,(c+np.eye(3)))-ap(Ti,c[None]);w=w[:,0]/np.linalg.norm(w[:,0]) # spre linia mediana
    ar=np.cross(P[:,1]-P[:,0],c-P[:,0]);s_=ar@w>0;ev=np.where(s_[:,None],ev,ev[:,::-1]);print('gatul:',len(e),'laturi, puncte de capat',int((np.unique(e,return_counts=True)[1]!=2).sum()),'arie',round(float(np.linalg.norm(ar,axis=1).sum()/2),2),'mm2 la',ap(Ti,c[None]).round(1)[0])
    V=np.r_[V,V[ev.ravel()],c[None]];Q=np.r_[Q,Q[ev.ravel()],Q[ev].mean()];N_=np.r_[N_,np.repeat(w[None],2*len(ev)+1,0)];L.append((lat,med,[-1,0],np.c_[nv+2*np.arange(len(ev)),nv+2*np.arange(len(ev))+1,np.full(len(ev),nv+2*len(ev))]))
vo,fo,po,qo,no,k=[],[],[],[],[],0
for a,b,al,g in L:
    if not len(g): continue
    u,ix=np.unique(g,return_inverse=True);vo.append(V[u]);qo.append(Q[u]);no.append(N_[u]);fo.append(ix.reshape(-1,3)+k);k+=len(u);po.append([a,b,len(g)]+al)
np.savez_compressed(W+'out/tai_s.npz',v=np.concatenate(vo),f=np.concatenate(fo).astype(f.dtype),p=np.array(po,z['p'].dtype),q=np.concatenate(qo),n=np.concatenate(no));print('fete mutate',int(mut),'scoase',int(sc),'perechi',len(z['p']),'->',len(po))
