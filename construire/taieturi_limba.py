# Fetele de taietura din emisfera stanga urmeaza mutarea din rest_subcalosal.py: bucata de sub limba ariei subcaloase tine de santul circular al insulei, partea anterioara, iar fasia ingusta dintre ele tine de substanta perforata anterioara.
# Unde bucatile se despart raman doua gaturi de cativa mm2, inchise cu cate o fata mica.      python3 taieturi_limba.py ; apoi taieturi.py scrie (se poate rula de mai multe ori)
import sys,os;sys.path.insert(0,'/home/user/w/scripts');os.environ.setdefault('ATLAS','/home/user/w/site/data/')
import numpy as np;from common import Ti,ap;from citire import S
W='/home/user/w/';z=dict(np.load(W+'out/tai_s.npz'));ids=[s['id'] for s in S];A,C,B=[ids.index(k) for k in('area-subcallosa-s','sulcus-circularis-insulae-pars-anterior-s','substantia-perforata-anterior-s')];v=ap(Ti,z['v'].astype(float));f=z['f'];i=0;L=[]
key=np.unique(np.round(v,2),axis=0,return_inverse=True)[1].ravel();first=np.unique(key,return_index=True)[1];E={A:[],B:[],C:[]};mut=0;sc=0;X1,X2=-14.,-19.2 # medial de X1: aria subcaloasa; intre X1 si X2: substanta perforata; lateral de X2: santul circular
for t in z['p']:
    a,b,m=[int(k) for k in t[:3]];al=[int(k) for k in t[3:]];g=f[i:i+m];i+=m
    if A not in(a,b): L.append((a,b,al,g));continue
    x=v[g].mean(1)[:,0]
    for N,q in((A,x>=X1),(B,(x<X1)&(x>=X2)),(C,x<X2)):
        if not q.any(): continue
        if N in(a,b) and N!=A: sc+=q.sum() # intre bucata mutata si noua ei structura nu mai este hotar
        else: L.append((N if a==A else a,N if b==A else b,al,g[q]))
        mut+=q.sum() if N!=A else 0;E[N].append(key[g[q]])
if mut<20: print('nimic de mutat');raise SystemExit
ed=lambda g:np.sort(np.r_[g[:,[0,1]],g[:,[1,2]],g[:,[2,0]]],1);U={N:np.unique(ed(np.concatenate(x)),axis=0) for N,x in E.items()};V,Q,N_=z['v'],z['q'],z['n']
for lat,med,x0 in((B,A,X1),(C,B,X2)): # gaturile
    e=np.array(sorted(set(map(tuple,U[lat]))&set(map(tuple,U[med]))));e=e[np.abs(v[first][e][:,:,0].mean(1)-x0)<1.5];n1,n2=np.unique(e,return_counts=True);o1=n1[n2==1];e=np.r_[e,o1[None]] if len(o1)==2 else e;ev=first[e];P=z['v'][ev].astype(float);c=P.mean((0,1));nv=len(V);w=np.linalg.svd(P.reshape(-1,3)-c)[2][2];w=w*np.sign((ap(Ti,(c+w)[None])-ap(Ti,c[None]))[0,0]) # spre linia mediana
    ar=np.cross(P[:,1]-P[:,0],c-P[:,0]);s_=ar@w>0;ev=np.where(s_[:,None],ev,ev[:,::-1]);print('gatul:',len(e),'laturi, puncte de capat',int((np.unique(e,return_counts=True)[1]!=2).sum()),'arie',round(float(np.linalg.norm(ar,axis=1).sum()/2),2),'mm2 la',ap(Ti,c[None]).round(1)[0])
    V=np.r_[V,z['v'][ev.ravel()],c[None]];Q=np.r_[Q,z['q'][ev.ravel()],z['q'][ev].mean()];N_=np.r_[N_,np.repeat(w[None],2*len(ev)+1,0)];L.append((lat,med,[-1,0],np.c_[nv+2*np.arange(len(ev)),nv+2*np.arange(len(ev))+1,np.full(len(ev),nv+2*len(ev))]))
vo,fo,po,qo,no,k=[],[],[],[],[],0
for a,b,al,g in L:
    if not len(g): continue
    u,ix=np.unique(g,return_inverse=True);vo.append(V[u]);qo.append(Q[u]);no.append(N_[u]);fo.append(ix.reshape(-1,3)+k);k+=len(u);po.append([a,b,len(g)]+al)
np.savez_compressed(W+'out/tai_s.npz',v=np.concatenate(vo),f=np.concatenate(fo).astype(f.dtype),p=np.array(po,z['p'].dtype),q=np.concatenate(qo),n=np.concatenate(no));print('fete mutate',int(mut),'scoase',int(sc),'perechi',len(z['p']),'->',len(po))
