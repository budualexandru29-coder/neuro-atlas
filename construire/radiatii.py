# Radiatia acustica (corpul geniculat medial -> pe sub putamen -> girusurile Heschl) si bucla Meyer a radiatiei optice. Atlasul de fascicule (HCP1065) duce «radiatia acustica» spre lobul parietal si
# nu are fibre in jurul cornului temporal, asa ca aici fibrele se calculeaza: curgere potentiala prin substanta alba a creierului scanat, de la geniculat la scoarta lui Heschl; bucla Meyer se leaga de fibrele optice inferioare din atlas.
# Cere /tmp/tr/L.npy (harta de etichete de 0,5 mm cu regiunile masei albe) -> out/radiatii.pkl (coordonate MNI)
import sys;sys.path.insert(0,'/home/user/w/scripts')
import os;os.environ['ATLAS']='/home/user/w/ex/atlas3/';sys.argv=['x','nimic']
from masa import *
from alb_reg import linii
from skimage.graph import MCP_Geometric
from scipy.ndimage import map_coordinates,gaussian_filter1d,zoom
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import cg
from scipy.interpolate import CubicSpline
L=np.load('/tmp/tr/L.npy');FL=linii();rng=np.random.default_rng(7);OUT={}
def poz(p): return ((np.asarray(p)-O)/H)[...,::-1] # indici z,y,x
def rez(p,pas=1.): d=np.r_[0,np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1))];n=max(3,int(d[-1]/pas)+1);t=np.linspace(0,d[-1],n);return np.stack([np.interp(t,d,p[:,c]) for c in range(3)],1)
def spl(p,s): q=gaussian_filter1d(p,s,axis=0,mode='nearest');w=np.minimum(np.arange(len(p)),np.arange(len(p))[::-1])/max(1,2*s);w=np.clip(w,0,1)[:,None];return p*(1-w)+q*w
for sd,h,sg in(('s','L',-1),('d','R',1)):
    own=np.array([i.endswith('-'+sd) for i in ID]);WM=np.isin(L,[NR[a+KA+sd] for a in('substantia-alba-lobi-temporalis','capsula-interna-pars-retrolentiformis','capsula-interna-pars-sublentiformis','stratum-sagittale','tapetum','capsula-interna-crus-posterius') if a+KA+sd in NR]);mg=L==NR['corpus-geniculatum-mediale-'+sd];lg=L==NR['corpus-geniculatum-laterale-'+sd];he=L==NR['gyri-temporales-transversi-'+sd]
    # cutia de lucru: 1 mm
    lo=np.array([int((z-O[2])*2) for z in(-30,)]+[int((-62-O[1])*2)]+[int(((-66 if sg<0 else 4)-O[0])*2)]);hi=lo+np.array([110,150,124]);b=tuple(slice(max(0,a),c) for a,c in zip(lo,hi));lo=np.array([q.start for q in b]);r=lambda m:m[b][::2,::2,::2];p1=lambda i:(lo+np.asarray(i)*2)[...,::-1]*H+O;ip=lambda p:(poz(p)-lo)/2
    lib=r(WM)|r(mg)|r(np.isin(L,[k for k,i in enumerate(ID) if i.endswith('-'+sd) and i.startswith(('corpus-geniculatum','brachium-colliculi-inf'))]));greu=np.isin(r(L),[k for k,i in enumerate(ID) if i.startswith(('ventriculus','hippocampus','cornu-ammonis','nucleus-caudatus','putamen','globus'))]) # prin aceste structuri nu trece
    dw=edt_.edt(np.ascontiguousarray(lib));cost=np.where(lib,1+2.5*np.exp(-dw/1.2),np.where(greu,400,60.))
    ms=r(mg);cen=np.argwhere(ms).mean(0);src=np.argwhere(ms);src=src[(src[:,2]-cen[2])*sg>-.2]
    hm=r(he)&(edt_.edt(np.ascontiguousarray(~r(WM)))<1.6);hp=np.argwhere(hm);hx=p1(hp);say(sd,'Heschl: voxeli langa substanta alba',len(hp),hx.min(0),hx.max(0))
    if 1: # partea primara: medialul si mijlocul girusului
        k=(np.abs(hx[:,0])<56)&(hx[:,1]>-34)&(hx[:,1]<-10);hp=hp[k]
    m=MCP_Geometric(cost);m.find_costs(src);H0=[np.array(m.traceback(tuple(q))) for q in hp[rng.choice(len(hp),40)]]
    # coridorul: distanta pana la drumurile de cost minim
    cor=np.zeros(lib.shape,bool)
    for q in H0: cor[tuple(q.T)]=1
    dc=edt_.edt(np.ascontiguousarray(~cor));K=np.where(lib,np.exp(-(dc/3.2)**2)+1e-6,1e-9);K[r(he)]=1e-9;K[hm]=.5;yy=p1(np.stack(np.indices(K.shape),-1));K[yy[...,1]>-11]=1e-9;K[(yy[...,1]>-18)&(np.abs(yy[...,0])<30)]=1e-9;sk=np.zeros(lib.shape,bool);sk[tuple(hp.T)]=1;ss=np.zeros_like(sk);ss[tuple(src.T)]=1
    n=K.size;id_=np.arange(n).reshape(K.shape);I_,J_,V_=[],[],[]
    for a in range(3):
        s0=[slice(None)]*3;s1=[slice(None)]*3;s0[a]=slice(0,-1);s1[a]=slice(1,None);k=2/(1/K[tuple(s0)]+1/K[tuple(s1)]);I_+=[id_[tuple(s0)].ravel()];J_+=[id_[tuple(s1)].ravel()];V_+=[k.ravel()]
    I_,J_,V_=map(np.concatenate,(I_,J_,V_));A=coo_matrix((np.r_[V_,V_],(np.r_[I_,J_],np.r_[J_,I_])),(n,n)).tocsr();dg=np.asarray(A.sum(1)).ravel();fx=(sk|ss).ravel();v0=ss.ravel().astype(float);fr=~fx;Lp=(diags(dg)-A).tocsr();Aff=Lp[fr][:,fr];bb=-Lp[fr][:,fx]@v0[fx];d=Aff.diagonal();x,inf=cg(Aff,bb,rtol=1e-6,maxiter=3000,M=diags(1/d));u=v0.copy();u[fr]=x;u=u.reshape(K.shape);say(sd,'potential',inf)
    g=np.stack(np.gradient(u))*K;fib=[]
    Q=rng.permutation(np.argwhere(sk&hm))[:1000].astype(float);PT=[Q.copy()];viu=np.ones(len(Q),bool);gata=np.zeros(len(Q),bool) # inapoi, de la scoarta la geniculat: urca pe potential
    for _ in range(500):
        w=np.stack([map_coordinates(g[c],Q.T,order=1,mode='nearest') for c in range(3)],1);nw=np.linalg.norm(w,axis=1);viu&=nw>1e-14;Q=Q+np.where(viu[:,None],.4*w/np.maximum(nw,1e-30)[:,None],0);PT.append(Q.copy());i=tuple(np.round(Q).astype(int).clip(0,np.array(K.shape)-1).T);n_=viu&ss[i];gata|=n_;viu&=~n_
        if not viu.any(): break
    PT=np.stack(PT,1);bun=lib|r(he)|(edt_.edt(np.ascontiguousarray(~lib))<1.2)&~greu
    for q in PT[gata]:
        k=np.r_[True,np.linalg.norm(np.diff(q,axis=0),axis=1)>1e-6];q=q[k];i=np.round(q).astype(int).clip(0,np.array(K.shape)-1)
        if (~bun[tuple(i.T)]).sum()<=2: fib.append(q[::-1])
    say(sd,'fibre ajunse',int(gata.sum()),'pastrate',len(fib))
    fib=[spl(rez(p1(f)),2.2) for f in fib];lung=np.array([np.linalg.norm(np.diff(f,axis=0),axis=1).sum() for f in fib]);fib=[f for f,l in zip(fib,lung) if l<1.25*np.median(lung)];fib=fib[:110]
    lab=np.concatenate([L[tuple(np.round(poz(f)).astype(int).T)] for f in fib]);c=np.bincount(lab,minlength=len(ID));say(sd,'acustica',len(fib),'lungime',lung.mean().round(),{ID[k]:round(100*c[k]/len(lab),1) for k in np.argsort(-c)[:9]});OUT['radiatio-acustica-'+sd]=fib
    # bucla Meyer: din fata corpului geniculat lateral inainte, pe deasupra cornului temporal, intoarcere in fata varfului lui, inapoi pe peretele lateral, apoi pe drumul fibrelor optice inferioare din atlas pana la malul de jos al santului calcarin
    FO=[rez(p,1.) for p in FL['OpticRadiation'+h]];FO=[p if p[0,1]>p[-1,1] else p[::-1] for p in FO];C=[]
    for p in FO:
        k=np.flatnonzero(p[:,1]<-56)
        if len(k) and p[-1,1]<-70: C.append((p[k[0],2]+.5*p[-1,2],k[0],p))
    C.sort(key=lambda t:t[0]);C=C[:len(C)//2];say(sd,'fibre optice inferioare',len(C),'la y -56: x',np.round([min(c[2][c[1],0] for c in C),max(c[2][c[1],0] for c in C)],1),'z',np.round([min(c[2][c[1],2] for c in C),max(c[2][c[1],2] for c in C)],1))
    WT=np.isin(L,[k for k,i in enumerate(ID) if i.endswith(KA+sd) and not i.startswith(('capsula-ext','substantia-alba-insulae','cingulum','fornix'))]);WT|=np.isin(L,[k for k,i in enumerate(ID) if i.startswith(('fibrae','commissura-anterior','nucleus-caudatus-cauda')) and i.endswith(sd)]);obst=~WT;ad=edt_.edt(np.ascontiguousarray(WT),parallel=4)*H;ii=DT(~(ad>=1.2),return_distances=False,return_indices=True)
    lx=np.argwhere(lg)[:,::-1]*H+O;fa=lx[(lx[:,1]>np.quantile(lx[:,1],.6))&(np.abs(lx[:,0])>np.quantile(np.abs(lx[:,0]),.35))];ve=L==NR['ventriculus-lateralis-'+sd];vx=np.argwhere(ve)[:,::-1]*H+O;vx=vx[(vx[:,2]<3)&(np.abs(vx[:,0])>22)&(vx[:,1]>-45)];vf=vx[:,1].max()
    def corn(y): # cornul temporal la nivelul y: marginea laterala, plafonul
        q=vx[np.abs(vx[:,1]-np.clip(y,-38,vf-1.5))<1.6];return np.abs(q[:,0]).max(),q[:,2].max(),q[:,2].min()
    n=46;fib=[]
    for j in range(n):
        t=j/(n-1);c=C[int(rng.integers(len(C)))];ya=(vf+4.5)-(vf+4.5+27)*t**1.15+rng.normal(0,.5);a=fa[rng.integers(len(fa))];r_=rng.uniform(0,1) # ya: cat de in fata ajunge bucla
        xl,zt,zb=corn(ya-3);e=2.0+2.6*r_;q_=rng.uniform(-1,1);P_=[a,a+[sg*3.,2.,.8]]
        y1=a[1]+.55*(ya-a[1]);x1,z1,_=corn(y1);P_+=[[sg*(min(x1-4,33)),y1,z1+2.2+1.6*r_]] # deasupra plafonului
        P_+=[[sg*(xl-1.5),ya-.8,zt+1.6+1.3*r_],[sg*(xl+e*.75),ya-1.2,zt-1.5]] # intoarcerea
        yy=np.arange(ya-9,-50,-9.) if ya-9>-50 else np.array([])
        for y in yy: x2,z2,z3=corn(max(y,-38));u=np.clip((ya-y)/40,0,1);P_+=[[sg*(x2+e),y,(z2+z3)/2+(1-u)*(-1.5)*r_+u*2+4*q_*np.sin(np.pi*np.clip(u*1.05,0,1))]]
        P_+=[c[2][c[1]]];P_=np.array(P_,float);d=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P_,axis=0),axis=1)**.7)];q=CubicSpline(d,P_)(np.linspace(0,d[-1],260));q=np.r_[rez(q,1.),c[2][c[1]+1:]]
        nf=len(q)-len(c[2])+c[1]
        for _ in range(12): # ce iese din substanta alba este adus la cel mai apropiat punct din ea
            i=np.round(poz(q[3:nf])).astype(int);af=ad[tuple(i.T)]<.9;tt=ii[(slice(None),)+tuple(i.T)].T[:,::-1]*H+O;w=q[3:nf];w[af]+=.6*(tt[af]-w[af]);q[3:nf]=w;q=spl(q,1.6)
        fib.append(rez(spl(q,1.5),1.))
    lab=np.concatenate([L[tuple(np.round(poz(f)).astype(int).T)] for f in fib]);c=np.bincount(lab,minlength=len(ID));say(sd,'Meyer',len(fib),'varful cornului y',vf,'cel mai anterior y',max(f[:,1].max() for f in fib).round(1),{ID[k]:round(100*c[k]/len(lab),1) for k in np.argsort(-c)[:12]});OUT['radiatio-optica-'+sd]=fib
pickle.dump(OUT,open(W+'out/radiatii.pkl','wb'))
