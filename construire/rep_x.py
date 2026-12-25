# Corecturile verificarii generale: nucleii nervilor cranieni si alti nuclei mici ai trunchiului asezati dupa creierul ex vivo (podeaua ventriculului IV, jaloane citite pe felii axiale),
# nucleii septali si fastigiali, stria terminala in santul talamo-caudat, claustrul si fornixul scoase din vecini -> out/rep_x.pkl
import sys;sys.path.insert(0,'/home/user/w/scripts')
_a=sys.argv[:]
from rep_n import *
from scipy.ndimage import distance_transform_edt as edt
sys.argv=_a
from scipy.spatial import cKDTree
def baza(pana='x'): # structurile, asa cum le aseaza pack.py inaintea acestui pas
    s=open(W+'scripts/pack.py').read().split("ORD=[")[0];s=s.replace("sorted(glob.glob(W+'out/rep_*.pkl'))",f"[p for p in sorted(glob.glob(W+'out/rep_*.pkl')) if os.path.basename(p)[4]<{pana!r}]");g={};exec(s,g);return g['R']
E_=lambda m:edt_.edt(m,parallel=1)
def tub(G,o,H,P,R,n=60): # camp 1-|d|/r in jurul unui traseu cu raze (x,y,z) variabile
    P=np.atleast_2d(np.asarray(P,float));R=np.asarray(R,float);R=np.broadcast_to(R if R.ndim==2 else np.repeat(np.atleast_1d(R)[:,None],3,1) if np.size(R)==len(P)!=3 or R.ndim==1 and len(P)==len(R)!=3 else np.broadcast_to(R,(len(P),3)),(len(P),3))
    if len(P)>1:
        t=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))];n=max(int(t[-1]/.2),4);u=np.linspace(0,t[-1],n);P=(PchipInterpolator(t,P)(u));R=PchipInterpolator(t,R)(u)
    F=np.full(G.shape[:3],-9.,np.float32)
    for p,r in zip(P,R):
        lo=np.maximum(np.floor((p-r*1.5-o)/H).astype(int),0);hi=np.ceil((p+r*1.5-o)/H).astype(int)+2;s=tuple(slice(a,b) for a,b in zip(lo[::-1],hi[::-1]));F[s]=np.maximum(F[s],1-np.linalg.norm((G[s]-p)/r,axis=-1))
    return F
def grila(o,n,H): k,j,i=np.meshgrid(*[np.arange(m) for m in n[::-1]],indexing='ij');return (np.stack([i,j,k],-1)*H+o).astype(np.float32)
def corp(r): v=ap(T,r['v']);nn=unit(np.asarray(r['n'])@np.linalg.inv(T[:3,:3]));return dict(v=v,f=r['f'],n=nn,ao=None)
# jaloane pe partea dreapta (x>0), oglindite in stanga. raze in mm: (x,y,z) sau una singura
CN={
'Nucleus nervi oculomotorii':([(1.4,-26.5,-6.5),(1.6,-28.5,-10),(1.8,-29,-13)],[(.9,.9,.9),(1.15,1.2,1.2),(.8,.8,.9)]),
'Nucleus accessorius nervi oculomotorii':([(.65,-28,-7.2),(.8,-29.9,-11)],[(.45,.5,.5),(.5,.55,.5)]),
'Nucleus nervi trochlearis':([(1.75,-30.3,-15.6),(1.9,-31,-17.2)],[(.8,.75,.7),(.8,.75,.7)]),
'Nucleus motorius nervi trigemini':([(6.6,-36.,-29.6),(6.7,-36.6,-32.6)],[(1.35,1.45,1.3),(1.2,1.4,1.3)]),
'Nuclei sensorii nervi trigemini':([(4.2,-30.,-11.),(5.2,-33.5,-22),(6.4,-36.6,-27.5),(9.2,-36.6,-30.2),(9.4,-37.,-32.5),(8.9,-38.4,-38),(8.4,-40.8,-44),(7.4,-43.8,-50),(6.6,-45.2,-54),(6.,-46.4,-58),(4.9,-47.8,-62),(4.2,-48.4,-67),(3.5,-48.9,-74),(3.2,-49.,-83)],[(.4,.4,.5),(.4,.4,.5),(.45,.45,.5),(1.35,1.8,1.6),(1.35,1.8,1.6),(1.15,1.5,1.2),(1.1,1.4,1.2),(1.1,1.35,1.2),(1.1,1.3,1.2),(1.1,1.2,1.2),(1.1,1.1,1.2),(1.1,1.,1.2),(1.1,.9,1.2),(.9,.75,1.)]),
'Nucleus nervi abducentis':([(3.,-38.7,-37.),(3.,-39.1,-39.)],[(1.05,1.1,1.),(1.05,1.1,1.)]),
'Nucleus nervi facialis':([(5.3,-36.2,-39.8),(5.6,-36.6,-42),(5.6,-37.6,-44.3)],[(1.1,1.1,1.),(1.35,1.3,1.2),(1.1,1.1,1.)]),
'Nucleus salivatorius superior':([(5.2,-38.3,-40.2),(5.2,-38.8,-42)],[(.6,.6,.7),(.6,.6,.7)]),
'Nucleus salivatorius inferior':([(4.7,-41.2,-44.4),(4.6,-41.7,-46)],[(.55,.55,.6),(.55,.55,.6)]),
'Nuclei vestibulares':([(6.6,-39.8,-34.8),(6.7,-41.2,-39),(6.6,-42.6,-43.5),(6.,-43.8,-47.5)],[(1.3,1.1,1.),(2.6,1.35,1.3),(2.6,1.3,1.3),(1.5,1.,1.1)]),
'Nucleus cochlearis posterior':([(10.8,-43.3,-44.),(11.7,-42.9,-45.6)],[(1.2,.8,.9),(1.2,.8,.9)]),
'Nucleus cochlearis anterior':([(11.5,-40.8,-42.),(12.,-40.,-44.4)],[(1.,1.3,1.),(1.,1.3,1.1)]),
'Nucleus tractus solitarii':([(5.,-42.,-44.),(4.7,-42.9,-47),(3.9,-43.6,-50),(2.8,-45.2,-54),(1.4,-46.3,-58.5)],[(.7,.7,.7),(.85,.85,.8),(.9,.85,.8),(.85,.8,.8),(.6,.6,.7)]),
'Nucleus dorsalis nervi vagi':([(2.8,-43.2,-46.4),(2.4,-43.9,-50),(1.7,-45.,-54),(1.,-45.8,-57.5)],[(.6,.5,.6),(.85,.65,.7),(.75,.6,.7),(.5,.45,.6)]),
'Nucleus nervi hypoglossi':([(1.35,-42.3,-46.6),(1.3,-43.4,-50),(1.2,-44.3,-54),(1.,-44.9,-58)],[(.75,.75,.8),(.95,.95,.9),(.95,.9,.9),(.65,.65,.8)]),
'Nucleus ambiguus':([(4.9,-39.7,-45.5),(4.7,-41.,-50),(4.4,-42.5,-58)],[(.6,.6,.7),(.6,.6,.7),(.55,.55,.7)])}
NOI={
'Locus coeruleus':('Locus coeruleus (A6)',[(4.1,-34.3,-21.5),(4.6,-35.6,-24.5),(5.2,-37.4,-29.5),(5.7,-38.3,-32)],[(.4,.45,.6),(.7,.75,.7),(.85,.85,.7),(.45,.45,.6)],'punte','#4d6fb3','Sursa principală de noradrenalină a creierului: proiectează difuz spre scoarță, cerebel și măduvă. Menține starea de veghe și atenția.'),
'Nucleus olivaris superior':('Nucleu olivar superior',[(5.8,-33.4,-37.4),(6.,-33.8,-40.4)],[(1.,.85,.9),(1.,.85,.9)],'punte','#c9a13f','Prima stație a căii auditive care primește semnale de la ambele urechi; compară timpul și intensitatea sunetului, pentru localizarea lui.'),
'Nucleus gracilis':('Nucleu gracil (Goll)',[(1.7,-47.3,-54.6),(1.7,-48.1,-57.5),(1.4,-48.6,-61.),(1.1,-48.6,-63.5)],[(.7,.6,.7),(1.05,1.,.9),(.95,1.,.9),(.6,.7,.7)],'bulb','#3f7fb5','Al doilea neuron al tactului fin și al propriocepției pentru membrul inferior. Fibrele lui se încrucișează și formează lemniscul medial.'),
'Nucleus cuneatus':('Nucleu cuneat (Burdach)',[(4.6,-46.2,-52.6),(4.2,-47.2,-55.5),(3.5,-48.3,-59),(3.,-48.6,-62.5)],[(.8,.6,.7),(1.25,1.,.9),(1.05,1.05,.9),(.6,.75,.7)],'bulb','#5fa0c9','Al doilea neuron al tactului fin și al propriocepției pentru membrul superior și partea superioară a trunchiului. Fibrele lui se încrucișează și formează lemniscul medial.')}
if __name__=='__main__':
    B=pickle.load(open('/tmp/B.pkl','rb')) if 'rapid' in sys.argv else baza();get=lambda la,s:next(r for r in B if r['la'].lower()==la.lower() and r['side']==s);M=lambda r:ap(Ti,np.asarray(r['v'],float));F={};noi=[]
    fv=lambda r:np.asarray(r['f'],np.int64)
    # ---- fata posterioara a bulbului inchis: tuberculii gracil si cuneat lipseau (suprafata cobora in dreptul obexului); conturul masurat pe felii axiale
    r=get('Medulla oblongata','m');v=M(r);H=.3;o,n=cutie(v,H);Q=[q for q in B if q['g']=='bs'];k=np.cumsum([0]+[len(q['v']) for q in Q]);U=umple(np.concatenate([M(q) for q in Q]),np.concatenate([fv(q)+a for q,a in zip(Q,k)]),o,n,H)
    xs=np.arange(n[0])*H+o[0];zs=np.arange(n[2])*H+o[2];yd=np.where(U.any(1),U.argmax(1)*H+o[1],np.nan);ZK=[-52.5,-54,-57,-60,-63,-67];XK=[0,2.4,4.8,7,9]
    from scipy.interpolate import RegularGridInterpolator
    Y_=RegularGridInterpolator((ZK[::-1],XK),np.array([[9,9,9,9,9],[-47.7,-47.6,-47.,-46.,9],[-49.4,-49.2,-48.5,-47.2,9],[-50.3,-50.3,-49.2,-47.6,9],[-49.3,-49.4,-48.8,-47.6,9],[9,9,9,9,9.]])[::-1],bounds_error=False,fill_value=9.)
    ZZ,XX=np.meshgrid(zs,xs,indexing='ij');y=Y_(np.c_[ZZ.ravel(),np.abs(XX).ravel()]).reshape(ZZ.shape);D_=np.where(np.isfinite(yd)&(y<0),np.minimum(y-yd,0),0);D_=gaussian_filter(D_,1.5/H);yd=np.where(np.isfinite(yd),yd,-44.)
    q=np.stack([(v[:,2]-o[2])/H,(v[:,0]-o[0])/H]);d=map_coordinates(D_,q,order=1);y0=map_coordinates(gaussian_filter(yd,1),q,order=1);t=np.clip((-41.-v[:,1])/np.maximum(-41.-y0,1),0,1);v2=v.copy();v2[:,1]+=d*t*t*(3-2*t);f=fv(r);p=ap(T,v2);nn=np.zeros_like(p);c=np.cross(p[f[:,1]]-p[f[:,0]],p[f[:,2]]-p[f[:,0]]);[np.add.at(nn,f[:,i],c) for i in range(3)];w=np.clip(-(d*t)/.3,0,1)[:,None];nn=unit(np.asarray(r['n'])*(1-w)+unit(nn)*w)
    F[('Medulla oblongata','m')]=dict(v=p,f=f,n=nn,ao=r.get('ao'));r['v']=p;print('bulb mutat max',-d.min().round(2),'puncte',(d<-.2).sum())
    # ---- trunchiul: un singur camp, fiecare voxel apartine nucleului celui mai apropiat
    H=.12;o=np.array([-15.,-54.,-88.]);n=np.array([int(30/H)+1,int(32/H)+1,int(86/H)+1])
    lim=np.zeros(n[::-1],bool)
    Q=[r for r in B if r['g']=='bs' and 'lines' not in r];k=np.cumsum([0]+[len(r['v']) for r in Q]);lim=umple(np.concatenate([M(r) for r in Q]),np.concatenate([fv(r)+a for r,a in zip(Q,k)]),o,n,H) # peretele trunchiului este impartit intre mai multe piese (oliva, tuberculi)
    lim[:int((-60-o[2])/H)]=True # sub bulb decide maduva
    li=E_(lim)*H>.25;v4=umple(M(get('Ventriculus quartus','m')),fv(get('Ventriculus quartus','m')),o,n,H);aq=umple(M(get('Aqueductus mesencephali','m')),fv(get('Aqueductus mesencephali','m')),o,n,H);li&=E_(~(v4|aq))*H>.2;print('limite',lim.sum()*H**3)
    G=grila(o,n,H);TOT={**{k:v for k,v in CN.items()},**{k:v[1:3] for k,v in NOI.items()}}
    for m,s in((1,'r'),(-1,'l')):
        K=list(TOT);best=np.zeros(n[::-1],np.float32);L=np.zeros(n[::-1],np.uint8)
        for i,k in enumerate(K):
            P,R=TOT[k];c=tub(G,o,H,np.array(P)*[m,1,1],np.array(R));u=c>best;best[u]=c[u];L[u]=i+1
        L[~li]=0
        for i,k in enumerate(K):
            U=L==i+1;t=np.argwhere(U);w=[slice(max(a-8,0),b+9) for a,b in zip(t.min(0),t.max(0))];c0=(best>0)&True
            r=plasa(U[tuple(w)],o+np.array([q.start for q in w])[::-1]*H,H,.22,.06,ntri=int(np.clip(U.sum()*H**3*30,700,3200)));V=vol_(r['v'],r['f'])[0];d=dict(corp(r),fid='R',src='E',vol=V);print(k,s,round(V,1),'taiat %.2f'%(1-U.sum()/max((tub(G,o,H,np.array(TOT[k][0])*[m,1,1],np.array(TOT[k][1]))>0).sum(),1)),len(r['f']))
            if k in CN: F[(k,s)]=d
            else: ro,_,_,_,c_,nota=NOI[k];noi.append({**dict(src='E',key='x_'+k,side=s,ro=ro,la=k,g='bn',c=c_,nota=nota),**d})
    # ---- septul si nucleii fastigiali
    H=.15;o=np.array([-6.,-1.,-9.]);n=np.array([81,101,90]);G=grila(o,n,H);U=np.zeros(n[::-1],bool)
    for m in(1,-1): U|=tub(G,o,H,[(m*1.5,5.4,-2.6),(m*1.6,8.,-.8),(m*1.5,10.2,.6)],[(1.1,1.5,2.),(1.25,1.9,2.9),(1.,1.4,2.2)])>0
    for la,s in(('Ventriculus tertius','m'),('Ventriculus lateralis','l'),('Ventriculus lateralis','r'),('Fornix','m'),('Commissura anterior','m')): r=get(la,s);U&=E_(~umple(M(r),fv(r),o,n,H))*H>.2
    l,k=label(U);print('sept componente',np.bincount(l.ravel())[1:]*H**3)
    rr=[];
    for m in(1,-1): r=plasa(U&((G[...,0]*m)>.12),o,H,.3,.08,ntri=1400);rr.append(corp(r))
    F[('Nuclei septales','m')]=dict(v=np.r_[rr[0]['v'],rr[1]['v']],f=np.r_[rr[0]['f'],rr[1]['f']+len(rr[0]['v'])],n=np.r_[rr[0]['n'],rr[1]['n']],ao=None,fid='R',src='E',vol=U.sum()*H**3)
    for m,s in((1,'r'),(-1,'l')):
        o=np.array([m*3.-5,-63.,-36.]);n=np.array([67,101,94]);G=grila(o,n,H);U=tub(G,o,H,[(m*2.3,-55.8,-28.3),(m*2.2,-53.,-28.)],[(1.35,1.7,1.7),(1.25,1.5,1.5)])>0
        for la,q in(('Ventriculus quartus','m'),('Nuclei interpositi',s)): r=get(la,q);U&=E_(~umple(M(r),fv(r),o,n,H))*H>.25
        r=plasa(U,o,H,.3,.08,ntri=1200);F[('Nucleus fastigii',s)]=dict(corp(r),fid='R',src='E',vol=vol_(r['v'],r['f'])[0]);print('fastigial',s,F['Nucleus fastigii',s]['vol'])
    # ---- stria terminala: urmeaza santul dintre talamus si caudat
    for s in 'lr':
        r=get('Stria terminalis',s);v,f=M(r),fv(r);e=np.r_[f[:,:2],f[:,1:]];g=sp.coo_matrix((np.linalg.norm(v[e[:,0]]-v[e[:,1]],axis=1),(e[:,0],e[:,1])),(len(v),)*2).tocsr();dj=lambda i:sp.csgraph.dijkstra(g,directed=False,indices=i);lb=sp.csgraph.connected_components(g,directed=False)[1];print('stria piese',np.bincount(lb),[v[lb==i].mean(0).round(0).tolist() for i in range(lb.max()+1)])
        k=lb==np.bincount(lb).argmax();a=np.flatnonzero(k)[0];a=np.where(k,dj(a),-1).argmax();d=np.where(k,dj(a),np.nan)
        q=np.arange(0,np.nanmax(d),1.2);c=np.array([v[np.abs(d-t)<1.8].mean(0) for t in q if (np.abs(d-t)<1.8).any()]);o=c.min(0)-6;H=.25;n=np.ceil((c.max(0)+6-o)/H).astype(int)+1;S_=[]
        for la in('Thalamus','Nucleus caudatus','Ventriculus lateralis'):
            t=get(la,s);u=umple(M(t),fv(t),o,n,H);S_.append(np.where(u,-E_(u),E_(~u)).astype(np.float32)*H)
        at=lambda V,p:map_coordinates(V,((p-o)/H).T[::-1],order=1,mode='nearest');gr=[np.stack(np.gradient(gaussian_filter(V,2)),-1)[...,::-1] for V in S_[:2]];c0=c.copy()
        for _ in range(300):
            dc=.03*(c0-c);
            for V,gg in zip(S_[:2],gr): k=at(V,c);nn=unit(np.stack([at(gg[...,i],c) for i in range(3)],1));dc+=np.clip(.55-k,0,.4)[:,None]*nn*.6
            c=c+dc;c[1:-1]=.15*c[:-2]+.7*c[1:-1]+.15*c[2:]
        print('stria',s,'in talamus',(at(S_[0],c)<0).mean().round(2),'inainte',(at(S_[0],c0)<0).mean().round(2),'in caudat',(at(S_[1],c)<0).mean().round(2),'mutat',np.linalg.norm(c-c0,axis=1).max().round(1))
        H=.14;o=c.min(0)-2;n=np.ceil((c.max(0)+2-o)/H).astype(int)+1;U=tub(grila(o,n,H),o,H,c,np.full((len(c),3),.62))>0;r=plasa(U,o,H,.2,.1,ntri=2600);F[('Stria terminalis',s)]=corp(r)
    # ---- claustrul langa putamen, fornixul langa talamus: partea comuna ramane vecinului
    for la,s,vec,g in(('Claustrum','l',[('Putamen','l')],.35),('Claustrum','r',[('Putamen','r')],.35),('Fornix','m',[('Thalamus','l'),('Thalamus','r')],.1)):
        r=get(la,s);H=.3;o,n=cutie(M(r),H);U=umple(M(r),fv(r),o,n,H);a=U.sum()*H**3
        for q in vec: t=get(*q);U&=E_(~umple(M(t),fv(t),o,n,H))*H>g
        if la=='Fornix': # punti scurte intre bucati, pe langa talamus
            T_=np.zeros_like(U)
            for q in vec: t=get(*q);T_|=umple(M(t),fv(t),o,n,H)
            from skimage.graph import route_through_array
            cost=np.where(E_(~T_)*H>1.2,1.,np.where(T_,400.,12.));l,k=label(E_(~(E_(U)*H>.75))*H<=.75);l[~U]=0;b=np.bincount(l.ravel());b[0]=0;mare=l==b.argmax() # si gaturile prea subtiri se ingroasa
            for i in np.argsort(-b)[1:]: # bucatile rupte se leaga de rest pe drumul cel mai scurt din afara talamusului
                if b[i]*H**3<4: continue
                d_,ix=edt(~mare,return_indices=True);p=np.argwhere(l==i);p=p[d_[tuple(p.T)].argmin()];q_=ix[(slice(None),*p)];c_,_=route_through_array(cost,p,q_,fully_connected=True,geometric=True);W_=np.zeros_like(U);W_[tuple(np.array(c_).T)]=True;print('fornix punte',round(b[i]*H**3,1),'lungime mm',len(c_)*H)
                U|=E_(~W_)*H<=1.7;mare|=U&(l==i)|W_
        if la=='Fornix': l,k=label(U);b=np.bincount(l.ravel());b[0]=0;U=l==b.argmax()
        l,k=label(U);z=np.sort(np.bincount(l.ravel())[1:]*H**3)[::-1];print(la,s,round(a),'->',round(U.sum()*H**3),'componente',z[:6].round(1))
        if la!='Fornix' or z[0]>.9*z.sum(): r_=plasa(U,o,H,.45 if la!='Fornix' else .3,.3);F[(la,s)]=dict(corp(r_),vol=vol_(r_['v'],r_['f'])[0])
    # ---- resturi mici desprinse de structura lor (sub 15 % din suprafata bucatii principale)
    for r in B:
        k=(r['la'],r['side'])
        if k in F or 'lines' in r or r['g'] not in('bg','am','hp','th','di','hy','bn','ve','cbn','wc','wm') or r['la'].startswith('Substantia alba') and r['src']=='E' and 'hemispherii' not in r['la'] or r['key']=='wm' and r['src']!='E': continue
        f=fv(r);v=np.asarray(r['v'],float);_,l=sp.csgraph.connected_components(sp.coo_matrix((np.ones(len(f)*2),(np.r_[f[:,0],f[:,1]],np.r_[f[:,1],f[:,2]])),(len(v),)*2),directed=False);c=l[f[:,0]];ar=np.bincount(c,np.linalg.norm(np.cross(v[f[:,1]]-v[f[:,0]],v[f[:,2]]-v[f[:,0]]),axis=1)/2)
        ar=ar[c]/ar.max();q=ar<.15
        if q.any(): F[k]=dict(v=r['v'],f=f[~q],n=r.get('n'),ao=r.get('ao'),**({'lim':r['lim']} if r.get('lim') is not None else {}));print('insule',k,q.sum(),'triunghiuri')
    F['noi']=noi;pickle.dump(F,open(W+'out/rep_x.pkl','wb'));print(len(F)-1,len(noi))
