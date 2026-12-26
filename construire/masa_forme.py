# Formele 3D ale regiunilor masei albe din out/masa.npz (masa.py), inchise si dintr-o bucata -> out/rep_zx_masa-{s,d}.pkl
import sys,os,re,pickle;sys.path.insert(0,'/home/user/w/scripts');sd=sys.argv[1];PARTE=sys.argv[2:]
import neted
from neted import *
import json
from skimage.graph import route_through_array
from scipy.ndimage import zoom
from rep_n import simp
S=json.load(open('/home/user/w/site/data/atlas.json'))['structuri'];neted.h=h=.5;q=json.load(open('/home/user/w/site/data/irm.json'));O=np.array(q['org'],float);L=np.load(W+'out/masa.npz')['L'];SI={'s':'l','d':'r'};R={};T_=np.array(json.load(open('/home/user/w/site/data/atlas.json'))['meta']['T']).reshape(3,4)
# pasul de netezire (mm), grosimea legaturii (mm), triunghiuri pe mm2
CFG_={'corpus-callosum':(1.0,1.6,.9),'forceps-minor':(1.4,2.2,.8),'forceps-major':(1.2,2.,.9),'tapetum':(.75,1.3,1.4),'fasciculus-uncinatus':(1.2,2.7,1.),'cingulum':(1.1,1.6,1.),'capsula-externa':(.45,.8,1.6),'capsula-extrema':(.45,.8,1.6),'capsula-interna-crus-anterius':(1.,1.6,1.),'capsula-interna-genu':(1.,1.6,1.4),'capsula-interna-crus-posterius':(1.,1.6,1.),'capsula-interna-pars-retrolentiformis':(1.,1.6,1.),'corona-radiata-anterior':(1.4,2.,.7),'corona-radiata-superior':(1.4,2.,.7),'corona-radiata-posterior':(1.3,2.,.8),'fasciculus-longitudinalis-superior-et-arcuatus':(1.4,2.,.7),'stratum-sagittale':(1.1,1.7,.9),'centrum-semiovale':(1.5,2.,.7),'substantia-alba-lobi-parietalis':(.8,0,.62),'substantia-alba-lobi-frontalis':(.8,0,.58),'substantia-alba-lobi-temporalis':(.8,0,.62),'substantia-alba-lobi-occipitalis':(.8,0,.62),'substantia-alba-basalis':(.7,0,1.),'substantia-alba-insulae':(.75,0,1.)}
def legate(phi,M,raza): # bucatile rupte de netezire se leaga pe drumul cel mai gros prin masca de plecare
    for _ in range(14):
        l,c=label(phi>0,np.ones((3,3,3)));s=np.bincount(l.ravel());s[0]=0
        if c<2: break
        o_=[a for a in np.argsort(-s) if s[a]>0]
        if s[o_[1]]*h**3<8: phi=np.where((l>0)&(l!=o_[0]),-.2,phi);break
        a=l==o_[0];b=l==o_[1];cost=np.where(M,1+4/(1+E(M)),40.);i0=np.array(np.unravel_index(np.where(b,E(~a),1e9).argmin(),a.shape));i1=np.array(np.unravel_index(np.where(a,((np.indices(a.shape)-i0[:,None,None,None])**2).sum(0),1e12).argmin(),a.shape))
        T,_c=route_through_array(cost,i0,i1,geometric=True);tr=np.zeros(a.shape,bool);tr[tuple(np.array(T).T)]=True;say('   leg',round(s[o_[1]]*h**3),'mm3 pe',len(T)*h,'mm');f=raza-E(~tr);k=.8;phi=np.maximum(phi,f)+np.maximum(k-np.abs(phi-f),0)**2/(4*k)
    return phi
def lamine(): # capsula externa si cea extrema ca foi continue: grosimea lor se masoara de la putamen, dupa pozitia claustrului, netezita; asa nu se rup acolo unde claustrul atinge putamenul in harta
    from masa import citeste,DE,G,NR,ID
    E5=citeste('/home/user/w/ex/eti5.bin');own=np.array([i.endswith('-'+sd) for i in ID]);pu=E5==NR['putamen-'+sd];cl=E5==NR['claustrum-'+sd];ins=np.isin(E5,np.flatnonzero((G=='cxi')&own));w=np.nonzero(cl|pu);b=tuple(slice(max(0,a.min()-20),a.max()+21) for a in w);z_=lambda m:zoom(np.clip(sdf(m[b]),-14,6),2,order=1,grid_mode=True,mode='nearest')
    neted.h=.5;sp,sc,si=z_(pu),z_(cl),z_(ins);neted.h=.25;H=.25;g=lambda a,s:gf(a.astype(np.float32),s/H);sp=g(sp,.5);dp=np.maximum(-sp,0);di=np.maximum(-si,0);dc=np.maximum(-sc,0);gp=np.stack(np.gradient(g(sp,.8)));gi=np.stack(np.gradient(g(si,1.2)));cos=(gp*gi).sum(0)/np.maximum(np.linalg.norm(gp,axis=0)*np.linalg.norm(gi,axis=0),1e-6) # gradientii celor doua campuri sunt opusi intre putamen si insula
    c=sc>0;cand=c&(dp<9);G1=g(cand,1.8);med=lambda q,s:g(np.where(cand,q,0),s)/np.maximum(g(cand,s),1e-5)
    m1=med(dp,1.8);v1=np.sqrt(np.maximum(med(dp*dp,1.8)-m1*m1,0));t1=m1-1.5*v1;t2=m1+1.5*v1;ar=g(cand,1.8)>.004;ar=E(E(~ar)<=3.5)>3.5;t1=np.clip(t1,.75,3.);t2=np.maximum(t2,t1+.5)
    D=(cos<-.2)&(dp+di<11)&(si<.2);D=E(E(~D)<=3.5)>3.5;l,_=label(D);D=l==np.bincount(l.ravel())[1:].argmax()+1
    e1=(sp<=0)&(dp<=t1)&(E(~D)<1.0)&(ar|(dp<.8));e2=(dp>=t2)&(dp<=np.where(dp+di-t2>.8,np.minimum(t2+1.7,9),t2+.8))&ar&(E(~D)<1.);o=O+.5*np.array([a.start for a in b][::-1])-.125;return dict(zip(('capsula-externa','capsula-extrema'),(e1,e2))),o
from scipy.ndimage import binary_fill_holes,binary_closing
def curat(phi,M,raza,t,mare=.09): # bucati tinute doar de un fir: cele mici se scot, cele mari se leaga gros
    D=E(phi>0);l,c=label(D>t)
    if c<2: return phi
    s=np.bincount(l.ravel()).astype(float);s[0]=0;ii=DT_(l==0,return_distances=False,return_indices=True);v=np.where(phi>0,l[tuple(ii)],0);s=np.bincount(v.ravel(),minlength=len(s)).astype(float);s[0]=0;o_=np.argsort(-s);mic=np.isin(v,[a for a in o_ if 0<s[a]<mare*s[o_[0]]])
    # din bucatile mici raman cele late cat gatul: se scot numai varfurile desprinse
    q,_=label(mic,np.ones((3,3,3)));z=np.bincount(q.ravel());z[0]=0;mic=(z*h**3>2.5)[q]
    if mic.any(): say('   scos',[round(x) for x in sorted(z*h**3)[::-1][:5] if x>2.5]);phi=np.where(mic,-.3,phi);phi=np.where(E(~mic)<=h*1.01,np.minimum(phi,.15*h),phi)
    for a in o_[1:]:
        if s[a]<mare*s[o_[0]]: break
        A=v==o_[0];B=v==a;hot=E(~A)<=h*1.8;hot&=B
        if not hot.any(): continue
        # grosimea locului de trecere
        c0=np.argwhere(hot);gr=D[tuple(c0.T)].max()
        if gr>raza*.8: say('   gat bun',round(float(gr),2));continue
        p=c0[np.argmin(((c0-c0.mean(0))**2).sum(1))];ax=[np.argwhere(m&(E(~hot)<raza*2.6)) for m in(A&(D>t),B&(D>t))]
        if min(map(len,ax))==0: continue
        i0,i1=[x.mean(0) for x in ax];i0,i1=[x[np.argmin(((x-q_)**2).sum(1))] for x,q_ in zip(ax,(i0,i1))];tr=np.zeros(phi.shape,bool);ln=np.concatenate([np.linspace(i0,p,60),np.linspace(p,i1,60)]).round().astype(int);tr[tuple(ln.T)]=True;f=raza-E(~tr);k=1.2;phi=np.maximum(phi,f)+np.maximum(k-np.abs(phi-f),0)**2/(4*k);say('   gat ingrosat',[round(s[o_[0]]*h**3),round(s[a]*h**3)],'de la',round(float(gr),2),'la',raza)
    return phi
from scipy.ndimage import distance_transform_edt as DT_
def umple_foaie(M): # gaurile unei foi, vazute din lateral, se acopera cu foaia vecina
    s=M.any(2);d=edt_.edt(~s)*h;c=edt_.edt(d<=2.5)*h>2.5;c=binary_fill_holes(c|s);X_=np.arange(M.shape[2]);t=M.sum(2);xm=np.where(s,(M*X_).sum(2)/np.maximum(t,1),0);w=gf(s.astype(np.float32),6);w3=gf(s.astype(np.float32),3);xg=np.where(w3>.05,gf(xm.astype(np.float32),3)/np.maximum(w3,1e-6),gf(xm.astype(np.float32),6)/np.maximum(w,1e-6));s=s&(t>=.6/h);g=c&~(edt_.edt(s)*h>.5);say('  acoperit mm2',round((c&~s).sum()*h*h));return M|(g[...,None]&(np.abs(X_[None,None]-xg[...,None])<.55/h))
LAM=None
for nume,(sg,raza,ds) in CFG_.items():
    if PARTE and nume not in PARTE: continue
    neted.h=h=.5
    i=nume+'-massa-alba-'+sd;k,s=next((k+1,s) for k,s in enumerate(S) if s['id']==i);M=np.asarray(L==k);nz=[np.flatnonzero(M.any(tuple(b for b in range(3) if b!=a))) for a in range(3)];lo=[max(0,a[0]-8) for a in nz];sl=tuple(slice(p,a[-1]+9) for p,a in zip(lo,nz));M=M[sl];n=np.array(M.shape);M=np.pad(M,[(0,int(x%2)) for x in n]);v0=M.sum()*h**3
    l,c=label(M,np.ones((3,3,3)));s_=np.bincount(l.ravel());s_[0]=0;M=s_[l]>((.02*s_.max()) if raza else (240 if 'lobi' in nume else 60));fin=nume.startswith('capsula-ex') or nume=='tapetum'
    neted.h=h=.5
    if nume.startswith('capsula-ex'):
        LAM=LAM or lamine();neted.h=h=.25;Mf=LAM[0][nume];l,c=label(Mf);Mf=l==np.bincount(l.ravel())[1:].argmax()+1;Mf=umple_foaie(umple_foaie(Mf));phi=net(Mf,.45,1);M2=umple_foaie(phi>-.12);phi=net(M2,.45,1);oo=LAM[1]
    elif fin: # laminele: grila de doua ori mai fina
        f0=np.clip(sdf(M),-4,4);f2=zoom(f0,2,order=1,grid_mode=True,mode='nearest');neted.h=h=.25;Mf=f2>0;phi=net(Mf,sg,1);phi=legate(phi,Mf,raza) if raza else phi;lb,cb=label(phi>0);oo=O+.5*np.array(lo[::-1])-.125
    else: phi=net(M,sg,1 if sg<1 else 2);phi=legate(phi,M,raza) if raza else phi;oo=O+h*np.array(lo[::-1])
    if raza: phi=curat(phi,M,raza,.45 if fin else .75);phi=legate(phi,M if not fin or phi.shape==M.shape else phi>-.6,raza)
    if not raza:
        l,c=label(phi>0,np.ones((3,3,3)));sz=np.bincount(l.ravel())*h**3;sz[0]=0;mic=(l>0)&(sz[l]<(100 if 'lobi' in nume else 50));phi=np.where(mic,-.2,phi)
        if 'basalis' not in nume and phi.shape==M.shape: phi=legate(phi,M,.8) # varfurile de girus desprinse de netezire raman legate de miez
    # gauri mici in lamine: inchidere
    r=intreg(phi,oo,1 if not fin and sg<1 else 2);v,f=np.asarray(r['v'],float),np.asarray(r['f']);P_=v[f];ar=np.linalg.norm(np.cross(P_[:,1]-P_[:,0],P_[:,2]-P_[:,0]),axis=1).sum()/2;nt=int(min(len(f),max(1500,ar*ds)));v,f=simp(v,f,nt);v=np.asarray(v,float);f=np.asarray(f,np.int64)
    x=((v-oo)/h)[:,::-1].T;g=np.gradient(gf(phi,1.));nn=un(-np.stack([mc(d,x,order=1,mode='nearest') for d in g],1))[:,::-1]
    P=v@T_[:,:3].T+T_[:,3];N_=un(nn@np.linalg.inv(T_[:,:3]));f=f[:,::-1] if np.linalg.det(T_[:,:3])<0 else f;c_=np.cross(P[f[:,1]]-P[f[:,0]],P[f[:,2]]-P[f[:,0]])
    if ((P[f[:,0]]-P.mean(0))*c_).sum()<0: f=f[:,::-1];c_=-c_
    if (c_*N_[f[:,0]]).sum()<0: N_=-N_
    e=P.shape[0]-len(f)//2;R[(s['la'].replace(')',''),SI[sd])]=dict(v=P,f=f,n=N_,vol=round(float(v0)));say(i,'harta',round(v0),'forma',round((phi>0).sum()*h**3),'bucati',label(phi>0)[1],'arie',round(ar),'fete',len(f),'euler',e)
F=W+f'out/rep_zx_masa-{sd}.pkl'
if PARTE and os.path.exists(F): R={**pickle.load(open(F,'rb')),**R}
pickle.dump(R,open(F,'wb'))
