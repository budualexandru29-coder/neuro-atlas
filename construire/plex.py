# Plexul coroid al ventriculilor laterali: franjurile luminoase vazute in lichid pe imaginea de 0,2 mm, impreuna cu cordonul de dinainte, tinute in intregime inauntrul ventriculului -> out/rep_zv_plex.pkl (dupa ventri.py)
from neted import *
from citire import S as SS,ia
from common import ap,T,Ti
z=np.load('/tmp/au/vent0.npz');o=np.array([-46.,-92.,-62.]);I=gf(z['I'].astype(np.float32),.8);n=np.array(I.shape[::-1]);LV=np.load(W+'out/ventri.npz')['L'];R={};Ni=np.linalg.inv(T[:3,:3]);rng=np.random.default_rng(3)
for k,sd,la in((1,'s','l'),(2,'d','r')):
    M=LV==k;w=tuple(slice(max(a.min()-6,0),a.max()+7) for a in np.nonzero(M));M=M[w];i=I[w];oo=np.array([w[2].start,w[1].start,w[0].start])*h+o;e=E(M)
    lum=M&(i>84);l,c=label(lum);t=np.bincount(l.ravel(),minlength=c+1);marg=np.bincount(l[lum&(e<.6)],minlength=c+1);inm=lum&(e>.95);t2=np.bincount(l[inm],minlength=c+1)
    P=(E(~inm)<=.6)&lum&(e>.45);P=E(~(E(~P)<=.4))>.2 if 0 else P;l,c=label(P,np.ones((3,3,3)));t=np.bincount(l.ravel());t[0]=0;P=(t[l]*h**3>2.5)
    s=next(s for s in SS if s['id']=='plexus-choroideus-ventriculi-lateralis-'+sd);p,f=ia(s);Q=umple(ap(Ti,p),f,oo,np.array(M.shape[::-1]),h)&(e>.45);say(sd,'franjuri in imagine',round(P.sum()*h**3),'cordonul vechi ramas inauntru',round(Q.sum()*h**3),'comun',round((P&Q).sum()*h**3))
    A_=P|Q;f0=gf(A_.astype(np.float32),.9)-.42;g=gf(rng.normal(size=M.shape).astype(np.float32),1.7);g/=g.std();phi=np.minimum(f0+.05*np.clip(g,-1.6,1.6),(e-.3)/2).astype(np.float32);l,c=label(phi>0,np.ones((3,3,3)));t=np.bincount(l.ravel());t[0]=0;q=np.argsort(-t)[:8];say('  bucati',(t[q]*h**3).round(1).tolist(),'z,y',[(np.array([a.mean() for a in np.nonzero(l==b)])[::-1]*h+oo).round().tolist() for b in q[:5] if t[b]]);
    # cornul frontal si cel occipital nu au plex: raman corpul, atriul si cornul temporal, legate prin lumen
    from skimage.graph import route_through_array
    G=np.stack(np.nonzero(l==t.argmax()),1);keep=[b for b in np.argsort(-t) if t[b]*h**3>8 and b!=t.argmax()];cost=np.where(M,1+2/(.3+e),80.);phi=np.where((l>0)&(l!=t.argmax()),-.1,phi);X=[]
    for b in keep:
        q=np.stack(np.nonzero(l==b),1);m=q.mean(0)[::-1]*h+oo
        if m[2]>-2 or m[1]<-46 or m[1]>-11.5 or abs(m[0])<17: continue
        X.append((b,q,m))
    for b,q,m in sorted(X,key=lambda a:a[2][1]):
        d,j=KD(G[::3]).query(q[::3]);a0,b0=q[::3][d.argmin()],G[::3][j[d.argmin()]];Tr,_=route_through_array(cost,a0,b0,geometric=True);tr=np.ones(M.shape,bool);p_=gf(np.array(Tr,float),[4,0]);p_=np.concatenate([np.linspace(u,v_,4) for u,v_ in zip(p_,p_[1:])]).round().astype(int);tr[tuple(p_.T)]=False;phi=np.where(l==b,.12,phi);phi=np.maximum(phi,np.minimum((.62-E(tr))/2,(e-.25)/2));G=np.r_[G,q,p_];say('  legat',m.round().tolist(),len(Tr)*h)
    phi=gf(np.clip(phi,-.6,.6).astype(np.float32),.7);l,c=label(phi>0,np.ones((3,3,3)));t=np.bincount(l.ravel());t[0]=0;say('  ramase',(np.sort(t)[::-1][:4]*h**3).round(1));phi=np.where((l>0)&(l!=t.argmax()),-.1,phi)
    zz=(np.arange(M.shape[1])*h+oo[1])[None,:,None];phi=np.where((zz>7)|(zz<-51),-.1,phi)
    from rep_n import simp
    r=intreg(phi,oo,1);v_,f_=simp(r['v'],r['f'],45000);v_=np.asarray(v_,float);xx=((v_-oo)/h)[:,::-1].T;g_=np.gradient(gf(phi.astype(np.float32),.7));r.update(v=v_,f=np.asarray(f_,np.int64),n=un(-np.stack([mc(d_,xx,order=1,mode='nearest') for d_ in g_],1))[:,::-1]);v=ap(T,r['v']);nn=un(r['n']@Ni);f=r['f'];c=np.cross(v[f[:,1]]-v[f[:,0]],v[f[:,2]]-v[f[:,0]]);f=f if (c*nn[f[:,0]]).sum()>0 else f[:,::-1];R['Plexus choroideus ventriculi lateralis',la]=dict(v=v,f=f,n=nn,vol=r['vol'],src='E',fid='S');say(sd,round(r['vol']),len(f))
pickle.dump(R,open(W+'out/rep_zv_plex.pkl','wb'))
