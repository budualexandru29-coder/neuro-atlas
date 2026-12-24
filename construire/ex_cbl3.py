# Cerebelul, a treia incercare: contur exterior neted + santurile dintre folii sapate pe linia unde se intalnesc malurile. 0,2 mm -> cb3.npz (camp), cb_wm3.npy
import numpy as np,sys,time,edt as edt_
sys.path.insert(0,'/home/user/w/scripts')
from ex_pial import creste
from scipy.ndimage import gaussian_filter as gf,label,distance_transform_edt as edt,zoom,generate_binary_structure as gbs,binary_opening as opn,binary_dilation as dil
X='/home/user/w/ex/';t0=time.time();say=lambda *a:print(round(time.time()-t0),*a,flush=True);V=.2
ed=lambda b:edt_.edt(np.ascontiguousarray(b),parallel=4)*V
P=sys.argv[1]
if P=='A':
    u=np.load(X+'u200.npy',mmap_mode='r');s=np.load(X+'cb_org.npy');o=np.load(X+'cb.npy');A2=np.load(X+'A200.npy');O=A2[:3,3]+.2*s[::-1]
    wm0=np.load(X+'cb_wm.npy')
    for ax,lim in((0,0),(0,0),(1,0)): # resturi de dura si radacini lipite dedesubt / in spate
        q=np.moveaxis(o,ax,0);z0=int((-46-O[2])/.2) if ax==0 else q.shape[0]//3;fi=q.argmax(0);J,K_=np.meshgrid(*[np.arange(k) for k in fi.shape],indexing='ij');run=np.zeros(fi.shape,int);on=q.any(0)
        for k in range(12): run+=((run==k)&q[np.minimum(fi+k,q.shape[0]-1),J,K_]).astype(int)
        bad=on&(run<=9)&(fi<z0);bad=opn(bad,np.ones((5,5)))
        for k in range(10): r_=bad&(k<run);q[(fi+k)[r_],J[r_],K_[r_]]=False
    dom=ed(ed(~np.pad(o,8))<=1.4)>1.4;dom=dom[8:-8,8:-8,8:-8]|o;dom=ed(ed(dom)>1.6)<=1.6 if 0 else dom;e=ed(dom)>1.4;dom=ed(~e)<=1.45;l,k=label(dom);z=np.bincount(l.ravel());z[0]=0;dom=l==z.argmax();del l;say('domeniu cm3',dom.sum()*.008/1000)
    r=[np.where(dom.any(a))[0] for a in((1,2),(0,2),(0,1))];b=tuple(slice(max(q[0]-6,0),q[-1]+7) for q in r);dom=dom[b];np.save(X+'cb3_b.npy',np.array([[q.start,q.stop] for q in b]))
    m=np.asarray(u[tuple(slice(s[i]+b[i].start,s[i]+b[i].start+dom.shape[i]) for i in range(3))]).astype(np.float32);say(m.shape)
    # anvelopa superioara = substanta cenusie
    ms=gf(m,1.2)[::4,::4,::4];d2=dom[::4,::4,::4]&(ed(dom)[::4,::4,::4]>.5);lm=np.log(np.maximum(ms-46,3));nc=lambda v,w,s:gf((v*w).astype(np.float32),s/.8)/np.maximum(gf(w.astype(np.float32),s/.8),1e-3)
    B=nc(lm,d2,4.)
    for it in range(12):
        w=d2&(lm>B-.12);w2=w.astype(np.float32);B2=B.copy()
        for _ in range(2): B2=B2+nc(lm-B2,w2,5. if it<6 else 3.6)*(gf(w2,(5. if it<6 else 3.6)/.8)>.01)
        B=B2
    ix=edt(gf(d2.astype(np.float32),1.5)<.02,return_distances=False,return_indices=True);B=gf(B[tuple(ix)],1.);Bu=zoom(B,[q/p for q,p in zip(m.shape,B.shape)],order=1);R=np.maximum(m-46,1)/np.exp(Bu) # 1 = SC
    say('normalizat',np.quantile(R[dom][::50],[.05,.25,.5,.75,.95]).round(2));np.save(X+'cb3_R.npy',R.astype(np.float16));np.save(X+'cb3_dom.npy',dom)
if P=='W':
    R=np.load(X+'cb3_R.npy').astype(np.float32);dom=np.load(X+'cb3_dom.npy');bd=ed(dom);wm=(R<.8)&(R>.25)&(bd>.55);l,k=label(wm,gbs(3,2));z=np.bincount(l.ravel());z[0]=0;wm=(z>250)[l];del l
    say('SA cm3',wm.sum()*.008/1000,(z>250).sum());np.save(X+'cb_wm3.npy',wm)
    D,ix=edt(~wm,return_indices=True);np.save(X+'cb3_D.npy',(D*V).astype(np.float32));np.save(X+'cb3_ix.npy',ix.astype(np.int16));say('D')
if P=='C': # netezire coerenta in lungul foliilor
    from coer import tensor,coerent
    R=np.load(X+'cb3_R.npy').astype(np.float32);dom=np.load(X+'cb3_dom.npy');bd=ed(dom);A=np.clip(gf(R,.6),.45,1.15);m=(bd>.4)&(bd<14)&(R>.35)
    E,C=tensor(A,(bd>.8)&(bd<14)&(R>.35),1.6,10);say('coerenta',np.quantile(C[bd[2::4,2::4,2::4]>1][::7],[.1,.5,.9]).round(2));C=np.clip((C-.12)/.3,0,1)*.9
    A=coerent(A,m,E,C,5.,3);say('neted');np.save(X+'cb3_Rc.npy',np.where(R<.35,R,A).astype(np.float16));np.save(X+'cb3_E.npy',E);np.save(X+'cb3_C.npy',C)
if P=='W2': # foitele subtiri de SA prin contrast local + centrul (unde nu e SC in jur) din clasificarea veche
    R=np.load(X+'cb3_Rc.npy').astype(np.float32);dom=np.load(X+'cb3_dom.npy');b=tuple(slice(*q) for q in np.load(X+'cb3_b.npy'));w0=np.load(X+'cb_wm.npy')[b];bd=ed(dom)
    neg=R<.3;ap_=ed(~(neg&dom)|~dom) if 0 else ed(~(neg&(bd>.6)));r1=gf(R,.8);th=r1-gf(R,6.5) # .3 mm / 1.3 mm
    wm=((r1<.8)|((th<-.05)&(r1<.95)))&(R>.3)&(bd>.5)&(ap_>.45)
    w4=gf(w0.astype(np.float32)[::4,::4,::4],3.);cen=zoom(w4,[p/q for p,q in zip(wm.shape,w4.shape)],order=1)>.86;cen&=bd>5;wm|=cen;say('centru cm3',cen.sum()*.008/1000)
    l,k=label(wm,gbs(3,2));z=np.bincount(l.ravel());z[0]=0;wm=(z>200)[l];del l
    l,k=label(~wm);z=np.bincount(l.ravel());wm|=(z<4000)[l]&(l>0) ;del l
    say('SA cm3',wm.sum()*.008/1000,(z>250).sum());np.save(X+'cb_wm3.npy',wm)
    D,ix=edt(~wm,return_indices=True);np.save(X+'cb3_D.npy',(D*V).astype(np.float32));np.save(X+'cb3_ix.npy',ix.astype(np.int16));say('D')
if P=='S': # campul suprafetei: contur exterior neted ∩ folii rotunjite (distanta de la foitele de SA), plus fisurile adanci
    from scipy.ndimage import percentile_filter,map_coordinates
    R=np.load(X+'cb3_R.npy').astype(np.float32);dom=np.load(X+'cb3_dom.npy');D=np.load(X+'cb3_D.npy');wm=np.load(X+'cb_wm3.npy')
    # conturul real: tesutul (R>.42), cu golurile dintre folii inchise
    t_=dom&(gf(R,1.)>.45)|wm;e=ed(t_)>.9;l,k=label(e);z=np.bincount(l.ravel());z[0]=0;e=l==z.argmax();del l;t_=ed(~e)<=1.
    o_=np.load(X+'cb_org.npy')+np.load(X+'cb3_b.npy')[:,0];A2=np.load(X+'A200.npy');O=A2[:3,3]+.2*o_[::-1];zi=int((-46-O[2])/.2);xa,xb=int((-15-O[0])/.2),int((15-O[0])/.2);q=np.pad(t_[:zi+15,:,xa:xb],((3,0),(3,3),(0,0)));e=ed(q)>2.;q=ed(~e)<=2.2;q=q[3:,3:-3];t_[:zi,:,xa+8:xb-8]&=q[:zi,:,8:-8];l,k=label(t_);z=np.bincount(l.ravel());z[0]=0;t_=l==z.argmax();del l # resturi de dura si radacini langa linia mediana, jos
    c=ed(ed(~np.pad(t_,8))<=1.2)>1.2;c=c[8:-8,8:-8,8:-8];l,k=label(~c);z=np.bincount(l.ravel());c|=(z<60000)[l]&(l>0);del l
    say('contur cm3',c.sum()*.008/1000);sd=gf((ed(c)-ed(~c)).astype(np.float32),2.6)
    # grosimea locala pe creasta foliei: cuantila mica a lui D la suprafata, in jur
    Ds=gf(np.minimum(D,3.2),1.3);from coer import tangent,lic
    ms=(sd<2.8)&(sd>-1.);core=((sd<2.4)&(sd>-.5)).astype(np.float32);say('gata D')
    for si,n,am in((12,10,1.),(16,16,1.)):
        t,C1=tangent(Ds,sd,core,1.5,si);say('coerenta',np.quantile(C1[core[2::4,2::4,2::4]>0],[.1,.5,.9]).round(2));Ds=lic(Ds,t,np.clip((C1-.08)/.3,.0,1).astype(np.float32),ms,4,n,1.3)
    Cf=C1;say('lic')
    sh=(abs(sd)<.5);f=4;i=np.argwhere(sh[::2,::2,::2]);q=(i//4);g=np.array(sh.shape)//8+1;key=np.ravel_multi_index(q.T,g);d=Ds[::2,::2,::2][tuple(i.T)];o_=np.lexsort((d,key));key=key[o_];d=d[o_];u_,st,cn=np.unique(key,return_index=True,return_counts=True);v=np.full(g,np.nan,np.float32);ql=d[st+(cn*.3).astype(int)];ok=cn>12;v.ravel()[u_[ok]]=ql[ok]
    w=np.isfinite(v);v=np.nan_to_num(v);T_=gf(v,1.6)/np.maximum(gf(w.astype(np.float32),1.6),1e-3);ix=edt(gf(w.astype(np.float32),1.6)<.03,return_distances=False,return_indices=True);T_=T_[tuple(ix)];say('T',np.quantile(T_[w],[.1,.5,.9]).round(2))
    T_=map_coordinates(T_,np.stack(np.meshgrid(*[np.arange(n)/8 for n in [s_//4+1 for s_ in sh.shape]],indexing='ij'))*4,order=1,mode='nearest') if 0 else zoom(T_,[8*g[a]/g[a] for a in range(3)],order=1)[:sh.shape[0],:sh.shape[1],:sh.shape[2]]
    cf=zoom(np.clip((Cf-.1)/.35,.35,1),[p/q for p,q in zip(Ds.shape,Cf.shape)],order=1);gr=np.clip(Ds-T_,0,None)*cf;gr=1.5*np.tanh(gr*2.2/1.5) # adancimea santului
    np.save(X+'cb3_sd.npy',sd.astype(np.float16));np.save(X+'cb3_gr.npy',gr.astype(np.float16));say('gata')
if P=='M':
    sys.argv=['x'];from ex_mesh3 import taubin,lapl;from skimage.measure import marching_cubes;import fast_simplification as fs,scipy.sparse as sp;from scipy.sparse.csgraph import connected_components;from scipy.ndimage import map_coordinates as mc
    sd=np.load(X+'cb3_sd.npy').astype(np.float32);gr=np.load(X+'cb3_gr.npy').astype(np.float32);F=sd-gr*np.clip(1-(sd-1.2)/1.6,0,1)
    o=np.load(X+'cb_org.npy')+np.load(X+'cb3_b.npy')[:,0];A2=np.load(X+'A200.npy');O=A2[:3,3]+.2*o[::-1]
    F=np.pad(gf(F,.9),3,constant_values=-3);v,t,_,_=marching_cubes(F,0.);nc,cc=connected_components(sp.csr_matrix((np.ones(len(t)*2),(np.r_[t[:,0],t[:,1]],np.r_[t[:,1],t[:,2]])),(len(v),)*2),directed=False);z=np.bincount(cc);k=cc==z.argmax();ix=np.cumsum(k)-1;t=ix[t[k[t[:,0]]]];v=v[k];say('mc',len(t),'componente',nc,'manere',int(1-(len(v)-len(t)/2)/2))
    v=taubin(v,t,16);t=t.astype(np.int32)
    for ag in(5,7,8):
        if len(t)>460000: v,t=fs.simplify(v,t,target_count=440000,agg=ag)
    v=taubin(v,t,3);p=v[:,::-1]*.2+O-.6;fn=np.cross(p[t[:,1]]-p[t[:,0]],p[t[:,2]]-p[t[:,0]]);n=np.zeros_like(p)
    for k in range(3): np.add.at(n,t[:,k],fn)
    g=np.stack([mc(F,(v+e).T,order=1)-mc(F,(v-e).T,order=1) for e in np.eye(3)[::-1]],1);s_=-np.sign((g*n).sum());n*=s_
    if s_<0: t=t[:,::-1]
    A=lapl(len(p),t);n/=np.maximum(np.linalg.norm(n,axis=1,keepdims=True),1e-9);n=.5*n+.5*(A@n);n/=np.maximum(np.linalg.norm(n,axis=1,keepdims=True),1e-9)
    d=mc(np.pad(sd,3),v.T,order=1);say(len(p),len(t),'adancime',np.quantile(d,[.05,.5,.95]).round(2));np.savez(X+'cbl3.npz',v=p.astype(np.float32),f=t.astype(np.int32),n=n.astype(np.float32),d=np.maximum(d,0).astype(np.float32))
