# Forme refacute dupa a doua verificare: cornul temporal si cel occipital al ventriculului lateral drept, istmul cingular, corpul calos peste fornix, scoarta intrata in hipocamp, artere adanci. -> out/rep_zzzz_forme.pkl
# Folosire: python3 rep_zzzz_forme.py [ventri istm calos hipo artere pol ...]
import sys;sys.path.insert(0,'/home/user/w/scripts');DOAR=sys.argv[1:];sys.argv=['x']
from common import *
from citire import S,ia
from rep_n import umple,taubin,simp,marching_cubes
from scipy.ndimage import gaussian_filter as gf,label,map_coordinates,binary_fill_holes
from scipy.spatial import cKDTree as KD
import scipy.sparse as sp,edt as edt_,pickle,os
W='/home/user/w/';OUT=W+'out/rep_zzzz_forme.pkl';R=pickle.load(open(OUT,'rb')) if os.path.exists(OUT) else {}
un=lambda v:v/np.maximum(np.linalg.norm(v,axis=-1,keepdims=True),1e-9);da=lambda n:not DOAR or n in DOAR;ID={s['id']:s for s in S};E=lambda m,h:edt_.edt(np.ascontiguousarray(m),parallel=4)*h
U=np.load(W+'ex/u200.npy',mmap_mode='r');OU=np.array([-98.05,-134.05,-72.05]);SI={'s':'l','d':'r'}
def plasa_mni(i): P,f=ia(ID[i])[:2];return ap(Ti,np.asarray(P,float)),f
def cutie(a,b,h): a=np.array(a,float);return a,np.ceil((np.array(b)-a)/h).astype(int)+1
def scan(o,n,h): # semnalul pe grila (z,y,x)
    k=[np.arange(n[c])*h+o[c] for c in(2,1,0)];q=[(k[0]-OU[2])/.2,(k[1]-OU[1])/.2,(k[2]-OU[0])/.2];a=[int(max(0,x[0]-3)) for x in q];b=[int(x[-1]+4) for x in q];V=np.asarray(U[a[0]:b[0],a[1]:b[1],a[2]:b[2]]).astype(np.float32);return map_coordinates(V,np.meshgrid(*[x-y for x,y in zip(q,a)],indexing='ij'),order=1,mode='nearest')
def plasa(m,o,h,sg,tri,tau=5,th=None,prag=.05): # masca pe grila MNI -> plasa neteda in cadrul corpului
    m=np.pad(m,3);g=gf(m.astype(np.float32),sg) if m.dtype==bool else gf(m,sg);n_=int((m>.5).sum());th=th or float(np.clip(np.partition(g.ravel(),-n_)[-n_],.3,.5));v,t,_,_=marching_cubes(g,th);c=sp.csgraph.connected_components(sp.coo_matrix((np.ones(len(t)*2),(np.r_[t[:,0],t[:,1]],np.r_[t[:,1],t[:,2]])),(len(v),)*2),directed=False)[1];q=np.bincount(c);t=t[q[c[t[:,0]]]>prag*q.max()]
    v=taubin(v,t,tau);q,t=simp(v,t,tri);t=np.asarray(t,np.int64);gg=gf(g,1.);nn=un(-np.stack([map_coordinates(d,q.T,order=1) for d in np.gradient(gg)],1))[:,::-1];p=(q[:,::-1]-3)*h+o
    if (np.cross(p[t[:,1]]-p[t[:,0]],p[t[:,2]]-p[t[:,0]])*nn[t[:,0]]).sum()<0: t=t[:,::-1]
    v=ap(T,p);nn=un(ap(T,p+nn*.1)-v)
    if np.linalg.det(T[:3,:3])<0: t=t[:,::-1]
    u,i=np.unique(t,return_inverse=True);return dict(v=v[u].astype(np.float32),f=i.reshape(-1,3),n=nn[u].astype(np.float32),vol=float((m>.5).sum()*h**3),src='E')
if da('ventri'):
    h=.25;P,f=plasa_mni('ventriculus-lateralis-d');o,n=cutie(P.min(0)-[2,20,8],P.max(0)+[12,2,2],h);V=umple(P,f,o,n,h);M=V.copy();x=(o[0]+h*np.arange(n[0]))[None,None];y=(o[1]+h*np.arange(n[1]))[None,:,None];z=(o[2]+h*np.arange(n[2]))[:,None,None]
    # cornul temporal sub z = -12: lichidul si plexul din jurul hipocampului
    b=tuple(slice(max(0,int((p-o[c])/h)),int((q-o[c])/h)) for c,p,q in((2,-29.5,-9),(1,-34,1),(0,18,48)));ob=o+h*np.array([b[2].start,b[1].start,b[0].start]);nb=[b[2].stop-b[2].start,b[1].stop-b[1].start,b[0].stop-b[0].start];g=scan(ob,nb,h);H=np.zeros(g.shape,bool);X,Y,Z_=x[...,b[2]],y[:,b[1]],z[b[0]]
    for i in ID:
        if i.endswith('-d') and not ID[i].get('ln') and i.startswith(('cornu-ammonis','subiculum','gyrus-dentatus')): H|=umple(*plasa_mni(i),ob,nb,h)
    HL=np.load(os.environ.get('HARTA','/tmp/tr/L3.npy'),mmap_mode='r');gh=[k+1 for k,q in enumerate(S) if q['g']=='hp' and q['s']=='d'];ii=[np.round((c-c0)*2).astype(int) for c,c0 in((Z_[:,0,0],-69),(Y[0,:,0],-107.5),(X[0,0],-72))];H&=E(~np.isin(HL[np.ix_(*ii)],gh),h)<.8 # plasele deschise lasa dungi la umplere
    H=binary_fill_holes(E(E(~H,h)<=.6,h)>.6);dH=E(~H,h);dV=E(~V[b],h);zona=~H&(dH<5)&(X>np.where(Z_>-17,24.6,np.where(Z_>-21,23.5,25)))&(Y<-4)&(dV<9);D=(gf(g,.5)<92)&zona&(dH<4.6);l,c=label(D,np.ones((3,3,3)));s=np.bincount(l.ravel());s[0]=0;print('lichid',np.sort(s)[::-1][:6]*h**3)
    D=(s>20/h**3)[l];D|=V[b]&(Z_>-17.5)&zona;C=E(E(~D,h)<=1.1,h)>1.1;D|=C&zona
    D|=(gf(g,.4)<92)&H&(E(H,h)<.7)&(E(~D,h)<.6)&(Y<-5) # marginea hipocampului urca putin peste fanta
    # fanta ingusta care inconjura hipocampul: pe fiecare plan z, intre capatul medial si cel lateral al lichidului
    te=np.degrees(np.arctan2(Y+17.5,X-31.));te=np.broadcast_to(te,D.shape);zz=Z_[:,0,0];lim_=np.full((len(zz),2),np.nan)
    for k in range(len(zz)):
        q=D[k]&(dH[k]<2.);
        if -22.6<zz[k]<-12 and q.sum()>25: lim_[k]=np.percentile(te[k][q],[1.5,98.5])
    ok=np.isfinite(lim_[:,0]);lm=np.stack([gf(np.interp(zz,zz[ok],lim_[ok,c]),1.5/h/2) for c in(0,1)],1);fo=(dH<.75)&~H&(te>lm[:,0][:,None,None])&(te<lm[:,1][:,None,None])&(Z_>-22.4)&(Z_<-12.2)&(Y>-27)&(X>np.where(Z_>-16,24.6,23));D|=fo
    t=np.clip((Z_+14.5)/3,0,1);N=np.where(t>=1,V[b],np.where(t<=0,D,D|V[b]));D|=fo;M[b]=N|(fo&(Z_<-12.2))
    # cornul occipital: lumenul pana la y = -70, apoi peretii lipiti (banda luminoasa) pana la y = -76
    b=tuple(slice(max(0,int((p-o[c])/h)),int((q-o[c])/h)) for c,p,q in((2,-3,17),(1,-79,-50),(0,18,40)));ob=o+h*np.array([b[2].start,b[1].start,b[0].start]);nb=[b[2].stop-b[2].start,b[1].stop-b[1].start,b[0].stop-b[0].start];g=gf(scan(ob,nb,h),.4);X,Y,Z_=x[...,b[2]],y[:,b[1]],z[b[0]];D=(g<88)|V[b];D&=(Y>-70.5)&(X<34.5);l,c=label(D,np.ones((3,3,3)));s=np.bincount(l.ravel());s[0]=0;D=l==s.argmax()
    yy=[-62,-66,-70,-74,-77];xs=np.interp(-Y,-np.array(yy),[30.7,29.4,28.2,26.8,25.6]);pan=np.interp(-Y,-np.array(yy),[.25,.27,.28,.27,.28]);zs=np.interp(-Y,-np.array(yy),[7,7,7.7,8.2,8.6]);zh=np.interp(-Y,-np.array(yy),[3.2,3,2.9,2.6,.6]);gr=np.interp(-Y,-np.array(yy),[.0,.35,.5,.45,.2])
    foa=(np.abs(X-(xs-pan*(Z_-zs)))<gr*np.sqrt(np.clip(1-((Z_-zs)/zh)**2,0,1)))&(Y>-77)&(Y<-62);M[b]|=D|foa
    l,c=label(M,np.ones((3,3,3)));s=np.bincount(l.ravel());s[0]=0;print('bucati',np.sort(s)[::-1][:5]*h**3);M=l==s.argmax();q=plasa(M,o,h,.7,44000);print('ventricul drept',round(V.sum()*h**3),'->',round(q['vol']),len(q['v']));q['fid']='S';R[('Ventriculus lateralis','r')]=q
if da('calos'): # partile mediane ale corpului calos: fara comisura fornixului si sept dedesubt, fara lichid, vase si indusium deasupra
    h=.25;BY=[-31,-27,-24,-20,-15,-11,-7,-3,0,3,5,9,12.3,15,17,20,22];BZ=[16.4,17.8,18.6,19.4,19.9,20.5,21.3,21.6,21.5,21.1,20.6,18.6,16.3,14.9,13.4,10.8,9.];MZ=lambda y:np.interp(y,[-27,-20,-12,-6,0,5,9,13,17,21],[21.6,22.4,24.3,25.7,25.7,24.6,22.8,20.6,17.6,14.])
    for i in('corpus-callosum-splenium','corpus-callosum-truncus-pars-posterior','corpus-callosum-truncus-pars-media','corpus-callosum-truncus-pars-anterior'):
        P,f=plasa_mni(i);o,n=cutie(P.min(0)-2,P.max(0)+2,h);V=umple(P,f,o,n,h);g=gf(scan(o,n,h),1);y=o[1]+h*np.arange(n[1]);z=o[2]+h*np.arange(n[2])
        if 'truncus' in i:
            g2=gf(g,(0,1.5,1.));zc=MZ(y);up=np.zeros((n[1],n[0]))
            for a in range(n[1]):
                k0=int((zc[a]-o[2])/h);q=g2[k0:,a];m=(q>150)|(q<97);up[a]=np.where(m.any(0),m.argmax(0),m.shape[0])*h+zc[a]
            from scipy.ndimage import median_filter
            up=gf(median_filter(up,(9,5),mode='nearest'),(2.5,2),mode='nearest');x=o[0]+h*np.arange(n[0]);jos=np.interp(y,BY,BZ);D=V&(z[:,None,None]<=up[None])&(z[:,None,None]>=jos[None,:,None]);print('   grosime',[(int(b),round(float(np.interp(b,y,up[:,n[0]//2])-np.interp(b,BY,BZ)),1)) for b in range(int(P[:,1].min())+1,int(P[:,1].max()),4)])
        else: x=o[0]+h*np.arange(n[0]);V|=(E(~V,h)<3.)&((x>-1.8)&(x<2.6))[None,None]&(z<14)[:,None,None]&(gf(g,1.5)<136)&(gf(g,1.5)>105);D=V&(g>95)&(g<152);D=E(~(E(D,h)>.5),h)<=.5;D&=V;y_=(o[1]+h*np.arange(n[1]))[None,:,None];pr=D.any(2);pr=E(~(E(pr,h)>2.4),h)<=2.4;D&=pr[...,None];D=binary_fill_holes(E(E(~D,h)<=.8,h)>.8)&V
        l,c=label(D);s_=np.bincount(l.ravel());s_[0]=0;D=l==s_.argmax();q=plasa(D,o,h,.9,max(2500,int(len(f)*.9)));q['fid']=ID[i].get('fid','S');q['src']=ID[i].get('src','E');print(i,round(V.sum()*h**3),'->',round(q['vol']),len(q['v']));R[(ID[i]['la'].replace(')',''),{'m':'m','':'m','v':'v'}.get(ID[i]['s'],ID[i]['s']))]=q
pickle.dump(R,open(OUT,'wb'))
