# Forme din contururile trasate pe scanare (contururi.py): camp de distanta pe fiecare felie, interpolat intre felii (y), netezit cu volumul pastrat -> out/tras.pkl {id: {v (mm MNI), f}}
import sys,pickle,re;sys.path.insert(0,'/home/user/w/scripts');A_=sys.argv[1:];sys.argv=['x','nimic']
import numpy as np
from PIL import Image,ImageDraw
from scipy.ndimage import gaussian_filter as gf
from scipy.interpolate import PchipInterpolator
from skimage.measure import marching_cubes
import edt as edt_
from contururi import C,M,T,B,RAZA
from scipy.spatial import cKDTree as KD
h=.2
def camp(p,o,n,sub=4): # distanta cu semn (mm, + inauntru) pe grila (x,z)
    im=Image.new('1',(n[0]*sub,n[1]*sub));ImageDraw.Draw(im).polygon([tuple(q) for q in ((p-o)/h*sub).tolist()],fill=1);m=np.asarray(im).reshape(n[1],sub,n[0],sub).mean((1,3))>.5
    return (edt_.edt(np.ascontiguousarray(m))-edt_.edt(np.ascontiguousarray(~m)))*h
def campuri(L,o,n): return np.max([camp(p,o,n) for p in L],0) if len(L)==1 else camp_u(L,o,n)
def camp_u(L,o,n,sub=4): # mai multe bucle pe aceeasi felie
    im=Image.new('1',(n[0]*sub,n[1]*sub));d=ImageDraw.Draw(im);[d.polygon([tuple(q) for q in ((p-o)/h*sub).tolist()],fill=1) for p in L];m=np.asarray(im).reshape(n[1],sub,n[0],sub).mean((1,3))>.5
    return (edt_.edt(np.ascontiguousarray(m))-edt_.edt(np.ascontiguousarray(~m)))*h
def curba(p,k=6): # colturile poligonului devin o curba inchisa neteda (Catmull-Rom centripeta)
    n=len(p);r=[]
    for i in range(n):
        a,b,c,d=p[i-1],p[i],p[(i+1)%n],p[(i+2)%n]
        for t in np.arange(k)/k: r.append(.5*(2*b+(c-a)*t+(2*a-5*b+4*c-d)*t*t+(3*b-a-3*c+d)*t**3))
    return np.array(r)
def forma(cs,s=.45,cap=None): # cs: {y: [[a,z],...]}
    Y=sorted(cs);P=[[curba(np.array(b,float)) for b in cs[y]] for y in Y];al=np.concatenate([b for p in P for b in p]);lo=al.min(0)-3;n=np.ceil((al.max(0)+3-lo)/h).astype(int);D=np.stack([campuri(p,lo,n) for p in P])
    # capetele: ultima felie se inchide rotund, la jumatate din grosimea ei
    e=[min(D[i].max()*.9,1.4) if cap is None else cap for i in(0,-1)];Y2=[Y[0]-2*e[0]]+list(Y)+[Y[-1]+2*e[1]];D2=np.concatenate([[D[0]-2*D[0].max()],D,[D[-1]-2*D[-1].max()]])
    y=np.arange(Y2[0]-1,Y2[-1]+1,h);F=PchipInterpolator(Y2,D2,axis=0)(np.clip(y,Y2[0],Y2[-1]));v0=(F>0).sum();F=gf(F,s/h);F-=np.partition(F.ravel(),-v0)[-v0]
    v,f,_,_=marching_cubes(F,0.);v=np.c_[v[:,2]*h+lo[0]+h/2,v[:,0]*h+y[0],v[:,1]*h+lo[1]+h/2];return v,f[:,::-1],v0*h**3
def banda(cs,s=.35,cap=1.,X=None): # cs: {y: (n puncte sus, n jos)}; punctele se interpoleaza intre felii, deci banda isi pastreaza grosimea cand se muta
    Y=sorted(cs);P=np.stack([cs[y] for y in Y]);K=P.shape[1]//2;lo=np.r_[P[...,0].min(),Y[0],P[...,1].min()]-4;hi=np.r_[P[...,0].max(),Y[-1],P[...,1].max()]+4
    if X is not None: lo=np.minimum(lo,X[0].min(0)-4);hi=np.maximum(hi,X[0].max(0)+4)
    n=np.ceil((hi-lo)/h).astype(int);ys=lo[1]+np.arange(n[1])*h;Q=PchipInterpolator(Y,P,axis=0)(np.clip(ys,Y[0],Y[-1]));m=np.zeros((n[1],n[2],n[0]),bool);sub=4
    for j,y in enumerate(ys):
        e=max(Y[0]-y,y-Y[-1])
        if e>=cap: continue
        a,b=Q[j,:K],Q[j,K:];g=(1-max(e/cap,0)**2)**.5;c=(a+b)/2;p=np.concatenate([c+(a-c)*g,(c+(b-c)*g)[::-1]]);p=curba(p,8);im=Image.new('1',(n[0]*sub,n[2]*sub));ImageDraw.Draw(im).polygon([tuple(q) for q in ((p-lo[[0,2]])/h*sub).tolist()],fill=1);m[j]=np.asarray(im).reshape(n[2],sub,n[0],sub).mean((1,3))>.5
    m=m.transpose(2,0,1)
    if X is not None: m|=X[1](lo,n)
    m=np.ascontiguousarray(m);F=(edt_.edt(m)-edt_.edt(np.ascontiguousarray(~m)))*h;F=np.clip(F,-3,3);v0=m.sum();F=gf(F,s/h);F-=np.partition(F.ravel(),-v0)[-v0];v,f,_,_=marching_cubes(F,0.);return v*h+lo,f,v0*h**3
def cordon(q,raza=None,s=.25): # q: [[x,y,z,(r orizontal, r vertical)],...]
    q=np.array(q,float);t=np.r_[0,np.cumsum(np.linalg.norm(np.diff(q[:,:3],axis=0),axis=1))];q=PchipInterpolator(t,q)(np.arange(0,t[-1],.1));p=np.stack([gf(a,4,mode='nearest') for a in q[:,:3].T],1);R_=q[:,3:5] if q.shape[1]>4 else np.full((len(q),2),raza)
    tg=np.gradient(p,axis=0);tg/=np.linalg.norm(tg,axis=1)[:,None];b=np.cross(tg,[0,0,1.]);b/=np.linalg.norm(b,axis=1)[:,None]+1e-9;w=np.cross(tg,b);o=p.min(0)-4;n=np.ceil((p.max(0)+4-o)/h).astype(int);X=np.stack(np.meshgrid(*[np.arange(k) for k in n],indexing='ij'),-1).reshape(-1,3)*h+o
    d,i=KD(p).query(X,distance_upper_bound=R_.max()+1.5);k=np.isfinite(d);F=np.full(len(X),-1.5);j=i[k];e=X[k]-p[j];u=np.sqrt((np.einsum('ij,ij->i',e,b[j])/R_[j,0])**2+(np.einsum('ij,ij->i',e,w[j])/R_[j,1])**2+(np.einsum('ij,ij->i',e,tg[j])/R_[j].min(1))**2);F[k]=np.maximum((1-u)*R_[j].min(1),-1.5)
    F=F.reshape(n);v0=(F>0).sum();F=gf(F,s/h);F-=np.partition(F.ravel(),-v0)[-v0];v,f,_,_=marching_cubes(F,0.);return v*h+o,f,v0*h**3
def plus(v,f): t=v[f];return f if np.einsum('ij,ij->i',t[:,0]-v[0],np.cross(t[:,1]-v[0],t[:,2]-v[0])).sum()>0 else f[:,::-1]
nr=lambda p:[[float(a) for a in t.split(',')] for t in p.split()]
if __name__=='__main__':
    R={}
    for nume,q in M.items(): v,f,vol=forma({y:[nr(b) for b in p.split('|')] for y,p in q.items()},.3 if nume!='glandula-pinealis' else .4);R[nume]=dict(v=v,f=plus(v,f),vol=vol);print(nume,round(vol))
    for nume,q in T.items():
        for sd,p in q:
            p=np.array(nr(p));p[:,0]*=-1 if sd=='s' else 1;v,f,vol=cordon(p,RAZA.get(nume));k=nume+('' if sd=='m' else '-'+sd);R[k]=dict(v=v,f=plus(v,f),vol=vol);print(k,round(vol))
    from neted import umple
    def ban(cs,sg=1): r={};[r.update({float(y):np.array([[a*sg,b] for t in p.split('|') for a,b in nr(t)])}) for y,p in cs.items()];return r
    for nume,q in B.items():
        if nume=='fornix': # corpul si cei doi stalpi, o singura piesa
            c=R[nume];U=lambda lo,n:umple(c['v'],c['f'],lo,n,h).transpose(2,1,0);v,f,_=banda(ban(q['s'],-1),X=(c['v'],U));e=dict(v=v,f=plus(v,f));v,f,vol=banda(ban(q['d']),X=(e['v'],lambda lo,n:umple(e['v'],e['f'],lo,n,h).transpose(2,1,0)));R[nume]=dict(v=v,f=plus(v,f),vol=vol);print(nume,round(vol));continue
        for sd in 'sd': v,f,vol=banda(ban(q[sd],-1 if sd=='s' else 1));R[nume+'-'+sd]=dict(v=v,f=plus(v,f),vol=vol);print(nume,sd,round(vol))
    for nume,q in C.items():
        for sd,cs in q.items():
            cs={float(y):[nr(p)] for y,p in cs.items()};v,f,vol=forma(cs)
            if sd=='s': v[:,0]*=-1;f=f[:,::-1]
            R[nume+'-'+sd]=dict(v=v,f=plus(v,f),vol=vol);print(nume,sd,'mm3',round(vol),'fete',len(f))
    pickle.dump(R,open('/home/user/w/out/tras.pkl','wb'))
