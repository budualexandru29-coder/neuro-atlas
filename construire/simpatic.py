# Trunchiul simpatic: partea toracala din sursa era de doua ori mai subtire decat restul, iar la trecerea prin diafragma linia facea un carlig spre spate (17 mm in 12 mm inaltime).
# Refac tubul de la C7-T1 pana la L1 cu aceeasi grosime; pe portiunea toracala linia ramane cea din sursa, iar intre ganglionul T11 si L1 este o curba neteda, la cel putin 1 mm de os.  -> out/rep_zzzzz_simpatic.pkl
import sys,os,re;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x'];os.environ['ATLAS']='/home/user/w/ex/atlas7/'
from common import *
from citire import S,ia
import trimesh,pickle
from scipy.spatial import cKDTree as KD
from scipy.interpolate import PchipInterpolator as PC
from scipy.ndimage import gaussian_filter1d as g1
A_=np.asarray;un=lambda v:v/(np.linalg.norm(v,axis=-1,keepdims=True)+1e-9);exec('def tub('+open(W+'scripts/nervi2.py').read().split('def tub(')[1].split('def bila(')[0])
ID={s['id']:s for s in S};B=[]
for q in S:
    if re.match('vertebra|discus|costa',q['id']): cs_=q['id'][0]=='c';P,F=ia(q)[:2];m=trimesh.Trimesh(A_(P,float),A_(F));q_=trimesh.sample.sample_surface(m,int(m.area*6),seed=1);k_=(abs(q_[0][:,0])<45)&(q_[0][:,1]>1110)&(q_[0][:,1]<1480);B.append(np.c_[q_[0],m.face_normals[q_[1]],np.full(len(q_[0]),cs_)][k_])
B=np.vstack(B);BN=B[:,3:6];CO=B[B[:,6]>0][:,:3];B=B[:,:3];T_=KD(B);R={};AX={}
def impinge(L,r,fix=0,n=80): # centrele raman la cel putin r de suprafata oaselor si a discurilor, in afara lor; netezit intre pasi
    L=L.copy();N=len(L)-fix;Z=np.full(len(L),-1e3) # trunchiul trece prin fata capetelor de coasta, nu prin santul dintre coasta si disc
    for i in range(N):
        q=CO[(abs(CO[:,1]-L[i,1])<1.5)&(abs(CO[:,0]-L[i,0])<4)&(abs(CO[:,2]-L[i,2])<20)]
        if len(q): Z[i]=np.percentile(q[:,2],99)-.2
    k=Z>-999;i_=np.arange(len(L));rid=np.interp(i_,i_[k],np.maximum(Z[k]-L[k,2],0));w=np.clip((N-i_)/12,0,1);L[:,2]+=g1(np.maximum(rid,0),3.,mode='nearest')*w # intre coaste trece lin de la una la alta
    for i in range(n):
        d,j=T_.query(L);u=L-B[j];se=(u*BN[j]).sum(1);h=np.where(se<0,-d,d);k=(h<r)&(np.arange(len(L))<N);L[k]+=BN[j[k]]*np.minimum(r-h[k],.4)[:,None]*[1,0,1]
        L[:,2]=np.maximum(L[:,2],Z)
        if i<n-12: M=g1(L,1.6,axis=0,mode='nearest');L[1:N]=(L[1:N]+M[1:N])/2
    d,j=T_.query(L);return L,np.where(((L-B[j])*BN[j]).sum(1)<0,-d,d)

for c in 'sd':
    s=ID['truncus-sympathicus-'+c];sg=1 if c=='s' else -1;P,F=ia(s)[:2];m=trimesh.Trimesh(A_(P,float),A_(F),process=True);K=sorted(m.split(only_watertight=False),key=lambda k:-k.vertices[:,1].mean());cv,to,ab=K
    def linia(k,ys): # centrul sectiunii la fiecare inaltime
        r=[]
        for y in ys: q=k.section([0,1,0],[0,y,0]);p=np.vstack([q.vertices[e.points] for e in q.entities]);r.append(((p.min(0)+p.max(0))/2))
        return A_(r)
    a=np.vstack([linia(to,np.arange(to.bounds[1][1]-.6,1183,-2.5)),linia(ab,[1180,1177])]);jos=linia(ab,[1136,1134.2,1132.8]);y=np.r_[a[:,1],jos[:,1]];o=np.argsort(y);x=PC(y[o],np.r_[a[:,0],jos[:,0]][o]);z=PC(y[o],np.r_[a[:,2],jos[:,2]][o])
    ym=np.arange(1174.5,1137,-2.);mij=np.c_[x(ym),ym,z(ym)];L=np.vstack([a,mij,jos]);y=L[::-1,1];yy=np.arange(L[0,1],L[-1,1],-1.2);L=np.c_[PC(y,L[::-1,0])(yy),yy,PC(y,L[::-1,2])(yy)];L=np.vstack([L,jos[-1:]])
    L0=L.copy();AX[c]=None;L,h=impinge(L,.8,fix=3);print(s['id'],'distanta minima pana la os',h.round(2).min(),'la y',L[h.argmin()].round(1),'mutat cel mult',np.linalg.norm(L-L0,axis=1).max().round(1))
    AX[c]=L
    print('linia (y,x,z):',[tuple(q) for q in L[::6].round(0).astype(int)[:,[1,0,2]].tolist()])
    print([(round(float(L[i,1])),round(float(h[i]),1),round(float(np.linalg.norm(L[i]-L0[i])),1)) for i in range(len(L)) if h[i]<.55])
    v,f,_=tub(L,.6,.6,k=10,pas=1.2);fk=ab.faces[(ab.vertices[ab.faces][:,:,1]<=1134).all(1)];u_,iv=np.unique(fk,return_inverse=True);kb=trimesh.Trimesh(ab.vertices[u_],iv.reshape(-1,3),process=False);V=[cv.vertices,v,kb.vertices];f_=[cv.faces,f,kb.faces];n=np.cumsum([0]+[len(q) for q in V]);P2=np.vstack(V);F2=np.vstack([q+n[i] for i,q in enumerate(f_)])
    N=np.zeros_like(P2);cr=np.cross(P2[F2[:,1]]-P2[F2[:,0]],P2[F2[:,2]]-P2[F2[:,0]]);[np.add.at(N,F2[:,k],cr) for k in range(3)];N/=np.linalg.norm(N,axis=1,keepdims=True)+1e-9
    # cotele de sus/jos: tubul nou are normalele spre exterior ca restul
    R[s['la'].replace(')',''),{'s':'l','d':'r'}[c]]=dict(v=P2.astype(np.float32),f=F2.astype(np.int32),n=N.astype(np.float32));print(len(P),'->',len(P2),'volum',m.volume.round(0),trimesh.Trimesh(v,f).volume.round(0))
    # ganglionii toracali erau bile de 1,8 mm: devin fusuri de 5,5 mm, ca vecinii lor, asezate pe trunchi
    s=ID['ganglia-trunci-sympathici-'+c];P,F=ia(s)[:2];m=trimesh.Trimesh(A_(P,float),A_(F),process=True);V=[];f_=[];n=0;TL=KD(L)
    for k in m.split(only_watertight=False):
        v=k.vertices.copy();o=(v.min(0)+v.max(0))/2
        if np.ptp(v,0).max()<2.5:
            q=L[TL.query(o)[1]].copy();q[1]=o[1];j=np.argsort(abs(L[:,1]-o[1]))[:2];q=L[j].mean(0) if len(j)==2 else q;w=abs(L[j,1]-o[1])[::-1];q=(L[j]*w[:,None]).sum(0)/max(w.sum(),1e-6)
            t=L[max(j.min()-1,0)]-L[min(j.max()+1,len(L)-1)];t/=np.linalg.norm(t);r=v-o;ax=r@t;v=q+(r-ax[:,None]*t)*1.35+ax[:,None]*t*3.05
        V.append(v);f_.append(k.faces+n);n+=len(v)
    P2=np.vstack(V);F2=np.vstack(f_);N=np.zeros_like(P2);cr=np.cross(P2[F2[:,1]]-P2[F2[:,0]],P2[F2[:,2]]-P2[F2[:,0]]);[np.add.at(N,F2[:,k],cr) for k in range(3)]
    R[s['la'].replace(')',''),{'s':'l','d':'r'}[c]]=dict(v=P2.astype(np.float32),f=F2.astype(np.int32),n=un(N).astype(np.float32))
# ramurile care atingeau trunchiul vechi, mai gros, se prelungesc pana la cel nou
def des(m): return np.vstack([m.vertices,trimesh.sample.sample_surface(m,int(max(2000,m.area*20)),seed=1)[0]])
for c in 'sd':
    s=ID['nervi-sympathici-'+c];P,F=ia(s)[:2];m=trimesh.Trimesh(A_(P,float),A_(F),process=True);V=[];f_=[];n=0
    def tr(nou):
        o=[]
        for i in ('truncus-sympathicus-','ganglia-trunci-sympathici-'):
            q=ID[i+c]
            if nou: r=R[q['la'].replace(')',''),{'s':'l','d':'r'}[c]];o.append(des(trimesh.Trimesh(r['v'],r['f'],process=False)))
            else: r=ia(q);o.append(des(trimesh.Trimesh(A_(r[0],float),A_(r[1]),process=False)))
        return np.vstack(o)
    V0,V1=tr(0),tr(1);T0,T1=KD(V0),KD(V1)
    KS=m.split(only_watertight=False);SC=[] # capatul dinspre nervul spinal al ramurilor scurte
    for k in KS:
        v=k.vertices;q_=T0.query(v)[0];l=np.linalg.norm(v-v[q_.argmin()],axis=1)
        if q_.min()<.6 and l.max()<15 and 1140<v[:,1].mean()<1300: SC.append(v[l>l.max()-.7].mean(0))
    for k in KS:
        v=k.vertices.copy();a0=T0.query(v)[0].min();d,j=T1.query(v);i=d.argmin()
        ff=k.faces;db,jb=T_.query(v);ad=np.where(((v-B[jb])*BN[jb]).sum(1)<0,db,0).max() if 1140<v[:,1].mean()<1420 else 0
        if ad>.6 and a0<.6: print('trece prin os',v.mean(0).round(0),ad.round(1))
        if a0<.6 and .13<d[i]<1 and ad<=.6:
            u=V1[j[i]]-v[i];g=np.linalg.norm(u);w=np.clip(1-np.linalg.norm(v-v[i],axis=1)/max(3,g*6),0,1);w=w*w*(3-2*w);v+=u*(1+.25/g)*w[:,None];print('ramura',v.mean(0).round(0),'gol',g.round(2),'->',T1.query(v)[0].min().round(2))
        elif a0<.6 and (d[i]>=1 or ad>.6): # trunchiul s-a mutat in fata capetelor de coasta: ramura e trasa din nou, de la nervul spinal, pe langa corpul vertebral
            e1=v[T0.query(v)[0].argmin()];l=np.linalg.norm(v-e1,axis=1);e2=v[l>l.max()-.7].mean(0);ra=np.clip(np.sqrt(abs(k.volume)/np.pi/l.max()),.25,.5);t=np.array(AX[c][np.linalg.norm(AX[c]-e1,axis=1).argmin()]);
            if l.max()>20: # fibrele pentru spate merg prin nervul spinal, nu direct din trunchi
                q_=[z_ for z_ in SC if np.linalg.norm(z_-e1)<15]
                if q_: t=min(q_,key=lambda z_:np.linalg.norm(z_-e1))
            m_=max(8,int(np.linalg.norm(t-e2)/.8));q=e2+(t-e2)*np.linspace(0,1,m_)[:,None]
            # curba simpla (Bezier) care ocoleste oasele cu cel mai mic ocol; capatul liber dinspre spate se poate da si el in lateral
            uu=np.linspace(0,1,m_)[:,None];best=None;sg=np.sign(e1[0]);lung=l.max()>20;Cc=[];E_=[]
            for ex in ((0,2,4,6,8) if lung else (0,)):
                for ey in ((0,-3,3) if lung else (0,)):
                    for lx in (-3,0,3,6,9,12,16):
                        for ly in (-9,-6,-3,0,3,6,9):
                            for lz in (-9,-6,-3,0,3,6,9): E_.append((sg*ex,ey,0));Cc.append((sg*lx,ly,lz))
            E_=A_(E_,float);Cc=A_(Cc,float);A0=e2+E_;C0=(A0+t)/2+Cc;W_=(1-uu)[None]**2*A0[:,None]+2*(uu*(1-uu))[None]*(2*C0-(A0+t)/2)[:,None]+(uu**2)[None]*t
            dd,jj=T_.query(W_.reshape(-1,3));h=np.where(((W_.reshape(-1,3)-B[jj])*BN[jj]).sum(1)<0,-dd,dd).reshape(len(W_),m_);co=np.maximum(ra+.15-h[:,1:-1],0).sum(1)+.04*np.linalg.norm(Cc,axis=1)+.06*np.linalg.norm(E_,axis=1);q=W_[co.argmin()].copy()
            dd,jj=T_.query(q);h=np.where(((q-B[jj])*BN[jj]).sum(1)<0,-dd,dd);v,ff,_=tub(q,ra,ra,k=10,pas=.8);v=A_(v,float);print('ramura noua',e2.round(0),'->',t.round(0),'raza',ra.round(2),'lungime',np.linalg.norm(np.diff(q,axis=0),axis=1).sum().round(1),'in loc de',l.max().round(1),'ocol',Cc[co.argmin()],E_[co.argmin()],'pana la os',h[2:-1].min().round(2))
        V.append(v);f_.append(ff+n);n+=len(v)
    P2=np.vstack(V);F2=np.vstack(f_);N=np.zeros_like(P2);cr=np.cross(P2[F2[:,1]]-P2[F2[:,0]],P2[F2[:,2]]-P2[F2[:,0]]);[np.add.at(N,F2[:,k],cr) for k in range(3)]
    R[s['la'].replace(')',''),{'s':'l','d':'r'}[c]]=dict(v=P2.astype(np.float32),f=F2.astype(np.int32),n=un(N).astype(np.float32))
pickle.dump(R,open(W+'out/rep_zzzzz_simpatic.pkl','wb'));print(list(R))
