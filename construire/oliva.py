# Nucleul olivar inferior (cu nucleul accesor medial), retrasat pe scanarea la 0,2 mm: forma veche era taiata de un elipsoid si ii lipseau varful si capetele mediale ale lamei plisate.
# Zona nucleului este conturata cu mana pe 11 planuri (coordonate ale scanarii); in ea, lama cenusie este tot ce e mai luminos decat vecinatatea. -> out/rep_zzzzzz_z_oliva.pkl      python3 oliva.py [imagine.png z...]
import sys;AR=sys.argv[1:];sys.argv=['x','proba'];sys.path.insert(0,'/home/user/w/scripts')
from common import *;X=W+'ex/';from scipy.ndimage import gaussian_filter as gf,distance_transform_edt as edt,label,map_coordinates as mc;from skimage.draw import polygon;from skimage.measure import marching_cubes
OX=np.array([-98.05,-134.05,-72.05]);H=.2;lo=np.array([-12.,-46,-66]);i0=np.round((lo-OX)/H).astype(int);n=np.array([120,100,115]);o=OX+i0*H
u=np.load(X+'u200.npy',mmap_mode='r');U=u[tuple(slice(a,a+b) for a,b in zip(i0[::-1],n[::-1]))].astype(np.float32)
P={'l':{-46.:[(-5.3,-35.5),(-4.6,-34.2),(-3,-34.2),(-2.4,-35.5),(-3,-37.2),(-4.2,-37.3),(-5,-36.5)],
-47.:[(-7.4,-36.9),(-7.4,-35.6),(-5.6,-34.6),(-4.6,-33.7),(-3,-33.5),(-2.1,-34.3),(-2.2,-35.6),(-2.8,-37.5),(-3.3,-38.5),(-4.7,-38.5),(-6,-37.5)],
-48.5:[(-8.8,-38),(-8.6,-36.2),(-7.2,-34.8),(-5.4,-33.7),(-3,-33.5),(-1.9,-34.6),(-1.8,-36.5),(-2.6,-38),(-2.8,-39.1),(-4,-39.2),(-6.2,-39.4),(-7.8,-39)],
-50.:[(-8.9,-39.2),(-8.7,-37),(-7.6,-35.6),(-5.5,-34.6),(-3.2,-34.5),(-1.9,-34.9),(-1.9,-36.3),(-3,-37),(-2.6,-38.8),(-3.2,-40),(-5,-40),(-7.5,-39.7)],
-52.:[(-8.9,-40),(-8.9,-37.2),(-7.8,-35.8),(-5.5,-35.3),(-3.9,-35.2),(-2.3,-35.6),(-2.2,-37.2),(-3.4,-37.8),(-3.2,-40),(-3.6,-41),(-5,-41),(-6.2,-40.3),(-7.6,-41)],
-54.:[(-9,-40.5),(-9,-37.5),(-8.2,-36),(-6.4,-35.9),(-4.8,-36.2),(-3.4,-36.6),(-2,-38.4),(-2,-39.6),(-3.3,-39.6),(-3.3,-41.4),(-4.5,-41.6),(-7.5,-41.5)],
-56.:[(-9,-40.5),(-9,-38),(-8,-36.9),(-5.5,-36.9),(-3.4,-37.1),(-2.2,-38.3),(-2.2,-39.5),(-3.2,-39.4),(-3.4,-41.9),(-4.4,-42),(-8,-41.7)],
-58.:[(-9,-41.2),(-9,-39),(-7.9,-37.8),(-5.5,-37.6),(-3.9,-37.9),(-3.5,-39),(-3.6,-42),(-4.8,-42),(-7.5,-41.6)],
-60.:[(-8.9,-41),(-8.7,-39.2),(-7,-38.6),(-5.2,-39),(-4,-39.8),(-4,-41.1),(-5.2,-41.2),(-7,-41)],
-61.5:[(-7.5,-40.8),(-7,-39.4),(-5.2,-39.4),(-4.7,-40.4),(-5.6,-41),(-7,-41.1)]},
'r':{-46.:[(2.5,-35),(3,-34.1),(4,-34),(4.5,-34.9),(4,-35.9),(3,-35.9)],
-47.:[(1.8,-34.2),(2.2,-33.3),(4.3,-32.9),(5.6,-34),(5.7,-35.6),(4.9,-37.3),(3.8,-37.8),(2.9,-37.2),(2.6,-35.6)],
-48.5:[(1.5,-36.4),(1.7,-34.2),(3.2,-32.8),(5.6,-32.9),(7.3,-34.2),(7.7,-35.4),(7.2,-36.8),(6.3,-37.9),(4.7,-38.9),(3,-38.7),(2.4,-37.3)],
-50.:[(1.3,-35.8),(1.5,-34.6),(2.3,-33.6),(4,-33),(6,-33.1),(7.3,-34),(8,-35.5),(8.1,-37),(7,-37.3),(5.6,-37.6),(4.6,-39),(2.9,-39),(2.5,-37.8),(2.8,-36.4)],
-52.:[(1.2,-37),(1.4,-35.6),(2.6,-34.1),(4.2,-33.4),(6.6,-33.6),(7.7,-34.8),(8.2,-36.8),(8.1,-38.2),(6.9,-39),(5.3,-39.6),(4.3,-40),(2.7,-40.2),(2.5,-38.8),(2.9,-37.2)],
-54.:[(.8,-39),(.9,-37.6),(2,-36),(3,-34.9),(5,-34.2),(6.9,-34.5),(7.8,-36),(7.9,-38.5),(7.2,-39.6),(5.3,-39.6),(4.4,-40.3),(2.7,-40.8),(2.2,-39.9),(2.3,-38.6)],
-56.:[(.9,-39.5),(.9,-38.2),(2,-36.7),(3.5,-35.8),(5.3,-35.2),(6.8,-36),(8,-38),(8,-39.5),(6.5,-40),(4.7,-41),(3,-41.9),(2.1,-41),(2.1,-39.6)],
-58.:[(1.8,-38.3),(1.8,-36.8),(3.4,-36.7),(5.5,-36.6),(7.4,-38),(7.6,-39.6),(6.2,-40.1),(4.6,-41.4),(3.1,-42),(2.5,-41),(2.7,-39.6)],
-60.:[(2.5,-40.2),(2.9,-39.2),(4.5,-38.6),(6.2,-38.2),(7,-39),(6.6,-40.4),(5,-41),(3,-41.3)],
-61.5:[(3,-40.4),(3.6,-39),(5.2,-38.4),(6,-39.2),(5.4,-40.4),(4,-40.6)]}}
def zona(p): # distanta cu semn fata de contur, interpolata intre planuri; la capete nucleul se inchide in 0,8 mm
    zs=sorted(p);D=[]
    for z in zs:
        q=(np.array(p[z])-o[:2])/H;m=np.zeros((n[1],n[0]),bool);r,c=polygon(q[:,1],q[:,0],m.shape);m[r,c]=True;D.append((edt(m)-edt(~m))*H)
    zs=[zs[0]-.8]+zs+[zs[-1]+.6];D=np.array([D[0]-3.]+D+[D[-1]-2.]);zz=o[2]+H*np.arange(n[2]);k=np.clip(np.searchsorted(zs,zz)-1,0,len(zs)-2);t=((zz-np.array(zs)[k])/np.diff(zs)[k])[:,None,None];return np.where((t<0)|(t>1),-3.,D[k]*(1-t)+D[k+1]*t)
OUT={};MS={}
_q=np.load(X+'rel2.npz');_g=np.stack(np.meshgrid(*[np.arange(k)*H+c for k,c in zip(n[::-1],o[::-1])],indexing='ij'));DB=gf(mc(_q['D'].astype(np.float32),[(_g[j]-_q['o'][2-j])/H for j in range(3)],order=1,mode='nearest'),.8) # distanta de la suprafata bulbului, inauntru
print('D',DB.min(),DB.max())
s_=gf(U,.45)
for sd,p in P.items():
    d=zona(p);R=(d>-1.)&(U>75);w=R.astype(np.float32);loc=gf(U*w,(7,7,7))/np.maximum(gf(w,(7,7,7)),1e-3);c=s_-loc # vecinatatea de 1,4 mm din zona
    f=np.clip((c-1.)/8.,-1,1);f=np.minimum(f,d/.3);m=f>0;l,_=label(m);b=np.bincount(l.ravel());b[0]=0;ok=b>60;m=ok[l];f=np.where(m|(f<=0),f,-1.);MS[sd]=m
    g=gf(f,(.5,.6,.6));g[(d<-.3)]=-1;g=np.minimum(g,(DB-.6)*3);v,t,_,_=marching_cubes(g.astype(np.float32),.0);pp=v[:,::-1]*H+o;print(sd,'zona mm3',round((d>0).sum()*H**3),'lama mm3',round(m.sum()*H**3,1),'fete',len(t),'bucati',int(ok.sum()));OUT['Nucleus olivaris inferior',sd]=(g,d)
from rep_zw_nuclei import rar,corp;from rep_n import umple;R={}
def bucati(v,f,prag): # bucatile foarte mici ale suprafetei se scot
    from scipy.sparse import coo_matrix;from scipy.sparse.csgraph import connected_components as cc;e=np.r_[f[:,[0,1]],f[:,[1,2]]];_,l=cc(coo_matrix((np.ones(len(e)),(e[:,0],e[:,1])),shape=(len(v),)*2),directed=False);b=np.bincount(l[f[:,0]]);f=f[b[l[f[:,0]]]>prag];q,t=np.unique(f,return_inverse=True);return v[q],t.reshape(-1,3)
for (la,sd),(g,d) in OUT.items():
    v,t,_,_=marching_cubes(np.pad(gf(g,.5),2,constant_values=-1).astype(np.float32),0.);v,t=bucati(v[:,::-1]-2,t.astype(np.int64),300);v=v*H+o;v,t=rar(v,t,18000);w,f,nn=corp(v,t);R[la,sd]=dict(v=w.astype(np.float32),f=f,n=nn.astype(np.float32),vol=float((g>0).sum()*H**3),src='E',fid='S');print('oliva',sd,'fete',len(f),v.min(0).round(1),v.max(0).round(1))
# formatia reticulata a bulbului (atlas de probabilitate) intra in nucleul olivar: se opreste la 0,4 mm in spatele lui
FR=pickle.load(open(W+'out/rep_zt_nuclei.pkl','rb'))
for sd in 'lr':
    r=FR['Formatio reticularis medullae oblongatae',sd];P_=ap(Ti,np.asarray(r['v'],float));h=.25;a=P_.min(0)-1.5;m=np.ceil((P_.max(0)+1.5-a)/h).astype(int);m+=m%2;M=umple(P_,r['f'],a,m,h);phi=(edt(M)-edt(~M))*h;z,y,x_=[np.arange(k)*h+c for k,c in zip(m[::-1],a[::-1])];G_=np.stack(np.meshgrid(z,y,x_,indexing='ij'));dz=mc(OUT['Nucleus olivaris inferior',sd][1].astype(np.float32),[(G_[j]-o[2-j])/H for j in range(3)],order=1,mode='nearest')
    q=gf(np.minimum(phi,-(dz+.4)),1.6);q=np.where(np.abs(phi-np.minimum(phi,-(dz+.4)))<1e-6,np.minimum(q,phi+.05),q);l_,_=label(q>0);b=np.bincount(l_.ravel());b[0]=0;q=np.where((l_==b.argmax())|(q<=0),q,-.2);v,t,_,_=marching_cubes(q.astype(np.float32),0.);v=v[:,::-1]*h+a;v,t=rar(v,t.astype(np.int64),len(r['f']));w,f,nn=corp(v,t);R['Formatio reticularis medullae oblongatae',sd]=dict(v=w.astype(np.float32),f=f,n=nn.astype(np.float32),vol=float((q>0).sum()*h**3),src=r.get('src'),fid=r.get('fid'));print('formatia reticulata',sd,'mm3',round(M.sum()*h**3),'->',round((q>0).sum()*h**3),'fete',len(f))
    if R['Formatio reticularis medullae oblongatae',sd]['src'] is None: [R['Formatio reticularis medullae oblongatae',sd].pop(k) for k in('src','fid')]
pickle.dump(R,open(W+'out/rep_zzzzzz_z_oliva.pkl','wb'));np.savez_compressed(W+'out/oliva_zona.npz',l=OUT['Nucleus olivaris inferior','l'][1].astype(np.float16),r=OUT['Nucleus olivaris inferior','r'][1].astype(np.float16),o=o,h=H)
if AR:
    from PIL import Image;T=[];k=7
    for z in map(float,AR[1:]):
        iz=int(round((z-o[2])/H));im=((U[iz][::-1]-60)/110*255).clip(0,255).astype(np.uint8).repeat(k,0).repeat(k,1);A=np.stack([im]*3,-1);B=A.copy()
        for sd in 'lr':
            for q,col in((OUT['Nucleus olivaris inferior',sd][1][iz],(70,140,255)),(OUT['Nucleus olivaris inferior',sd][0][iz],(255,70,50))):
                y,x_=np.mgrid[0:n[1]*k,0:n[0]*k];M=mc(q[::-1].astype(np.float32),[(y+.5)/k-.5,(x_+.5)/k-.5],order=1,mode='nearest')>0;e=M&~(np.roll(M,1,0)&np.roll(M,-1,0)&np.roll(M,1,1)&np.roll(M,-1,1));B[e]=col
        T.append(np.concatenate([A[56:560,70:-70],B[56:560,70:-70]],1))
    Image.fromarray(np.concatenate(T,0)).save(AR[0])
