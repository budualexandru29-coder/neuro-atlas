# Tracturile si coarnele maduvei in 3D, ridicate din aceleasi contururi ca sectiunea transversala (m_sect.py): continue de la un nivel la altul, cu intinderea lor anatomica -> out/rep_v.pkl
import sys;sys.path.insert(0,'/home/user/w/scripts')
import numpy as np,json,pickle,cv2,edt as edt_
from scipy.ndimage import gaussian_filter,map_coordinates
from skimage.measure import marching_cubes
from multiprocessing import Pool
from rep_n import simp,unit,sp
W='/home/user/w/';R=json.load(open(W+'site/data/maduva-sectiuni.json'));yy,zz=pickle.load(open(W+'out/cen.pkl','rb'));AX=np.c_[yy[::5].round(1),zz[::5].round(2)]
Y=np.array([r['y'] for r in R]) # descrescator
p=.09;NX,NY=112,170;Y0=-7.5
CT=[np.array(r['c']).reshape(-1,2)/100 for r in R];SC=np.array([[c[:,0].max()/6,np.ptp(c[:,1])/9,(c[:,1].max()+c[:,1].min())/2] for c in CT]) # marimea maduvei la fiecare nivel: tracturile se leaga in coordonate raportate la conturul ei
def camp(q,s): # distanta cu semn (mm) la contururile unui nivel, pe jumatatea x>=0 (oglindita, ca marginea mediana sa ramana dreapta)
    m=np.zeros((NY*2,NX*2),np.uint8)
    for c in q: cv2.fillPoly(m,[np.round(((np.array(c).reshape(-1,2)/100-[0,s[2]])/s[:2]-[0,Y0])/p*2).astype(np.int32)],1)
    m=m.reshape(NY,2,NX,2).mean((1,3))>.45 ;return ((edt_.edt(m)-.5*m)-(edt_.edt(~m)-.5*~m))*p if m.any() else None
def ax_(y): # la fel ca axaLa din atlas.js
    a=AX;i=np.clip(np.searchsorted(a[:,0],y)-1,0,len(a)-2);t=(y-a[i,0])/(a[i+1,0]-a[i,0]);z=a[i,1]+t*(a[i+1,1]-a[i,1]);j=np.maximum(0,i-1);k=np.minimum(len(a)-1,i+2);d=unit(a[k]-a[j]);return z,d
def ridica(a):
    k,get,tinta=a;L=[(i,camp(q,SC[i])) for i,r in enumerate(R) if (q:=get_(r,k,get))];L=[(i,c) for i,c in L if c is not None]
    if len(L)<2: return k,None
    i0,i1=L[0][0],L[-1][0];D=dict(L);ks=sorted(D);V=np.stack([D[i] if i in D else D[min(ks,key=lambda j:abs(j-i))] for i in range(i0,i1+1)]);n=2*(len(V)-1)+1
    V=np.stack([V[j//2] if j%2==0 else (V[j//2]+V[j//2+1])/2 for j in range(n)]).astype(np.float32);V=gaussian_filter(V,(2.2,.7,.7))+(.13 if k=='10' else .045);V[:,:,0]=np.minimum(V[:,:,0],V[:,:,1])
    V=np.pad(V,((1,1),(1,1),(1,1)),constant_values=-.3);V[0]=np.minimum(V[1]-.6,-.05);V[-1]=np.minimum(V[-2]-.6,-.05)
    v,f,_,_=marching_cubes(V,0.);v,f=simp(v,f,tinta);v=np.asarray(v,float);f=np.asarray(f,np.int64)
    h=np.clip((v[:,0]-1)/2+i0,0,len(Y)-1);y=np.interp(h,np.arange(len(Y)),Y);e=np.stack([np.interp(h,np.arange(len(Y)),SC[:,j]) for j in range(3)],1);x=np.maximum((v[:,2]-1+.5)*p*e[:,0],.02);d=((v[:,1]-1+.5)*p+Y0)*e[:,1]+e[:,2];z,t=ax_(y);P=np.c_[x,y-t[:,1]*d,z+t[:,0]*d]
    if np.einsum('ij,ij->i',P[f[:,0]],np.cross(P[f[:,1]],P[f[:,2]])).sum()<0: f=f[:,::-1]
    c=np.cross(P[f[:,1]]-P[f[:,0]],P[f[:,2]]-P[f[:,0]]);nn=np.zeros_like(P);[np.add.at(nn,f[:,i],c) for i in range(3)];vol=abs(np.einsum('ij,ij->i',P[f[:,0]],np.cross(P[f[:,1]],P[f[:,2]])).sum()/6)
    _,l=sp.csgraph.connected_components(sp.coo_matrix((np.ones(len(f)*2),(np.r_[f[:,0],f[:,1]],np.r_[f[:,1],f[:,2]])),(len(P),)*2),directed=False);b=np.bincount(l[f[:,0]]);s=np.sort(b[b>0])[::-1];q=b[l[f[:,0]]]>.08*b.max();return k,dict(v=P,f=f[q],n=unit(nn),vol=vol),s[:4].tolist(),R[i0]['n'],R[i1]['n']
def get_(r,k,g): return r['t'].get(k,[]) if g=='t' else [r['gz'][int(k)]] if g=='gz' and len(r['gz'][int(k)])>5 else [r['i']] if g=='i' and len(r['i'])>5 else []
NUMEN={'L':'Tractus posterolateralis','P':'Tractus spinocerebellaris posterior'}
if __name__=='__main__':
    C=pickle.load(open(W+'out/b_cord.pkl','rb'));la={r['key']:r['la'] for r in C if r['src']=='P'}
    J=[(k,'t',5200) for k in sorted({k for r in R for k in r['t']})]+[(str(i),'gz',7000) for i in range(3)]+[('i','i',3000)]
    with Pool(4) as q: O=q.map(ridica,J,chunksize=1)
    F={}
    for (k,g,_),o in zip(J,O):
        if o[1] is None: print('fara',k,g);continue
        nume=la[str(30+2*int(k))] if g=='gz' else 'Nucleus intermediolateralis' if g=='i' else NUMEN.get(k) or la[k];m=o[1];print(nume,'vol',round(m['vol']),'tri',len(m['f']),'bucati',o[2],'niveluri',o[3:])
        F[(nume,'l')]=dict(m,ao=None);F[(nume,'r')]=dict(v=m['v']*[-1,1,1],f=m['f'][:,::-1],n=m['n']*[-1,1,1],ao=None,vol=m['vol'])
    pickle.dump(F,open(W+'out/rep_v.pkl','wb'));print(len(F))
