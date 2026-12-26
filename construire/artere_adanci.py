# Trei artere care taiau de-a dreptul prin girusuri: portiunea gresita este scoasa si trasa din nou, neted, pe drumul cel mai scurt prin lichidul vazut pe scanarea de 0,2 mm (cisterna ambiens si fisura coroidiana, fata inferioara a girusului temporal, santul paravermian).
# -> out/rep_zzzzz_artere.pkl ; pleaca de la ex/atlas6 (atlasul dinaintea acestui pas)
import sys;sys.path.insert(0,'/home/user/w/scripts');import os;os.environ['ATLAS']='/home/user/w/ex/atlas6/';sys.argv=['x']
from common import *
from citire import S,ia
import pickle
from scipy.ndimage import gaussian_filter as gf
from scipy.spatial import cKDTree as KD
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from skimage.graph import MCP_Geometric
from scipy.interpolate import CubicSpline
W='/home/user/w/';OX=np.array([-98.05,-134.05,-72.05]);A_=np.asarray;un=lambda v:v/np.maximum(np.linalg.norm(v,axis=-1,keepdims=True),1e-9);U=np.load(W+'ex/u200.npy',mmap_mode='r');ID={s['id']:s for s in S}
exec('def tub('+open(W+'scripts/nervi2.py').read().split('def tub(')[1].split('def bila(')[0])
def drum(P,m=9,ct=13): # drum pe voxeli de 0,2 mm prin punctele date; tesutul costa de pana la 14 ori mai mult decat lichidul
    P=A_(P,float);lo=np.maximum(np.floor((P.min(0)-OX-m)/.2).astype(int),0);hi=np.ceil((P.max(0)-OX+m)/.2).astype(int);V=gf(np.asarray(U[lo[2]:hi[2],lo[1]:hi[1],lo[0]:hi[0]]).astype(np.float32),.8);c=1+ct*np.clip((V-55)/70,0,1)**1.2;z=lambda p:tuple(np.round((p-OX)/.2).astype(int)-lo)[::-1];q=[]
    for a,b in zip(P[:-1],P[1:]): M=MCP_Geometric(c);M.find_costs([z(a)],[z(b)]);r=(np.array(M.traceback(z(b)))[:,::-1]+lo)*.2+OX;q.append(r if not q else r[1:])
    q=np.concatenate(q);q[0],q[-1]=P[0],P[-1];return q
def netez(q,s=1.1): # pas egal si curba neteda, cu capetele pe loc
    L=np.r_[0,np.cumsum(np.linalg.norm(np.diff(q,axis=0),axis=1))];t=np.linspace(0,L[-1],max(4,int(L[-1]/.2)));r=np.stack([np.interp(t,L,q[:,c]) for c in range(3)],1);w=int(min(4*s/.2,len(r)-2));p=np.r_[2*r[:1]-r[w:0:-1],r,2*r[-1:]-r[-2:-w-2:-1]];return gf(p,(s/.2,0),mode='nearest')[w:-w]
def sem(q): i=np.round((q-OX)/.2).astype(int);return U[i[:,2],i[:,1],i[:,0]]
B={}
def scoate(i,cond,sam): # triunghiurile din zona de scos, doar in bucata de plasa care trece prin punctul sam
    P,f=ia(ID[i])[:2] if i not in B else B[i][:2];p=ap(Ti,A_(P,float));uq,iv=np.unique(p.round(2),axis=0,return_inverse=True);g=iv.ravel()[f];cl=connected_components(coo_matrix((np.ones(2*len(g)),(np.r_[g[:,0],g[:,1]],np.r_[g[:,1],g[:,2]])),shape=(len(uq),)*2),directed=False)[1][iv.ravel()];m=cond(p)&(cl==cl[np.linalg.norm(p-A_(sam,float),axis=1).argmin()]);k=~m[f].any(1);u,j=np.unique(f[k],return_inverse=True);B[i]=(A_(P,float)[u],j.reshape(-1,3));print(f'  {i}: scoase {(~k).sum()} din {len(f)} fete')
def adauga(i,q,r0,r1,k=10):
    v,f,_=tub(q[::6] if len(q)>18 else q[[0,len(q)//2,-1]],r0,r1,k=k,pas=.7);P,F=B[i];B[i]=(np.r_[P,ap(T,v)],np.r_[F,f+len(P)]);a=sem(q);print(f'  {i}: tub nou {np.linalg.norm(np.diff(q,axis=0),axis=1).sum():.0f} mm, in lichid {100*(a<80).mean():.0f}%, cel mai luminos {np.sort(a)[int(.95*len(a))]}')
def langa(L,r): K=KD(A_(L,float));return lambda p:K.query(p)[0]<r # zona din jurul statiilor vechi
def linie(L,pas=.4): L=A_(L,float);return np.concatenate([a+(b-a)*np.linspace(0,1,max(2,int(np.linalg.norm(b-a)/pas)))[:,None] for a,b in zip(L[:-1],L[1:])])
# cerebrala posterioara stanga: ramura temporala ocolea prin substanta alba a girusului temporal inferior
i='arteria-cerebri-posterior-s';scoate(i,langa(linie([(-45.0,-17.2,-37.8),(-44.5,-16.7,-37.9),(-43,-15,-37.3),(-42.4,-13.7,-36.6),(-42.1,-12.2,-35.9),(-42.5,-11.1,-35.8),(-43.7,-10.2,-35.8),(-47.8,-8.4,-36.4),(-49.7,-7.1,-35.8),(-51.6,-4.2,-34.1)]),1.15),(-47.8,-8.4,-36.4));adauga(i,netez(drum([(-45.4,-19.2,-37.2),(-45.4,-17.6,-37.9),(-51.2,-3.5,-34.4)]),1.5),.46,.32)
# cerebrala posterioara dreapta: ramura coroidiana trecea prin uncus; acum pleaca din cisterna ambiens si intra in cornul temporal prin fisura coroidiana. Ramura alaturata sta in cisterna, intre peduncul si uncus.
i='arteria-cerebri-posterior-d';scoate(i,langa(linie([(10.6,-10.2,-24.7),(12.2,-10,-23.7),(13.3,-10,-23.1),(14.3,-10,-22.2),(16.2,-10.2,-20.4),(17.8,-10.5,-18.8),(19.1,-11.1,-17.4),(20.2,-11.8,-16.2),(21.4,-12,-15.1),(22.5,-11.9,-14),(23.5,-11.4,-12.8)]),1.6),(19.1,-11.1,-17.4))
adauga(i,netez(drum([(16.6,-22.8,-19.6),(20.5,-22,-13.4),(24.8,-18.6,-9.9),(24.6,-14.5,-9.9)])),.42,.25)
scoate(i,langa(linie([(9.6,-8.35,-17.85),(11.6,-8.7,-17.2),(13,-9.6,-16.5),(14,-11,-15.9),(15.6,-14.2,-15.6),(16.4,-21.7,-14.2),(15.9,-26,-13)]),1.45),(15.7,-14,-15.1));adauga(i,netez(drum([(5.6,-7.55,-18.45),(8.4,-8.4,-18.2),(12.4,-13.4,-19.4),(15.9,-26.6,-13.2),(14.9,-28.9,-11.9)]),2.4),1.,.62)
# cerebeloasa posteroinferioara dreapta: ramurile mergeau pe sub folii; acum tin de fata inferioara si mediala a emisferei, langa bulb
i='arteria-inferior-posterior-cerebelli-d'
scoate(i,langa(linie([(10.2,-64.9,-63.1),(9.9,-65.4,-62.4),(8.9,-65.8,-60.3),(8.3,-66.4,-58.1),(8.1,-66.7,-56.1),(8.1,-67.1,-54.9),(8.3,-67.9,-53.6),(8.9,-69.5,-52.6),(10.6,-72,-53),(11.4,-72.9,-53.5),(12.4,-74.2,-54.7),(13.2,-74.8,-56),(14.2,-75,-57.3)]),1.),(8.3,-67.9,-53.6))
scoate(i,langa(linie([(14,-76.3,-57.3),(12.7,-75,-55.8),(11.5,-73.4,-53.8)]),1.),(12.7,-75,-55.8));scoate(i,langa(linie([(12.5,-80.2,-52.8),(11.9,-78.9,-52.9),(11.3,-77.7,-52.8),(9.4,-74,-52.6),(8.5,-70.7,-52.6),(8.3,-68.6,-53)]),1.),(9.4,-74,-52.6))
scoate(i,langa(linie([(14.1,-65.3,-62.7),(13.3,-66,-61.9),(12.1,-66.6,-60.7),(10.8,-66.8,-59.5),(9.6,-66.8,-58.4)]),1.),(12.1,-66.6,-60.7))
q=netez(drum([(10.7,-63.9,-64.1),(8.2,-66.6,-61),(6.5,-69.8,-57.2),(8.7,-73.2,-56.2),(12.2,-74.6,-57.9),(15.6,-74.6,-59.1)],1.5,3),1.3);adauga(i,q,.48,.42);K=KD(q);la=lambda p:q[K.query(A_(p,float))[1]]
adauga(i,netez(drum([(15.6,-77,-57.9),la((13.2,-74.6,-57.8))])),.24,.24,8);q2=netez(drum([(13.6,-82.8,-52.3),la((6.6,-72,-54))]));adauga(i,q2,.25,.32,8);adauga(i,netez(drum([(12.2,-81.7,-52.2),q2[np.linalg.norm(q2-A_((12.2,-81.7,-52.2)),axis=1).argmin()]])),.22,.22,8);adauga(i,netez(drum([(14.9,-64.3,-63.6),(11.6,-66.2,-61.9),la((8.4,-65.6,-61.2))],1.,3)),.45,.42)
R={}
for i,(P,f) in B.items():
    uq,iv=np.unique(P.round(3),axis=0,return_inverse=True);iv=iv.ravel();cr=np.cross(P[f[:,1]]-P[f[:,0]],P[f[:,2]]-P[f[:,0]]);n=np.zeros_like(uq);[np.add.at(n,iv[f[:,c]],cr) for c in range(3)];s=ID[i];R[s['la'].replace(')',''),{'s':'l','d':'r'}[s['s']]]=dict(v=P.astype(np.float32),f=f,n=un(n)[iv].astype(np.float32))
pickle.dump(R,open(W+'out/rep_zzzzz_artere.pkl','wb'));print(list(R))
