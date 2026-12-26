# Urechea interna sub fata de sus a stancii temporalului. Craniul potrivit pe creierul scanat are stanca mai joasa (mai ales in dreapta, unde creierul sta lipit de os), iar labirintul ramasese la inaltimea veche:
# iesea prin os, apoi fusese turtit. Aici labirintul si cohleea isi recapata forma din sursa si coboara intregi, cu o inclinare mica; oscioarele, timpanul si nervii VII si VIII ii urmeaza lin,
# iar osul se ridica usor deasupra canalului superior (eminenta arcuata), cat permite creierul.  -> out/rep_zzzzz_urechea.pkl
import sys,os;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','proba'];os.environ['ATLAS']='/home/user/w/ex/atlas9/'
from common import *
from citire import S,ia
from perforata import finala
import trimesh,glob
from scipy.spatial import cKDTree as KD
D={s['id']:s for s in S};Z=pickle.load(open(W+'out/rep_zs.pkl','rb'));R={}
tr=lambda t:np.clip(t,0,1)**2*(3-2*np.clip(t,0,1))
def camp(P,c): # deplasarea, in mm, intr-un punct din corp: in jos, plus 1-2 mm inapoi si spre mijloc, ca melcul sa nu ajunga in condilul mandibulei
    x=P[:,0]*(1 if c=='s' else -1);w=tr((x-20)/13)*(1-.4*tr((x-44)/6))*tr((P[:,1]-1558)/17);dy=np.full(len(P),-.9) if c=='s' else -3.3+np.clip(P[:,2]+7,-8,13)*.12
    return np.c_[-w*np.sign(P[:,0])*(.7 if c=='s' else 1.),dy*w,-w*(1.2 if c=='s' else 2.)]
def norm(v,f): return trimesh.Trimesh(v,f,process=False).vertex_normals
INT=['malleus','incus','stapes','membrana-tympanica','nervus-facialis-vii','chorda-tympani','nervus-vestibularis','nervus-cochlearis','nervus-petrosus-major','nervus-petrosus-minor','nervus-petrosus-profundus','nervus-tympanicus','nervus-intermedius','arteria-labyrinthi','ganglion-geniculi','nervus-vestibulocochlearis-viii','nervus-canalis-pterygoidei','plexus-tympanicus']
for c,sd in('sl','dr'):
    U=[]
    for la in('Vestibulum et canales semicirculares','Cochlea'):
        r=Z[(la,sd)];v=np.asarray(r['v'],float);v=v+camp(v,c);R[(la,sd)]=dict(v=v,f=r['f'],n=r['n']);U.append(v)
    U=np.concatenate(U)
    for i in INT:
        i+='-'+c
        if i not in D: continue
        s=D[i];la=s['la'].replace(')','');r=finala(la,sd,'rep_zzzzz_urechea');v=np.asarray(r['v'],float);d=camp(v,c);d=np.where(((v[:,1]<1600)&(abs(v[:,2])<40))[:,None],d,0)
        if abs(d).max()<.05: print('neatins',i);continue
        v=v+d;R[(la,sd)]=dict(v=v,f=r['f'],n=r['n'] if r.get('n') is not None else norm(v,np.asarray(r['f'])));print(i,'mutat',abs(d).max(0).round(2),'varfuri',(abs(d).max(1)>.05).sum(),'din',len(d))
    # cohleea are iar forma intreaga: ramura pietroasa mare a facialului, potrivita pe cohleea turtita, se da la o parte din calea ei (deplasare lina)
    co=trimesh.Trimesh(R[('Cochlea',sd)]['v'],R[('Cochlea',sd)]['f'],process=True);co=co if co.volume>0 else trimesh.Trimesh(co.vertices,co.faces[:,::-1]);la=D['nervus-facialis-vii-'+c]['la'].replace(')','');v=R[(la,sd)]['v']
    PS,fs=trimesh.sample.sample_surface(co,60000,seed=1);NS=co.face_normals[fs];KP=KD(PS);tot=0
    for it in range(60):
        dd,j=KP.query(v);sn=((v-PS[j])*NS[j]).sum(1);nec=np.where(dd<2.5,.25-np.where(sn<0,-dd,dd),-9);k=nec.argmax()
        if nec[k]<=0: break
        u=NS[j[k]]*min(nec[k]+.02,.3);v=v+u*np.exp(-(np.linalg.norm(v-v[k],axis=1)/3.)**2)[:,None];tot+=1
    R[(la,sd)]['v']=v;R[(la,sd)]['n']=norm(v,np.asarray(R[(la,sd)]['f']));print('facial fata de cohlee',c,'pasi',tot,'ramas',nec.max().round(2))
    # osul deasupra
    r=finala('Os temporale',sd,'rep_zzzzz_urechea');v=np.asarray(r['v'],float).copy();f=np.asarray(r['f'],np.int64);sg=1 if c=='s' else -1;m=trimesh.Trimesh(v,f,process=False);nn=m.vertex_normals
    # meatul acustic intern coboara odata cu urechea, ca nervii VII si VIII sa ramana in canal: peretii lui sunt varfurile din jurul nervilor (pozitia veche) care privesc spre ei; fata din spate a stancii ramane pe loc
    ax_=np.concatenate([np.asarray(finala(D[i+'-'+c]['la'].replace(')',''),sd,'rep_zzzzz_urechea')['v'],float) for i in('nervus-vestibularis','nervus-cochlearis','nervus-facialis-vii')]);h=[]
    for q in np.arange(23.,35.6,.5):
        w=(abs(ax_[:,0]*sg-q)<.6)&(abs(ax_[:,1]-1583)<4)&(abs(ax_[:,2]+10.5)<4);h.append([q*sg,*ax_[w][:,1:].mean(0)]) if w.sum()>5 else 0
    h=np.array(h);dx=np.abs(v[:,None,0]-h[None,:,0]);j=dx.argmin(1);u=np.c_[np.zeros(len(v)),h[j,1:]-v[:,1:]];rz=np.linalg.norm(u,axis=1);prv=(nn*u).sum(1)/np.maximum(rz,1e-6);ab=v[:,0]*sg
    can=(rz<4.2)&(prv>.25)&(ab>22)&(ab<37);e=m.edges_unique;Ae=np.zeros(len(v));gr=np.bincount(e.ravel(),minlength=len(v));wc=can*1.
    _,iv=np.unique(v.round(3),axis=0,return_inverse=True);iv=iv.ravel();nu=iv.max()+1 # varfurile dublate se misca impreuna
    wu=np.bincount(iv,wc)/np.bincount(iv);eu=iv[e];gu=np.maximum(np.bincount(eu.ravel(),minlength=nu),1);fix=np.bincount(iv,(ab<22)|(rz>6.5))>0
    for _ in range(3): wu=np.where(np.bincount(iv,wc)>0,1.,.35*wu+.65*(np.bincount(eu[:,0],wu[eu[:,1]],nu)+np.bincount(eu[:,1],wu[eu[:,0]],nu))/gu);wu[fix]=0
    d=camp(v,c)*wu[iv][:,None];v=v+d;print(c,'canal: varfuri',can.sum(),'mutate',(np.linalg.norm(d,axis=1)>.05).sum(),'max',np.linalg.norm(d,axis=1).max().round(2));m=trimesh.Trimesh(v,f,process=False);nn=m.vertex_normals
    cr=[]
    for s in S:
        if s['g'][:2] in('cx','cb','bs') and s['s'] in(c,''):
            p=np.asarray(ia(s)[0],float)
            if ((p[:,0]*sg>25)&(p[:,0]*sg<55)&(abs(p[:,2])<25)&(p[:,1]<1600)).any(): cr.append(trimesh.sample.sample_surface(trimesh.Trimesh(p,ia(s)[1],process=False),60000 if len(p)>3000 else 20000,seed=1)[0])
    cr=np.concatenate(cr);cr=cr[(cr[:,1]>1575)&(cr[:,1]<1602)];KC=KD(cr[:,[0,2]]);KU=KD(U[:,[0,2]])
    bs_=trimesh.sample.sample_surface(m,int(m.area*8),seed=1)[0];bs_=bs_[(bs_[:,1]>1570)&(bs_[:,1]<1600)];KB=KD(bs_[:,[0,2]]);ztop=lambda q,r_=.8:max([bs_[j,1].max() for j in [KB.query_ball_point(q[[0,2]],r_)] if j],default=-9)
    reg=np.flatnonzero((v[:,0]*sg>28)&(v[:,0]*sg<54)&(abs(v[:,2]+4)<20)&(v[:,1]>1576)&(nn[:,1]>.15));reg=reg[[v[k,1]>ztop(v[k])-1.3 for k in reg]];ur=np.zeros(len(v))
    for k in reg:
        j=KU.query_ball_point(v[k,[0,2]],2.6)
        if not j: continue
        dd=np.linalg.norm(U[j][:,[0,2]]-v[k,[0,2]],axis=1);nec=(U[j,1]+.7-.12*dd**2).max()-v[k,1];q=KC.query_ball_point(v[k,[0,2]],1.);lim=(cr[q,1].min()-.15-v[k,1]) if q else 9;ur[k]=np.clip(min(nec,max(lim,0)),0,4)
    KV=KD(v[reg]);u2=np.zeros(len(v))
    for k in reg: j,dj=(lambda q:(reg[q],np.linalg.norm(v[reg[q]]-v[k],axis=1)))(KV.query_ball_point(v[k],3.5));w=np.exp(-(dj/1.6)**2);u2[k]=max(ur[k],(w*ur[j]).sum()/w.sum())
    v[:,1]+=u2;print(c,'os ridicat max',u2.max().round(2),'varfuri',(u2>.05).sum());R[('Os temporale',sd)]=dict(v=v,f=f,n=trimesh.Trimesh(v,f,process=False).vertex_normals if r.get('n') is not None else None)
pickle.dump(R,open(W+'out/rep_zzzzz_urechea.pkl','wb'));print(len(R))
