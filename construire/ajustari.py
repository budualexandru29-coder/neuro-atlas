# Ultimele atingeri dupa piesele noi: vena bazala trece pe sub substanta perforata anterioara, nu prin ea; nervul pietros mare ocoleste tuba auditiva;
# fata de sus a substantei perforate se opreste la accumbens si putamen -> out/rep_zzzzzz_w_ajustari.pkl
import sys,pickle;sys.path.insert(0,'/home/user/w/scripts');sys.path.insert(0,'/tmp/tr');sys.argv=['x','proba']
from common import *
import trimesh
from scipy.spatial import cKDTree as KD
from perforata import finala
from os2 import inside,citeste
REP='rep_zzzzzz_w_ajustari';D={}
def ia_(la,sd):
    if (la,sd) in D: return D[(la,sd)]
    r=finala(la,sd,REP)
    if r is None: # piesa luata direct din sursa, fara retusuri: forma din ultima varianta publicata
        m=citeste(W+'ex/atlas9/');s=[s for s in m.S if s['la'].replace(')','')==la and s['s']=={'l':'s','r':'d','m':''}[sd]][0];v,f=m.ia(s)[:2];r=dict(v=np.asarray(v,float),f=np.asarray(f))
    return r
def noua(la,sd):
    for x in pickle.load(open(W+'out/rep_zzzzz_perforata.pkl','rb'))['noi']:
        if x['la']==la and x['side']==sd: return x
class Ob:
    def __init__(s,r):
        s.v=np.asarray(r['v'],float);s.f=np.asarray(r['f']);m=trimesh.Trimesh(s.v,s.f,process=False);s.p,k=trimesh.sample.sample_surface(m,80000,seed=1);s.n=m.face_normals[k]*(1 if m.volume>0 else -1);s.k=KD(s.p)
    def semn(s,q): d,j=s.k.query(q);i=inside(q,s.v,s.f)&(d<4);return np.where(i,-d,d),j
def ocoleste(la,sd,ob,dist,sig=3.,sens=None,zona=None): # impinge lin un tub afara dintr-un obstacol
    r=dict(ia_(la,sd));v=np.asarray(r['v'],float).copy();v0=v.copy();O_=Ob(ob);z_=np.ones(len(v),bool) if zona is None else zona(v0);masca=lambda d:np.where(z_,d,9.);i0=masca(O_.semn(v)[0]).min()
    for it in range(80):
        d,j=O_.semn(v);d=masca(d);k=d.argmin()
        if d[k]>=dist: break
        u=(O_.n[j[k]] if sens is None else np.array(sens))*min(dist-d[k]+.03,.35);v+=u*np.exp(-(np.linalg.norm(v-v[k],axis=1)/sig)**2)[:,None]
    r['v']=v;r['n']=trimesh.Trimesh(v,r['f'],process=False).vertex_normals;r.pop('ao',None);D[(la,sd)]={k:r[k] for k in('v','f','n')};print(la,sd,'inainte',i0.round(2),'acum',masca(O_.semn(v)[0]).min().round(2),'mutat max',np.linalg.norm(v-v0,axis=1).max().round(2),'pasi',it)
if __name__=='__main__':
    PF=W+'out/rep_zzzzz_perforata.pkl';pf=pickle.load(open(PF,'rb'))
    for x in pf['noi']: # fata de sus a substantei perforate se opreste la nuclei (al doilea apel nu mai schimba nimic)
        v=np.asarray(x['v'],float)
        for la in('Nucleus accumbens','Putamen'):
            q=Ob(pf[(la,x['side'])]);d,j=q.semn(v);m=d<.03
            if m.any(): v[m]=q.p[j[m]]+q.n[j[m]]*.04;print(la,x['side'],'varfuri scoase',int(m.sum()),'adanc',d.min().round(2),'->',q.semn(v)[0].min().round(2))
        x['v']=v.astype(np.float32);print('volum',round(float(abs(trimesh.Trimesh(v,x['f'],process=False).volume))),'fisa',x['vol'])
    for (la,sd),r in [(k,r) for k,r in pf.items() if k!='noi' and k[0]=='Area subcallosa']: # aschia ramasa desprinsa de aria subcalosala
        _u,ix=np.unique(np.round(r['v'],4),axis=0,return_inverse=True);g=ix.ravel()[r['f']];cp=trimesh.graph.connected_component_labels(np.r_[g[:,:2],g[:,1:]],node_count=len(_u))[g[:,0]];t_=np.asarray(r['v'],float)[r['f']];ar=np.bincount(cp,weights=np.linalg.norm(np.cross(t_[:,1]-t_[:,0],t_[:,2]-t_[:,0]),axis=1)/2);tine=ar[cp]>.1*ar.max()
        if tine.all(): continue
        print(la,sd,'aschii scoase mm2',ar[ar<=.1*ar.max()].round(1));u=np.unique(r['f'][tine]);h=np.zeros(len(r['v']),int);h[u]=np.arange(len(u));n_=len(r['v'])
        for k in list(r):
            if k!='f' and hasattr(r[k],'__len__') and len(r[k])==n_: r[k]=np.asarray(r[k])[u]
        r['f']=h[r['f'][tine]]
    pickle.dump(pf,open(PF,'wb'))
    SF=finala('Os sphenoidale','m',REP) or ia_('Os sphenoidale','m')
    # podeaua meatului acustic intern drept era aproape strapunsa spre fata de jos a stancii (0,14 mm la x -32): canalul si nervii din el urca lin cu cel mult 1,4 mm in acel loc
    NV=[(k,'r') for k in ('Nervus facialis (VII','Nervus vestibularis','Nervus cochlearis') if ia_(k,'r')];bp=lambda p:1.4*np.exp(-np.maximum(abs(p[:,0]+32.2)-.8,0)**2/(2*1.5**2))
    ax_=np.concatenate([np.asarray(ia_(*k)['v'],float) for k in NV]);ax_=ax_[(abs(ax_[:,1]-1580)<4.5)&(abs(ax_[:,2]+11)<4.5)];h=np.array([[q,*ax_[abs(ax_[:,0]-q)<.6][:,1:].mean(0)] for q in np.arange(-36.,-25.,.5) if (abs(ax_[:,0]-q)<.6).sum()>5])
    r=dict(ia_('Os temporale','r'));v=np.asarray(r['v'],float).copy();f=np.asarray(r['f']);mm=trimesh.Trimesh(v,f,process=False);nn=mm.vertex_normals*(1 if mm.volume>0 else -1);j=abs(v[:,None,0]-h[None,:,0]).argmin(1);u=np.c_[np.zeros(len(v)),h[j,1:]-v[:,1:]];rz=np.linalg.norm(u,axis=1);prv=(nn*u).sum(1)/np.maximum(rz,1e-6)
    can=(rz<4.2)&(prv>.25)&(v[:,0]<-25)&(v[:,0]>-37);iv=np.unique(v.round(3),axis=0,return_inverse=True)[1].ravel();nu=iv.max()+1;eu=iv[mm.edges_unique];gu=np.maximum(np.bincount(eu.ravel(),minlength=nu),1);wc=np.bincount(iv,can)>0;wu=wc*1.
    fix=np.bincount(iv,(rz>6.5)|((prv<-.2)&(v[:,1]<h[j,1])))>0
    for _ in range(3): wu=np.where(wc,1.,.35*wu+.65*(np.bincount(eu[:,0],wu[eu[:,1]],nu)+np.bincount(eu[:,1],wu[eu[:,0]],nu))/gu);wu[fix]=0
    dy=bp(v)*wu[iv];v[:,1]+=dy;D[('Os temporale','r')]=dict(v=v,f=f,n=trimesh.Trimesh(v,f,process=False).vertex_normals);print('canal drept: varfuri',int(can.sum()),'ridicate',int((dy>.05).sum()),'max',dy.max().round(2))
    for k in NV:
        r=ia_(*k);v=np.asarray(r['v'],float).copy();z_=(abs(v[:,1]-1580)<4.5)&(abs(v[:,2]+11)<4.5);d=np.linalg.norm(v[:,1:]-h[abs(v[:,None,0]-h[None,:,0]).argmin(1),1:],axis=1);w=bp(v)*np.clip((5-d)/2,0,1);v[:,1]+=w;D[k]=dict(v=v,f=r['f'],n=trimesh.Trimesh(v,r['f'],process=False).vertex_normals);print(k,'ridicat max',w.max().round(2))
    for sd in 'lr':
        A=noua('Substantia perforata anterior',sd)
        ocoleste('Vena basalis',sd,A,.12,4.,(0,-1.,0))
        for _ in range(3): ocoleste('Nervus facialis (VII',sd,finala('Tuba auditiva',sd,REP),.05,2.5);ocoleste('Nervus facialis (VII',sd,SF,.05,2.5)
        # din hiat pana la gaura rupta, nervul pietros mare merge pe fata din fata a stancii, sub dura, nu prin os
        for _ in range(2): ocoleste('Nervus facialis (VII',sd,ia_('Os temporale',sd),.05,1.6,None,lambda v:(abs(v[:,0])<34.6)&(abs(v[:,0])>22)&(v[:,2]>-4)&(v[:,1]>1568));ocoleste('Nervus facialis (VII',sd,finala('Tuba auditiva',sd,REP),.05,2.);ocoleste('Nervus facialis (VII',sd,finala('Cochlea',sd,REP),.1,2.);ocoleste('Nervus facialis (VII',sd,SF,.08,2.)
    pickle.dump(D,open(W+'out/'+REP+'.pkl','wb'))
