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
def ocoleste(la,sd,ob,dist,sig=3.,sens=None): # impinge lin un tub afara dintr-un obstacol
    r=dict(ia_(la,sd));v=np.asarray(r['v'],float).copy();v0=v.copy();O_=Ob(ob);i0=O_.semn(v)[0].min()
    for it in range(80):
        d,j=O_.semn(v);k=d.argmin()
        if d[k]>=dist: break
        u=(O_.n[j[k]] if sens is None else np.array(sens))*min(dist-d[k]+.03,.35);v+=u*np.exp(-(np.linalg.norm(v-v[k],axis=1)/sig)**2)[:,None]
    r['v']=v;r['n']=trimesh.Trimesh(v,r['f'],process=False).vertex_normals;r.pop('ao',None);D[(la,sd)]={k:r[k] for k in('v','f','n')};print(la,sd,'inainte',i0.round(2),'acum',O_.semn(v)[0].min().round(2),'mutat max',np.linalg.norm(v-v0,axis=1).max().round(2),'pasi',it)
if __name__=='__main__':
    PF=W+'out/rep_zzzzz_perforata.pkl';pf=pickle.load(open(PF,'rb'))
    for x in pf['noi']: # fata de sus a substantei perforate se opreste la nuclei (al doilea apel nu mai schimba nimic)
        v=np.asarray(x['v'],float)
        for la in('Nucleus accumbens','Putamen'):
            q=Ob(pf[(la,x['side'])]);d,j=q.semn(v);m=d<.03
            if m.any(): v[m]=q.p[j[m]]+q.n[j[m]]*.04;print(la,x['side'],'varfuri scoase',int(m.sum()),'adanc',d.min().round(2),'->',q.semn(v)[0].min().round(2))
        x['v']=v.astype(np.float32);print('volum',round(float(abs(trimesh.Trimesh(v,x['f'],process=False).volume))),'fisa',x['vol'])
    pickle.dump(pf,open(PF,'wb'))
    SF=finala('Os sphenoidale','m',REP) or ia_('Os sphenoidale','m')
    for sd in 'lr':
        A=noua('Substantia perforata anterior',sd)
        ocoleste('Vena basalis',sd,A,.12,4.,(0,-1.,0))
        for _ in range(3): ocoleste('Nervus facialis (VII',sd,finala('Tuba auditiva',sd,REP),.05,2.5);ocoleste('Nervus facialis (VII',sd,SF,.05,2.5)
    pickle.dump(D,open(W+'out/'+REP+'.pkl','wb'))
