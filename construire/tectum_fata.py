# Fata posterioara a mezencefalului adusa la marginea reala a tectului de pe scanarea la 0,2 mm: netezirea trunchiului taiase varful coliculilor inferiori (0,5-1,5 mm) si umflase usor santul dintre coliculi.
# Aceeasi deplasare neteda pentru lama cvadrigemina, mezencefal si punte, ca marginile lor comune sa ramana lipite. -> out/rep_zzzzzz_z_tectfata.pkl      python3 tectum_fata.py ; apoi pack.py, taieturi_bs.py
import sys;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','proba']
from common import *;import scipy.sparse as sp;from scipy.ndimage import gaussian_filter as gf,distance_transform_edt as edt,map_coordinates as mc,label,binary_fill_holes as fill
H=.2;OU=np.array([-98.05,-134.05,-72.05]);i0=np.round((np.array([-15.,-45,-22])-OU)/H).astype(int);n=np.array([150,110,115]);o=OX=OU+i0*H
U=np.load(W+'ex/u200.npy',mmap_mode='r')[tuple(slice(a,a+b) for a,b in zip(i0[::-1],n[::-1]))].astype(np.float32);t=gf(U,.8)>100
c=edt(t)*H;s=c>.9;l,_=label(s);g=np.array([0,-30,-8.]);j=np.round((g-o)/H).astype(int)[::-1];k=l[tuple(j)] if l[tuple(j)] else l[j[0],j[1],j[2]+12];corp_=l==k;m=(edt(~corp_)*H<=.92)&t # deschidere: raman peretii groși, fara vase si pia
m=m|(~t&fill(m)) if False else m;sd=gf(((edt(m)-edt(~m))*H).astype(np.float32),1.2)
D=pickle.load(open(W+'out/rep_zr.pkl','rb'));P={('Mesencephalon','m'):D[('Mesencephalon','m')],('Pons','m'):D[('Pons','m')],('Lamina tecti mesencephali','m'):next(q for q in D['noi'] if q['la']=='Lamina tecti mesencephali')}
ks=list(P);V=[ap(Ti,np.asarray(P[q]['v'],float)) for q in ks];cu=np.cumsum([0]+[len(v) for v in V]);A=np.concatenate(V);F=np.concatenate([np.asarray(P[q]['f'],np.int64)+a for q,a in zip(ks,cu)])
u,iv=np.unique(np.round(A,2),axis=0,return_inverse=True);iv=iv.ravel();FU=iv[F];print('varfuri',len(A),'dupa lipire',len(u))
def norme(p,f): c=np.cross(p[f[:,1]]-p[f[:,0]],p[f[:,2]]-p[f[:,0]]);q=np.stack([np.bincount(f.ravel(),np.repeat(c[:,a],3),len(p)) for a in range(3)],1);return q/np.maximum(np.linalg.norm(q,axis=1,keepdims=True),1e-9)
E=np.r_[FU[:,[0,1]],FU[:,[1,2]],FU[:,[2,0]]];M=sp.csr_matrix((np.ones(len(E)*2),(np.r_[E[:,0],E[:,1]],np.r_[E[:,1],E[:,0]])),(len(u),)*2);M.data[:]=1;M=sp.diags(1/np.maximum(np.asarray(M.sum(1)).ravel(),1))@M
N=norme(u,FU);ce=u.mean(0);N*=np.sign(np.einsum('ij,ij->',u-ce,N))
ax=np.stack([np.interp(u[:,2],[-19,-15,-13,-11,-9,-7,-5,-3],[.2]*8),np.interp(u[:,2],[-19,-15,-13,-11,-9,-7,-5,-3],[-35.8,-35.2,-34.6,-34.2,-32.6,-30.2,-27.6,-25.5]),u[:,2]],1)
r=lambda x,a,b:(lambda t:t*t*(3-2*t))(np.clip((x-a)/(b-a),0,1));afara=np.einsum('ij,ij->i',N[:,:2],(u-ax)[:,:2])>0
w=r(u[:,2],-17.6,-15.6)*r(-u[:,2],.6,1.6)*r(10.5-np.abs(u[:,0]),0,2.5)*r(-u[:,1],27.5,30)*afara*r(np.linalg.norm((u-ax)[:,:2],axis=1),2.2,3.2)
esa=lambda p:mc(sd,((p-o)/H)[:,::-1].T,order=1,mode='nearest')
# campul tinta: marginea de pe scanare in mijloc, suprafata veche la margine, amestecate cu greutatea w; varfurile se aseaza pe el si se imprastie uniform in planul suprafetei, ca sa nu ramana cute in santurile dintre coliculi
sn=gf(((edt(m)-edt(~m))*H).astype(np.float32),1.5);GZ=np.meshgrid(*[np.arange(k)*H+a for k,a in zip(n[::-1],o[::-1])],indexing='ij');PG=np.c_[GZ[2].ravel(),GZ[1].ravel(),GZ[0].ravel()]
from scipy.spatial import cKDTree
axz=lambda z_:np.interp(z_,[-19,-15,-13,-11,-9,-7,-5,-3],[-35.8,-35.2,-34.6,-34.2,-32.6,-30.2,-27.6,-25.5]);wsp=lambda p:r(p[:,2],-17.6,-15.6)*r(-p[:,2],.6,1.6)*r(10.5-np.abs(p[:,0]),0,2.5)*r(-p[:,1],27.5,30)*r(np.hypot(p[:,0]-.2,p[:,1]-axz(p[:,2])),2.2,3.2)
wg=wsp(PG);ex=np.flatnonzero(afara);kd=cKDTree(u[ex]);dv=np.zeros(len(PG),np.float32);ap_=np.flatnonzero(np.abs(sn.ravel())<4);d_,j_=kd.query(PG[ap_],k=6);j_=ex[j_];pw=1/(d_+.15)**2;dv[:]=np.sign(sn.ravel())*4;dv[ap_]=((np.einsum('ijk,ijk->ij',u[j_]-PG[ap_][:,None],N[j_])*pw).sum(1)/pw.sum(1)).clip(-4,4)
phi=gf((wg*sn.ravel()+(1-wg)*dv).reshape(sn.shape).astype(np.float32),.6);gr_=np.stack(np.gradient(phi,H));val=lambda p:mc(phi,((p-o)/H)[:,::-1].T,order=1,mode='nearest')
def gd_(p): g_=np.stack([mc(gr_[2-a],((p-o)/H)[:,::-1].T,order=1,mode='nearest') for a in range(3)],1);return g_/np.maximum(np.linalg.norm(g_,axis=1,keepdims=True),.2)
q=u.copy();a_=np.clip(w*4,0,1)[:,None]
for it in range(200):
    g_=gd_(q);t_=M@q-q;t_-=g_*np.einsum('ij,ij->i',t_,g_)[:,None];q=q+a_*(.5*t_-g_*np.clip(val(q),-.25,.25)[:,None]*.8)
for it in range(6): q=q-a_*gd_(q)*np.clip(val(q),-.2,.2)[:,None]*.7
# muchia de jos, unde fata de afara se intoarce spre apeduct si spre ventriculul IV: deplasarea se stinge neted de o parte si de alta a muchiei
Mc=M.tocoo();fo=np.zeros(len(u),bool);x_=(afara[Mc.row]!=afara[Mc.col])&(np.maximum(wsp(u)[Mc.row],wsp(u)[Mc.col])>0);fo[Mc.row[x_]]=True;d2=cKDTree(u[fo]).query(u)[0];bd=np.flatnonzero(d2<1.8);D_=q-u
if len(bd):
    from scipy.sparse.linalg import splu
    I_=(sp.eye(len(u))-M).tocsr();oth=np.ones(len(u),bool);oth[bd]=False;A_=I_[bd];K_=A_[:,bd]+sp.eye(len(bd))*1e-6;rs=-(A_[:,oth]@D_[oth]);lu=splu(K_.tocsc());D_[bd]=np.stack([lu.solve(np.asarray(rs[:,c_])) for c_ in range(3)],1);print('muchia de jos: varfuri',int(fo.sum()),'banda',len(bd),'deplasare in banda',np.linalg.norm(D_[bd],axis=1).max().round(2))
q=u+D_
tb=(np.clip((2.8-d2)/1.,0,1)*np.clip((wsp(u)>0)|(d2<1.8),0,1))[:,None]
for it in range(50): q=q+tb*(.5 if it%2==0 else -.52)*(M@q-q) # Taubin: sterge cutele mici ramase langa muchie
dep=np.linalg.norm(q-u,axis=1);e=esa(u);f_=esa(q);z=w>.9;print('distanta fata de marginea reala (mm), inainte',np.quantile(np.abs(e[z]),[.5,.9,1]).round(2),'dupa',np.quantile(np.abs(f_[z]),[.5,.9,1]).round(2),'deplasare',dep.max().round(2))
fn=np.cross(q[FU[:,1]]-q[FU[:,0]],q[FU[:,2]]-q[FU[:,0]]);fc=q[FU].mean(1);fm=(w[FU]>.05).all(1);an=np.linalg.norm(fn,axis=1);cs=np.einsum('ij,ij->i',fn,-gd_(fc))/np.maximum(an,1e-9);sg=np.sign(np.median(cs[fm]));print('fete intoarse',int((cs[fm]*sg<0).sum()),'din',int(fm.sum()),'; fete turtite',int((an[fm]<1e-5).sum()))
R={};Q=q[iv]
for a,b,k in zip(cu[:-1],cu[1:],ks):
    p=Q[a:b];sch=np.abs(p-V[len(R)]).max();x=dict(P[k]);x['v']=ap(T,p).astype(np.float32);R[k]=x;print(k[0],'mutat cel mult',sch.round(2),'mm')
NN=norme(ap(T,q),FU);n0=np.concatenate([np.asarray(P[k]['n'],float) for k in ks]);n1=NN[iv];n1*=np.sign(np.einsum('ij,ij->',n0,n1));mv=(np.abs(dep)>.02)[iv];Im=(phi>0).astype(np.float32);nq=norme(q,FU);nq*=np.sign(np.einsum('ij,ij->',N,nq));oc=lambda s_,d_:mc(gf(Im,s_/H),((q+nq*d_-o)/H)[:,::-1].T,order=1,mode='nearest');umb=(1-np.clip((oc(.7,.45)-.30)*1.5,0,1)*.45-np.clip((oc(1.7,1.1)-.36)*1.4,0,1)*.45).clip(.08,1)[iv];wu=np.clip(w*3,0,1)[iv] # umbra santurilor, ca in rel3.py
for a,b,k in zip(cu[:-1],cu[1:],ks): y=np.asarray(P[k]['n'],np.float32).copy();y[mv[a:b]]=n1[a:b][mv[a:b]];R[k]={g:h for g,h in dict(R[k],n=y,ao=(np.asarray(P[k]['ao'],float)*(1-wu[a:b])+umb[a:b]*wu[a:b]).astype(np.float32)).items() if g in('v','f','n','ao')}
# peretele apeductului era trecut la lama cvadrigemina: trece la mezencefal, ca lama izolata sa fie doar tectul
kl=[k for k in ks if k[0].startswith('Lamina')][0];km=ks[0];il=ks.index(kl);fl=np.asarray(R[kl]['f'],np.int64);Fw=iv[fl+cu[il]];cf=q[Fw].mean(1);nf=norme(q,FU);nf*=np.sign(np.einsum('ij,ij->',N,nf));an_=np.stack([np.full(len(cf),.2),axz(cf[:,2]),cf[:,2]],1)
inn=(np.einsum('ij,ij->i',nf[Fw].mean(1)[:,:2],(cf-an_)[:,:2])<0)&(np.linalg.norm((cf-an_)[:,:2],axis=1)<4.2)&(cf[:,1]>-36.2);ee=np.sort(np.r_[Fw[:,[0,1]],Fw[:,[1,2]],Fw[:,[2,0]]],1);_,ej=np.unique(ee,axis=0,return_inverse=True);fi_=np.tile(np.arange(len(Fw)),3);B_=sp.csr_matrix((np.ones(len(fi_)),(fi_,ej.ravel())),(len(Fw),ej.max()+1));AF=(B_@B_.T).tocsr();AF.setdiag(0);AF.data[:]=np.minimum(AF.data,1);DG=np.maximum(np.asarray(AF.sum(1)).ravel(),1)
g_=inn.astype(float)
for _ in range(12): g_=.5*g_+.5*(AF@g_)/DG
inn=g_>.5
from scipy.sparse.csgraph import connected_components as cc
for val_ in(True,False):
    ii=np.flatnonzero(inn==val_);_,c_=cc(AF[ii][:,ii],directed=False);b_=np.bincount(c_);inn[ii[c_!=b_.argmax()]]=not val_
print('perete de apeduct trecut de la lama la mezencefal:',int(inn.sum()),'fete din',len(inn),cf[inn].min(0).round(1),cf[inn].max(0).round(1))
def parte(r,fs): uu,g=np.unique(fs,return_inverse=True);return dict(v=np.asarray(r['v'])[uu],n=np.asarray(r['n'])[uu],ao=np.asarray(r['ao'])[uu],f=g.reshape(-1,3))
pa=parte(R[kl],fl[inn]);ra=parte(R[kl],fl[~inn]);b0=len(R[km]['v']);R[km]=dict(v=np.r_[R[km]['v'],pa['v']],n=np.r_[R[km]['n'],pa['n']],ao=np.r_[R[km]['ao'],pa['ao']],f=np.r_[np.asarray(R[km]['f'],np.int64),pa['f']+b0]);R[kl]=ra;np.savez(W+'ex/apeduct_perete.npz',p=ap(Ti,np.asarray(pa['v'],float)),n=np.asarray(pa['n'],float)@T[:3,:3])
pickle.dump(R,open(W+'out/rep_zzzzzz_z_tectfata.pkl','wb'))
# coliculii raman sub suprafata noua (cel putin 0,2 mm)
gr=np.stack(np.gradient(gf(sd,1.),H));G_=lambda p:np.stack([mc(gr[2-a],((p-o)/H)[:,::-1].T,order=1,mode='nearest') for a in range(3)],1)
Z1=pickle.load(open(W+'out/rep_zw_nuclei.pkl','rb'));Z2=pickle.load(open(W+'out/rep_zzzzzz_z_tectum.pkl','rb'));S1={}
for k,m_,ori in [(('Colliculus superior',s_),Z1,1) for s_ in 'lr']+[(('Colliculus inferior',s_),Z2,2) for s_ in 'lr']:
    r_=m_[k];f=np.asarray(r_['f'],np.int64);p0=ap(Ti,np.asarray(r_['v'],float));e_=np.r_[f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]];B=sp.csr_matrix((np.ones(len(e_)*2),(np.r_[e_[:,0],e_[:,1]],np.r_[e_[:,1],e_[:,0]])),(len(p0),)*2);B.data[:]=1;B=sp.diags(1/np.asarray(B.sum(1)).ravel())@B;p=p0.copy()
    for _ in range(8): x=np.clip(.25-esa(p),0,.4);g_=G_(p);g_/=np.maximum(np.linalg.norm(g_,axis=1,keepdims=True),1e-6);p+=g_*x[:,None]
    d_=p-p0
    for _ in range(4): d_=.5*d_+.5*(B@d_)
    p=p0+d_;print(k,'mutat cel mult',np.linalg.norm(d_,axis=1).max().round(2),'mm; sub suprafata cel putin',esa(p).min().round(2))
    if np.abs(d_).max()<.05: continue
    w_=ap(T,p);nn=norme(w_,f);nn*=np.sign(np.einsum('ij,ij->',np.asarray(r_['n'],float),nn));y=dict(v=w_.astype(np.float32),f=f,n=nn.astype(np.float32),ao=r_.get('ao'));y.update({a:r_[a] for a in('vol','src','fid') if r_.get(a) is not None})
    if ori==1: R[k]=y
    else: Z2[k]=y
pickle.dump(R,open(W+'out/rep_zzzzzz_z_tectfata.pkl','wb'));pickle.dump(Z2,open(W+'out/rep_zzzzzz_z_tectum.pkl','wb'))
# ce alte structuri trec prin suprafata noua
if __name__=='__main__':
    from citire import S as SS,ia
    for s in SS:
        if s['g'] in('bs','bn') or s['id'].startswith(('colliculus','substantia-gr','aqued','mesenc','glandula')): continue
        try: p=ap(Ti,np.asarray(ia(s)[0],float))
        except Exception: continue
        k=(np.abs(p[:,0])<8)&(p[:,1]>-42)&(p[:,1]<-31)&(p[:,2]>-15)&(p[:,2]<-2)
        if k.any():
            e=esa(p[k])
            if (e>.15).any(): print('in tect:',s['id'],s['g'],int((e>.15).sum()),'din',int(k.sum()),'adanc',round(float(e.max()),2),p[k][e.argmax()].round(1))
