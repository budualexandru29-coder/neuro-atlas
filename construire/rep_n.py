# Nucleii: fara insule, gauri si dinti ramasi din segmentare; volumul se pastreaza -> out/rep_n.pkl
import sys;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','nimic']
exec(open('/home/user/w/scripts/b_brain.py').read().split("part=sys.argv[1]")[0])
from hd_scrie import taietura
from scipy.ndimage import label
import edt as edt_
import multiprocessing as mp
unit=lambda v:v/np.maximum(np.linalg.norm(v,axis=-1,keepdims=True),1e-9)
def umple(P,F,o,n,H):
    V=np.zeros(n[::-1],bool)
    for k in range(n[2]):
        z=o[2]+k*H
        if P[:,2].min()<=z<=P[:,2].max():
            m=taietura(P,F,2,0,1,z,n[0],n[1],o[0],o[1],H)
            if m is not None: V[k]=m
    return V
def vol_(v,f): t=v[f];return abs(np.einsum('ij,ij->i',t[:,0],np.cross(t[:,1],t[:,2])).sum()/6),np.linalg.norm(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]),axis=1).sum()/2
def cutie(v,H,pad=4): o=v.min(0)-pad;return o,np.ceil((v.max(0)+pad-o)/H).astype(int)+1
def plasa(U,o,H,sig,tri,ntri=None,clos=0,desch=0):
    e=lambda m:edt_.edt(m,parallel=1)*H
    if clos: U=e(e(~U)<=clos)>clos
    if desch: U=e(~(e(U)>desch))<=desch
    l,k=label(U)
    if k>1: s=np.bincount(l.ravel());s[0]=0;U=(s>.12*s.max())[l]
    # gauri inchise
    l,k=label(~U);U=l!=l[0,0,0]
    g=gaussian_filter(U.astype(np.float32),sig/H);n=int(U.sum());th=float(np.partition(g.ravel(),-n)[-n]);th=min(max(th,.2),.6)
    v,t,_,_=marching_cubes(g,th);l_=sp.csgraph.connected_components(sp.coo_matrix((np.ones(len(t)*2),(np.r_[t[:,0],t[:,1]],np.r_[t[:,1],t[:,2]])),(len(v),)*2),directed=False)[1];c=np.bincount(l_);t=t[c[l_[t[:,0]]]>.12*c.max()]
    v=taubin(v,t,5);p=v[:,::-1]*H+o;_,ar=vol_(p,t);q,t=simp(v,t,ntri or max(500,min(9000,ar/tri)));gg=gaussian_filter(g,1.);n_=unit(-np.stack([map_coordinates(d,q.T,order=1) for d in np.gradient(gg)],1))[:,::-1];p=q[:,::-1]*H+o;t=np.asarray(t,np.int64)
    if (np.cross(p[t[:,1]]-p[t[:,0]],p[t[:,2]]-p[t[:,0]])*n_[t[:,0]]).sum()<0: t=t[:,::-1]
    return dict(v=p,f=t,n=n_)
CFG={'bg':(1.,.5,.6),'am':(.9,.4,.3),'hp':(.6,0,0),'th':(.6,0,0),'di':(.6,0,0),'hy':(.45,0,0),'bn':(.7,0,0),'cbn':(.6,0,0),'cn':(.35,0,0)}
def fa(a):
    la,sd,g,L,alt=a;P=np.concatenate([v for v,_ in L]);V=sum(vol_(v,f)[0] for v,f in L);A=sum(vol_(v,f)[1] for v,f in L);gr=2*V/A
    if la.startswith('Hypothalamus') and V>900: sig,cl,op=1.2,1.6,1.1
    elif la.startswith('Globus'): sig,cl,op=1.1,1.,1.2
    elif la in('Thalamus','Hippocampus','Corpus amygdaloideum'): sig,cl,op=(1.5,1.2,1.) if la[0]!='H' else (1.1,.8,.8)
    else: sig,cl,op=CFG[g]
    sig=min(sig,.38*gr);op=min(op,.3*gr);H=float(np.clip(gr/5,.12,.4));o,n=cutie(P,H);U=np.zeros(n[::-1],bool)
    for v,f in L: U|=umple(v,f,o,n,H)
    for v,f in alt: U&=~umple(v,f,o,n,H)
    r=plasa(U,o,H,sig,.32 if g in('bg','am','th','hp') else .15,clos=cl if cl>H else 0,desch=op if op>H else 0);r['vol']=None;return (la,sd),r,V,vol_(r['v'],r['f'])[0]
if __name__=='__main__':
    R=[];vaz=set()
    for p in('ex','cbl2','allen','hip','sub','cbl','z','tal'):
        q=[r for r in pickle.load(open(W+f'out/b_{p}.pkl','rb')) if (r['la'],r['side']) not in vaz]
        if p in('ex','cbl2','hip'): vaz|={(r['la'],r['side']) for r in q}
        R+=[(p,r) for r in q]
    sub={(r['la'],r['side']):r for r in pickle.load(open(W+'out/b_sub.pkl','rb')) if 'f' in r};ex={(r['la'],r['side']):r for r in pickle.load(open(W+'out/b_ex.pkl','rb'))}
    J=[]
    for p,r in R:
        if r['g'] not in CFG or 'f' not in r or 'ypophysis' in r['la'] or 'hiasma' in r['la'] or 'entatus' in r['la']: continue
        k=(r['la'],r['side']);alt=[]
        if r['la'].startswith('Globus'): r=sub[k];q=ex[('Putamen',r['side'])];alt=[(np.asarray(q['v'],float),np.asarray(q['f'],np.int64))]
        v,f=np.asarray(r['v'],float),np.asarray(r['f'],np.int64)
        if vol_(v,f)[0]<3: continue
        J.append((r['la'],r['side'],r['g'],[(v,f)],alt))
    J.sort(key=lambda j:-np.prod(np.ptp(j[3][0][0],axis=0)));F={}
    with mp.Pool(4) as P:
        for k,r,a,b in P.imap_unordered(fa,J): r.pop('vol');F[k]=r;(abs(b/a-1)>.12) and print(k,'volum %.0f -> %.0f'%(a,b),len(r['f']))
    # hipofiza: cei doi lobi au o margine comuna deschisa; umplu impreuna si despart dupa cel mai apropiat lob
    from scipy.spatial import cKDTree
    from ex_cx import split,adj
    Zp=[r for p,r in R if 'ypophysis' in r['la']];v=np.concatenate([r['v'] for r in Zp]);o,n=cutie(v,.25,3);U=np.zeros(n[::-1],bool)
    lb=np.concatenate([np.full(len(r['v']),i) for i,r in enumerate(Zp)]);pt=v;t_=cKDTree(v)
    import scipy.ndimage as nd
    # corpul glandei este plin: invelitoarea convexa a lobilor, sub tija
    from scipy.spatial import ConvexHull,Delaunay
    print([(q['la'],q['v'].min(0).round(1),q['v'].max(0).round(1)) for q in Zp]);A_=np.asarray(Zp[0]['v']);B_=np.asarray(Zp[1]['v'])
    print('tija',[(round(y),np.ptp(v[np.abs(v[:,1]-y)<.8][:,0]).round(1),np.ptp(v[np.abs(v[:,1]-y)<.8][:,2]).round(1),v[np.abs(v[:,1]-y)<.8].mean(0).round(1).tolist()) for y in np.arange(v[:,1].min()+.5,v[:,1].max(),1.)])
    ys=[y for y in np.arange(v[:,1].min()+.5,v[:,1].max(),.5) if (np.abs(v[:,1]-y)<.8).sum()>4 and np.ptp(v[np.abs(v[:,1]-y)<.8][:,0])<5.5 and y>v[:,1].min()+4];yt=min(ys) if ys else v[:,1].max()
    k_,j_,i_=np.meshgrid(*[np.arange(m) for m in n[::-1]],indexing='ij');G_=np.stack([i_,j_,k_],-1).reshape(-1,3)*.25+o;D_=Delaunay(v[v[:,1]<yt]);U=(D_.find_simplex(G_)>=0).reshape(n[::-1])
    for y in np.arange(yt-.5,v[:,1].max(),.25):
        q=v[np.abs(v[:,1]-y)<.9]
        if len(q)>3: c=(q.max(0)+q.min(0))/2;U|=(np.abs(G_[:,1]-y)<=.2).reshape(U.shape)&((((G_[:,[0,2]]-c[[0,2]])/np.maximum(np.ptp(q[:,[0,2]],axis=0)/2,.8))**2).sum(1)<=1).reshape(U.shape)
    print('hipofiza mm3',U.sum()*.25**3)
    r=plasa(U,o,.25,.55,.1,ntri=5000);i=lb[t_.query(r['v'])[1]];S1=np.zeros((len(r['v']),2),np.float32);S1[np.arange(len(i)),i]=1;a=adj(len(i),r['f']);M_=sp.diags(1/np.maximum(np.asarray(a.sum(1)).ravel(),1))@a
    # hotarul dintre lobi este o suprafata neteda (patratica) potrivita pe cel mai apropiat lob
    q_=(r['v']-r['v'].mean(0))/r['v'].std(0);Q_=np.c_[np.ones(len(q_)),q_,q_**2,q_[:,[0]]*q_[:,[1]],q_[:,[1]]*q_[:,[2]]];Q_[:,1]=0;h_=Q_@np.linalg.lstsq(Q_,1.-2*i,rcond=None)[0];S1=np.c_[h_,-h_]
    V2,F2,L2=split(r['v'],r['f'],r['n'],S1.astype(np.float32),S1.argmax(1))
    for i,q in enumerate(Zp): u,ix=np.unique(F2[L2==i],return_inverse=True);F[(q['la'],q['side'])]=dict(v=V2[u,:3],f=ix.reshape(-1,3),n=unit(V2[u,3:6]));print(q['la'],len(ix)//3)
    print(len(F),sum(len(r['f']) for r in F.values()));pickle.dump(F,open(W+'out/rep_n.pkl','wb'))
