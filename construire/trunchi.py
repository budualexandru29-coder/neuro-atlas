# Netezeste structurile ramase cu forme aspre: nucleii trunchiului si ai cerebelului, chiasma, plexul coroid, muschii ochiului, masele de substanta alba. Porneste de la datele din ATLAS -> out/rep_zt_*.pkl (aplicate de pack.py dupa rep_zs)
# ATLAS=/home/user/w/ex/atlas1/ python3 trunchi.py nuclei|vase|alba-s|alba-d
import sys,os,re,pickle;sys.path.insert(0,'/home/user/w/scripts');CE=sys.argv[1]
import neted
from neted import *
from citire import S as SS,ia
SI={'s':'l','d':'r'}
def cheie(s): return s['la'].replace(')',''),SI.get(s['s'],'m')
def grila(PF,h,pad=4): P=np.concatenate([p for p,_ in PF]);o=P.min(0)-pad;n=np.ceil((P.max(0)+pad-o)/h).astype(int);n+=n%2;return o,n,[umple(p,f,o,n,h) for p,f in PF]
def bucati(M,prag=.04): l,_=label(M,np.ones((3,3,3)));c=np.bincount(l.ravel());c[0]=0;return (c>prag*c.max())[l]
def inchide(M,r): return ~(E(~(E(~M)<=r))<=r)|M if 0 else (E(E(~M)<=r)>r)|M
R={};COT=1355
def pune(s,phi,o,pas=2,**k): r=intreg(phi,o,pas);R[cheie(s)]=dict(v=r['v'],f=r['f'],n=r['n'],vol=s.get('vol') or r['vol'],**k)
if CE=='nuclei':
    # (tipar, inchidere mm, netezire mm, treceri, pas de grila mm)
    REG=[('nuclei-pontis',1.1,1.0,2,.25),('nucleus-olivaris-inferior',.2,.36,1,.16),('nucleus-dentatus',.3,.5,2,.2),('nucleus-(emboliformis|globosus|fastigii)',0,.8,1,.2),('chiasma-opticum',.5,.95,2,.2),
     ('formatio-reticularis|nucleus-tegmentalis|nuclei-parabrach|area-(pretect|tegmentalis)|colliculus-(inf|sup)|substantia-grisea-centralis',0,.95,2,.2),('nucleus-raphes',0,.8,1,.2),('nucleus-(gracilis|cuneatus)',0,.6,2,.16),('locus-coer|nucleus-olivaris-superior',0,.4,2,.12),
     ('nucleus-cochlearis|nuclei-vestib',0,.5,2,.14),('musculus-(rectus|obliquus|levator)',.9,.5,2,.22),('plexus-choroideus',0,.5,1,.2),('fornix$',.8,1.1,2,.25)]
    for s in SS:
        if s.get('ln') or s['g'] not in('bn','cbn','cn','di','ey','ve','wa'): continue
        for t,inc,sg,it,hh in REG:
            if not re.match(t,s['id']): continue
            neted.h=hh;P,f=ia(s);o,n,(M,)=grila([(P,f)],hh);v0=M.sum()*hh**3
            if inc: M=inchide(M,inc)
            M=bucati(M);phi=net(M,sg,it)
            if s['id'].startswith('plexus'): # vilozitati: relief marunt, orientativ
                g=np.random.default_rng(3).normal(size=phi.shape).astype(np.float32);z=gf(g,.42/hh);z/=z.std();phi=phi+.1+.33*np.clip(z,-1.6,1.6)*np.clip(1.5+phi,0,1);phi=gf(phi,.12/hh)
            pune(s,phi,o,1 if s['id'].startswith(('plexus','nucleus-oliv')) else 2);say(s['id'],round(v0),round((phi>0).sum()*hh**3),len(R[cheie(s)]['f']));break
    # nervul vag stang: cotul in unghi drept din modelul de referinta, dinaintea radacinii plamanului, devine o curba lina; varfurile urmeaza axa netezita
    from scipy.sparse import coo_matrix;from scipy.spatial import cKDTree;from scipy.sparse.csgraph import dijkstra
    from scipy.ndimage import gaussian_filter1d as g1
    s=next(s for s in SS if s['id']=='nervus-vagus-x-s');P,f=ia(s);e=np.r_[f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]];w=np.linalg.norm(P[e[:,0]]-P[e[:,1]],axis=1)+1e-6;G=coo_matrix((w,(e[:,0],e[:,1])),shape=(len(P),)*2).tocsr()
    m=np.abs(P[:,1]-COT)<70;q=np.where(m)[0];a=q[P[q][:,1].argmax()];pr=cKDTree(P[q]).query_pairs(5,output_type='ndarray');L=G+coo_matrix((np.linalg.norm(P[q[pr[:,0]]]-P[q[pr[:,1]]],axis=1)+1e-6,(q[pr[:,0]],q[pr[:,1]])),shape=G.shape).tocsr();G=L;d=np.full(len(P),np.inf);d[q]=dijkstra(G[q][:,q],directed=False,indices=int(np.searchsorted(q,a)));r=np.isfinite(d);say('vag',P[a].round(),r.sum(),m.sum());b=(d[r]/1.5).astype(int);B=np.arange(b.max()+1);N=np.bincount(b,minlength=len(B));C=np.stack([np.bincount(b,P[r][:,k],len(B))/np.maximum(N,1) for k in range(3)],1);C=np.stack([np.interp(B,B[N>0],C[N>0,k]) for k in range(3)],1)
    Cs=g1(C,9,axis=0,mode='nearest');t=np.clip(np.minimum(B,B[-1]-B)/14,0,1)[:,None];D=(Cs-C)*t;say('mutare maxima',np.linalg.norm(D,axis=1).max().round(1),[tuple(c.round().astype(int).tolist()) for c in C[::8]]);x=d[r]/1.5-.5;P=P.copy();P[r]+=np.stack([np.interp(x,B,D[:,k]) for k in range(3)],1)
    c=np.cross(P[f[:,1]]-P[f[:,0]],P[f[:,2]]-P[f[:,0]]);n_=np.zeros_like(P);[np.add.at(n_,f[:,k],c) for k in range(3)];R[cheie(s)]=dict(v=P,f=f,n=un(n_))
elif CE=='vase': # vasele din jurul trunchiului: vin din alt set de date decat trunchiul, asa ca unele intra in punte. Fiecare se muta exact cat sa stea pe suprafata, intre trunchi si oasele bazei
    neted.h=hh=.5;SK=[ia(s) for s in SS if s['g']=='sk' or s['id']=='atlas'];PF=[ia(s) for s in SS if s['g']=='bs'];P0=np.concatenate([p for p,_ in PF]);o=np.array([-48.,1548.,-78.]);n=np.array([192,160,220])
    k=np.cumsum([0]+[len(p) for p,_ in PF]);M=umple(P0,np.concatenate([f+a for (_,f),a in zip(PF,k)]),o,n,hh);M=E(~M)<=2;M=E(M)>2 # tot trunchiul ca o singura suprafata, cu crapaturile inchise
    from scipy.ndimage import binary_fill_holes
    M=np.stack([binary_fill_holes(m) for m in M]);OS=np.zeros_like(M)
    for p,f in SK: OS|=umple(p,f,o,n,hh)
    ds=lambda m:gf(np.where(m,.25-E(m),E(~m)-.25).astype(np.float32),.5/hh);D,DO=ds(M),ds(OS);F_=np.minimum(D,DO);GR=np.stack(np.gradient(F_),0)
    la=lambda A,P:mc(A,((P-o)/hh).T[::-1],order=1,mode='nearest')
    AR=[(s,*ia(s)) for s in SS if s['g']=='ar' and re.match('arteria-(basilaris|vertebralis|superior-cer|inferior-|spinalis-(ant|post)|cerebri-post|communicans-post)|rami-pontini',s['id'])]
    P=np.concatenate([a[1] for a in AR]);lim=np.cumsum([0]+[len(a[1]) for a in AR]);din=((P>o+1)&(P<o+n*hh-1)).all(1);jos=np.clip((P[:,1]-1556)/8,0,1);t=KD(P);im=np.zeros_like(P);d0=np.where(din,la(D,P),99)
    V1=t.query_ball_point(P,1.7);V2=t.query_ball_point(P,3.5)
    # Jonctiunea vertebrobazilara: o deplasare comuna inainte, pe niveluri, cea mai mica pentru care linia mediana iese din punte, stinsa spre spate
    ax=np.concatenate([np.full(len(a[1]),bool(re.match('arteria-(basilaris|vertebralis)',a[0]['id']))) for a in AR])&din&(np.abs(P[:,0])<4)&(P[:,1]>1575);PA=P[ax];z=np.zeros(len(PA))
    for tz in np.arange(9,-.1,-.25): z=np.where(la(D,PA+[0,0,tz])>.25,tz,z)
    Y=np.arange(1560,1630);pr=np.array([np.percentile(z[abs(PA[:,1]-y)<1.2],90) if (abs(PA[:,1]-y)<1.2).any() else 0 for y in Y]);say('deplasare pe niveluri',dict(zip(Y[14::3].tolist(),pr[14::3].round(1).tolist())))
    pr=gf(pr,1.6);im[:,2]=np.interp(P[:,1],Y,pr,0,0)*np.clip((P[:,2]+34)/13,0,1)
    for _ in range(40): # apoi corecturi mici; vasele se muta impreuna, ca legaturile dintre ele sa ramana si tubul sa nu se turteasca
        Q=P+im;lip=np.clip(.25-np.where(din,la(F_,Q),99),0,1.)*jos
        if lip.max()<.05: break
        v=un(np.stack([la(GR[2-k],Q) for k in range(3)],1))*lip[:,None];w=np.array([v[q[np.argmax(lip[q])]] for q in map(np.asarray,V1)]);im+=np.array([w[q].mean(0) for q in V2])
    im=np.array([im[q].mean(0) for q in V2]);P=P+im;d1=np.where(din,la(D,P),99);dO=np.where(din,la(DO,P),99);say('ramase in trunchi',(d1<-.4).sum(),'in os',(dO<-.4).sum())
    def scrie(s,q,f): c=np.cross(q[f[:,1]]-q[f[:,0]],q[f[:,2]]-q[f[:,0]]);n1=np.zeros_like(q);[np.add.at(n1,f[:,k],c) for k in range(3)];R[cheie(s)]=dict(v=q,f=f,n=un(n1))
    for (s,p0,f),a,b in zip(AR,lim,lim[1:]):
        m=np.linalg.norm(im[a:b],axis=1).max();q=P[a:b]
        if m<.02: continue
        scrie(s,q,f);say(s['id'],'trunchi',round(float(d0[a:b].min()),1),'->',round(float(d1[a:b].min()),1),'os',round(float(dO[a:b].min()),1),'mutat',round(float(m),1))
    # Plexul venos bazilar sta pe clivus, intre os si artera bazilara: foaia lui se subtiaza si se aseaza pe fata osului; capetele care intra in sinusurile vecine raman pe loc
    s=next(s for s in SS if s['id']=='plexus-venosus-basilaris');p,f=ia(s);yy=np.arange(1580,1612.);xx=np.arange(-14,14.1);fo=np.full((len(yy),len(xx)),np.nan)
    for i,y in enumerate(yy):
        for j,x in enumerate(xx):
            c=OS[:,int((y-o[1])/hh),int((x-o[0])/hh)];w=np.flatnonzero(c)*hh+o[2];w=w[(w>-4)&(w<14)]
            if len(w): fo[i,j]=w.min()
    bun=np.isfinite(fo);ii=DT(~bun,return_distances=False,return_indices=True);fo=gf(fo[tuple(ii)],1.2);cl=lambda q:mc(fo,np.stack([q[:,1]-1580,q[:,0]+14]),order=1,mode='nearest')
    foaie=np.clip((6.2-np.abs(p[:,0]))/1.2,0,1)*np.clip((p[:,1]-1587.5)/2,0,1)*np.clip((1602.5-p[:,1])/2,0,1);zm=cl(p)-1.3;C0=p[foaie>.9];zc=np.median(C0[:,2]);say('plex: mijloc z',round(float(zc),1),'clivus',round(float(np.median(cl(C0))),1))
    tz=zm+np.clip((p[:,2]-zc)*.3,-.8,.8)-p[:,2];tp=KD(p);im=np.zeros(len(p));w=foaie>.6;fix=(p[:,1]>1604.2)|(p[:,1]<1588.2)&(np.abs(p[:,0])>7.5);im[w]=tz[w];V=tp.query_ball_point(p,1.6)
    for _ in range(150): # deplasarea se stinge lin pe tuburile de legatura
        im=np.array([im[q].mean() for q in V]);im[w]=tz[w];im[fix]=0
    q=p.copy();q[:,2]+=im;scrie(s,q,f);R[cheie(s)]['fid']='R';say('plex: in trunchi',round(float(la(D,q).min()),1),'os',round(float(la(DO,q).min()),1),'z',q[:,2].min().round(1),q[:,2].max().round(1))
else: # masele adanci de substanta alba, fiecare netezita separat; cele lobare urmeaza girusurile si raman cum sunt
    sd=CE[-1];neted.h=.5;from rep_n import vol_
    for s in SS:
        if s['g']!='wm' or s['s']!=sd or not s['id'].endswith('massa-alba-'+sd) or re.match('substantia-alba-(lobi|insul)',s['id']): continue
        P,f=ia(s);o,n,(M,)=grila([(P,f)],.5,5);v0=abs(vol_(P,f)[0]);v1=M.sum()*.125
        if abs(v1/v0-1)>.15: say('forma deschisa, ramane',s['id'],round(v0),round(v1));continue
        sub=re.match('capsula-ext|uncin|fasciculus-unc|tapetum|corpus-call|cingul',s['id']);M=bucati(inchide(M,1.2),.08);phi=net(M,1. if sub else 1.6,2);pune(s,phi,o,2);say(s['id'],round(v0),round((phi>0).sum()*.125),len(R[cheie(s)]['f']))
pickle.dump(R,open(W+f'out/rep_zt_{CE}.pkl','wb'));say('gata',len(R))
