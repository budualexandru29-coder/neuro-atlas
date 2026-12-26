# Pedunculul cerebelos superior si foliile mediale ale lobulilor I-IV: suprafata puntii iesea pana la 4 mm peste folii, iar cea a lobulilor se oprea in folii. Amandoua se aseaza pe malurile santului
# intunecat dintre ele (sant_ponto.py), pe scanarea la 0,2 mm; fata dinspre ventriculul IV a pedunculului vine la peretele real. Sub fundul santului hotarul prin substanta alba ramane cel vechi.
# -> out/rep_zzzzzz_zb_punte.pkl     python3 punte_lobuli.py (dupa tectum_fata.py) ; apoi pack.py, taieturi_bs.py
import sys;_AR=sys.argv[1:];sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','proba']
from sant_ponto import *;import scipy.sparse as sp;from scipy.ndimage import map_coordinates as mc,binary_fill_holes as fill
from scipy.spatial import cKDTree;from scipy.sparse.csgraph import connected_components as cc_
r=lambda q,a,b:(lambda t:t*t*(3-2*t))(np.clip((q-a)/(b-a),0,1))
YB=[-47.5,-46,-44,-42,-40,-38,-36,-34,-32];ZB=[-27.5,-28.3,-29.8,-31,-31.4,-31.4,-29.2,-26.8,-24];ZT=[-25,-24.6,-23.4,-21.8,-19.6,-16,-10,-10,-10] # fundul santului si creasta pedunculului, citite pe planurile coronale
zb=lambda y_:np.interp(y_,YB,ZB);zt=lambda y_:np.interp(y_,YB,ZT)
def sant(p): # abscisa santului la inaltimea punctului
    i=[(p[:,2]-o[2])/H,(p[:,1]-o[1])/H];return np.where(p[:,0]<0,mc(sl,i,order=1,mode='nearest'),mc(sr,i,order=1,mode='nearest'))
dist_=lambda p:np.where(p[:,0]<0,sant(p)-p[:,0],p[:,0]-sant(p))
pl=lambda p:r(p[:,1],-46.2,-44.6)*r(-p[:,1],31.,33.)*r(p[:,2]-zb(p[:,1]),-1.,.7)*r(-p[:,2],13.5,15.)
wB=lambda p:pl(p)*r(np.abs(p[:,0]),1.6,2.6)*r(6.5-dist_(p),0,1.5)
wC=lambda p:pl(p)*r(6.5-dist_(p),0,1.5)*r(dist_(p),-2.2,-1.)*r(zt(p[:,1])+1.6-p[:,2],0,1.6)
Tt=gf(U,.6)>82;roof=np.interp(y,[-47,-46,-44,-42,-40,-38,-36.6,-36],[-26.9,-26.7,-26,-25.2,-24,-22.6,-14,-10]) # tavanul ventriculului IV
B_=(W_==1)&Tt;B_&=~((np.abs(x)<np.interp(y,[-46,-44,-42,-40,-38,-36.6],[3.,3.2,3.2,3.1,3.8,0]))&(z>roof-.4));C_=(W_==2)&Tt
def curat(M,rz=.35): # fara vase si pia: deschidere mica, apoi bucata cea mare
    q=edt(M)*H>rz;l,n_=label(q);c=np.bincount(l.ravel());c[0]=0;q=np.isin(l,np.flatnonzero(c>400));return (edt(~q)*H<=rz+.03)&M
B_=curat(B_);C_=curat(C_);sB=gf(((edt(B_)-edt(~B_))*H).astype(np.float32),1.6);sC=gf(((edt(C_)-edt(~C_))*H).astype(np.float32),1.6)
PG=np.c_[x.ravel(),y.ravel(),z.ravel()];la=lambda A_,p,ord_=1:mc(A_,((p-o)/H)[:,::-1].T,order=ord_,mode='nearest')
def norme(p,f): c=np.cross(p[f[:,1]]-p[f[:,0]],p[f[:,2]]-p[f[:,0]]);q=np.stack([np.bincount(f.ravel(),np.repeat(c[:,a],3),len(p)) for a in range(3)],1);return q/np.maximum(np.linalg.norm(q,axis=1,keepdims=True),1e-9)
def aseaza(P,sF,w0_,nume,fix=(),capat=None,relief=0): # fix: piese care raman pe loc, cu o banda de trecere de 1,5 mm
    ks=list(P);V=[ap(Ti,np.asarray(P[k]['v'],float)) for k in ks];cu=np.cumsum([0]+[len(v) for v in V]);A=np.concatenate(V);F=np.concatenate([np.asarray(P[k]['f'],np.int64)+a for k,a in zip(ks,cu)])
    e_=cKDTree(A).query_pairs(.03,output_type='ndarray');nu_,iv=cc_(sp.coo_matrix((np.ones(len(e_)),(e_[:,0],e_[:,1])),(len(A),)*2),directed=False);u=np.stack([np.bincount(iv,A[:,c],nu_) for c in range(3)],1)/np.bincount(iv,minlength=nu_)[:,None];FU=iv[F];E=np.r_[FU[:,[0,1]],FU[:,[1,2]],FU[:,[2,0]]];M=sp.csr_matrix((np.ones(len(E)*2),(np.r_[E[:,0],E[:,1]],np.r_[E[:,1],E[:,0]])),(len(u),)*2);M.data[:]=1;M=sp.diags(1/np.maximum(np.asarray(M.sum(1)).ravel(),1))@M
    kf=cKDTree(np.concatenate([V[ks.index(k)] for k in fix])) if fix else None;w_=(lambda p:w0_(p)*r(kf.query(p,distance_upper_bound=2.)[0].clip(0,2),.1,1.5)) if fix else w0_
    N=norme(u,FU);N0=np.concatenate([np.asarray(P[k]['n'],float) for k in ks])@T[:3,:3];nm=np.stack([np.bincount(iv,N0[:,a],len(u)) for a in range(3)],1);N*=np.where(np.einsum('ij,ij->i',N,nm)<0,-1,1)[:,None] # normalele din fisier sunt spre exterior
    if relief: # santurile vechi raman ca un relief mic sub marginea reala
        v_=u.copy()
        for _ in range(14): v_=.5*v_+.5*(M@v_)
        h_=np.einsum('ij,ij->i',v_-u,N)
        for _ in range(3): h_=.5*h_+.5*(M@h_)
        h_=np.clip(h_*1.6,0,relief);a=np.flatnonzero(np.abs(sF.ravel())<4);d_,j_=cKDTree(u).query(PG[a],k=4);pw=1/(d_+.1)**2;sF=sF.copy();sF.ravel()[a]-=((h_[j_]*pw).sum(1)/pw.sum(1)*r(-d_[:,0],-3.,-1.5)).astype(np.float32)
    w=w_(u);z_=np.flatnonzero(cKDTree(u[w>0]).query(u,distance_upper_bound=8.)[0]<8.);kd=cKDTree(u[z_]);wg=w_(PG).astype(np.float32);dv=np.sign(sF.ravel())*4;a=np.flatnonzero(np.abs(sF.ravel())<5.5);d_,j_=kd.query(PG[a],k=6);j_=z_[j_];pw=1/(d_+.15)**2;dv[a]=((np.einsum('ijk,ijk->ij',u[j_]-PG[a][:,None],N[j_])*pw).sum(1)/pw.sum(1)).clip(-4,4)
    phi=gf((wg*sF.ravel()+(1-wg)*dv).reshape(sF.shape).astype(np.float32),.8);gr=[g.astype(np.float32) for g in np.gradient(phi,H)]
    def gd(p): g_=np.stack([la(gr[2-c],p) for c in range(3)],1);return g_/np.maximum(np.linalg.norm(g_,axis=1,keepdims=True),.25)
    ac=np.flatnonzero(w>0);aa=np.clip(w*3,0,1)[ac][:,None];Ms=M[ac];q=u.copy()
    for it in range(500):
        g_=gd(q[ac]);t_=Ms@q-q[ac];t_-=g_*np.einsum('ij,ij->i',t_,g_)[:,None];q[ac]+=aa*(.5*t_-g_*np.clip(la(phi,q[ac]),-.15,.15)[:,None]*.7)
    for it in range(20): q[ac]+=aa*(.5 if it%2==0 else -.52)*(Ms@q-q[ac])
    for it in range(4): q[ac]-=aa*gd(q[ac])*np.clip(la(phi,q[ac]),-.2,.2)[:,None]*.6
    # zona de trecere spre suprafata veche si capatul din spate al pedunculului (taiat in substanta alba) nu au o margine pe scanare: aici forma este doar neteda
    tr=np.clip(1-np.abs(w-.45)/.45,0,1)*(w>0);tr=np.maximum(tr,capat(q)*(w>0)) if capat else tr;vs=M@tr;tr=np.clip(1.5*np.maximum(tr,vs),0,1)[:,None]*(np.minimum(w,1-0*w)>0)[:,None];a2=np.flatnonzero(tr[:,0]>0);M2=M[a2]
    for it in range(60): q[a2]+=tr[a2]*(.5 if it%2==0 else -.505)*(M2@q-q[a2])
    # cute: muchii cu unghi ascutit intre fete vecine, ramase din deplasare; varfurile din jur se netezesc pana dispar
    e3=np.sort(E,axis=1);fi=np.tile(np.arange(len(FU)),3);o3=np.lexsort((e3[:,1],e3[:,0]));e4=e3[o3];d_=np.flatnonzero((e4[1:]==e4[:-1]).all(1));mu=e4[d_];f1,f2=fi[o3][d_],fi[o3][d_+1];vv=np.zeros(len(u),bool);vv[ac]=True;ma=vv[mu].any(1);mu,f1,f2=mu[ma],f1[ma],f2[ma]
    def cute(p): c=np.cross(p[FU[:,1]]-p[FU[:,0]],p[FU[:,2]]-p[FU[:,0]]);c/=np.maximum(np.linalg.norm(c,axis=1,keepdims=True),1e-12);return np.einsum('ij,ij->i',c[f1],c[f2])<.1
    c0_=cute(u);n_c=[int(c0_.sum()),int((cute(q)&~c0_).sum())] # cele vechi sunt pe cusaturile dintre piese, unde fetele se suprapun
    for it in range(60):
        k_=cute(q)&~c0_
        if not k_.any(): break
        m_=np.zeros(len(u));m_[mu[k_].ravel()]=1
        for _ in range(3): m_=np.maximum(m_,M@m_)
        m_=np.clip(m_*3,0,1)*vv;a2=np.flatnonzero(m_>0);M2=M[a2]
        for _ in range(6): q[a2]+=m_[a2][:,None]*.5*(M2@q-q[a2])
    print(nume,'muchii ascutite: vechi, dupa asezare, dupa netezire',n_c,int((cute(q)&~c0_).sum()),'pasi',it)
    k_=w>.9;print(nume,'varfuri',len(u),'miscate',len(ac),'abaterea de la tinta inainte',np.quantile(np.abs(la(sF,u[k_])),[.5,.9,1]).round(2),'dupa',np.quantile(np.abs(la(sF,q[k_])),[.5,.9,1]).round(2),'deplasare',np.quantile(np.linalg.norm(q-u,axis=1)[k_],[.5,.9,1]).round(2))
    fn=np.cross(q[FU[:,1]]-q[FU[:,0]],q[FU[:,2]]-q[FU[:,0]]);fo=np.cross(u[FU[:,1]]-u[FU[:,0]],u[FU[:,2]]-u[FU[:,0]]);fm=(w[FU]>.05).any(1);cs=np.einsum('ij,ij->i',fn,gd(q[FU].mean(1)));c0=np.einsum('ij,ij->i',fo,N[FU].mean(1));print('   fete intoarse',int(((cs*np.sign(c0))[fm]>0).sum()),'sau',int(((cs*np.sign(c0))[fm]<0).sum()),'din',int(fm.sum()))
    return dict(sF=sF,ks=ks,cu=cu,iv=iv,FU=FU,u=u,q=q,w=w,M=M,N=N,phi=phi,V=V,ph0=gf(dv.reshape(sF.shape).astype(np.float32),.8))
def scrie(R,P,G,sF):
    q,u,iv,FU=G['q'],G['u'],G['iv'],G['FU'];NN=norme(ap(T,q),FU);n0=np.concatenate([np.asarray(P[k]['n'],float) for k in G['ks']]);n1=NN[iv];NV=norme(ap(T,u),FU)[iv];cz=np.einsum('ij,ij->i',n0,NV);sg_=np.sign(np.median(cz));print('   varfuri cu normala potrivnica fata de sensul triunghiurilor',int((cz*sg_<-.2).sum()),'din',len(cz));s_=np.full(len(n1),sg_);n1=n1*s_[:,None];dz=np.linalg.norm(q-u,axis=1);mv=(dz>1e-4).astype(float)
    for _ in range(2): mv=np.maximum(mv,G['M']@mv>0) # si vecinii celor mutati, altfel muchia zonei iese zimtata
    t_=np.clip(dz/.3,0,1)
    for _ in range(6): t_=.5*t_+.5*(G['M']@t_)
    mv=(mv>0)[iv];t_=t_[iv][:,None];n1=t_*n1+(1-t_)*(n0+n1-NV*sg_);n1/=np.maximum(np.linalg.norm(n1,axis=1,keepdims=True),1e-9)
    # umbra: se adauga la cea veche doar diferenta dintre forma noua si cea veche, altfel zona mutata iese ca o pata mai deschisa
    def umb_(F_,p):
        Im=(F_>0).astype(np.float32);n_=norme(p,FU);n_*=np.sign(np.einsum('ij,ij->',norme(u,FU),G['N']));oc=lambda s2,d_:mc(gf(Im,s2/H),((p+n_*d_-o)/H)[:,::-1].T,order=1,mode='nearest');return np.clip((oc(.7,.45)-.30)*1.5,0,1)*.45+np.clip((oc(1.7,1.1)-.36)*1.4,0,1)*.45
    du=umb_(G['ph0'],u)-umb_(G['phi'],q) if np.ndim(G['phi']) else np.zeros(len(u)); # relieful mutat intreg isi pastreaza umbra
    du*=np.clip(G['w']*3,0,1)
    for _ in range(4): du=.5*du+.5*(G['M']@du)
    du=du[iv]
    for k,a,b in zip(G['ks'],G['cu'][:-1],G['cu'][1:]):
        if not mv[a:b].any() or np.linalg.norm(ap(T,q[iv[a:b]])-np.asarray(P[k]['v'],float),axis=1).max()<.04: print('   neatins',k);continue
        p=ap(T,q[iv[a:b]]);v0=np.asarray(P[k]['v'],np.float32).copy();v0[mv[a:b]]=p[mv[a:b]];y_=np.asarray(P[k]['n'],np.float32).copy();y_[mv[a:b]]=n1[a:b][mv[a:b]];x_=dict(P[k],v=v0,n=y_);
        if P[k].get('ao') is not None: x_['ao']=(np.asarray(P[k]['ao'],float)+du[a:b]).clip(.08,1).astype(np.float32)
        R[k]=x_;print('  ',k[0],k[1],'mutat cel mult',np.linalg.norm(p-np.asarray(P[k]['v'],float),axis=1).max().round(2),'mm')
if __name__=='__main__':
    R={};D=pickle.load(open(W+'out/rep_zr.pkl','rb'));TF=pickle.load(open(W+'out/rep_zzzzzz_z_tectfata.pkl','rb'));PB={k:dict(TF[k]) for k in(('Mesencephalon','m'),('Pons','m'),('Lamina tecti mesencephali','m'))}
    for q_ in D['noi']:
        if q_['la'] in('Area vestibularis','Eminentia medialis','Colliculus facialis'): PB[(q_['la'],q_.get('side',q_.get('s','m')))]=q_
    print(list(PB));GB=aseaza(PB,sB,wB,'trunchi',[('Mesencephalon','m'),('Lamina tecti mesencephali','m'),('Eminentia medialis','l'),('Eminentia medialis','r')],lambda q:r(-q[:,1],42.8,43.8));scrie(R,PB,GB,sB)
    CB=pickle.load(open(W+'out/rep_zzz_cerebel.pkl','rb'));alb=pickle.load(open(W+'out/cbl_alb.pkl','rb'));PC={k:CB[k] for k in CB if k[0] in('Lobuli I-IV cerebelli','Lobulus V cerebelli')};MD=('Corpus medullare cerebelli, arbor vitae','m');na=len(alb['v']);PC[('alb','m')]=dict(v=alb['v'],f=alb['f'],n=alb['n'],ao=alb.get('ao'))
    GC=aseaza(PC,sC,wC,'cerebel',(),lambda q:r(-dist_(q),.2,.8));RC={};scrie(RC,PC,GC,sC)
    if 'proba' in _AR: pickle.dump(dict(GB=GB,GC=GC,PC=PC),open('/tmp/f/pl.pkl','wb'))
    # hotarul dintre scoarta lobulilor I-IV si fata alba a pedunculilor: fundul santului (inainte trecea prin mijlocul foliilor, cu limbi inegale)
    q=GC['q'];KL=[('Lobuli I-IV cerebelli','l'),('Lobuli I-IV cerebelli','r')];AL=('alb','m');cu=GC['cu'];iv=GC['iv'];ks=GC['ks'];LF=np.concatenate([np.full(len(PC[k]['f']),i) for i,k in enumerate(ks)]);FU=GC['FU'];il=[ks.index(k) for k in KL];ia_=ks.index(AL)
    dq=dist_(q);om=r(q[:,1],-46.2,-44.8)*r(-q[:,1],33,35)*r(dq,-2.,-1.)*r(5.5-dq,0,1.)*r(q[:,2]-zb(q[:,1]),-4.,-2.5)*r(-q[:,2],14.5,16)
    v_l=np.zeros(len(q),bool);v_a=v_l.copy();v_l[FU[np.isin(LF,il)].ravel()]=True;v_a[FU[LF==ia_].ravel()]=True;so=v_l*1.-v_a*1.;sn=np.tanh((q[:,2]-zb(q[:,1])-.1)/.7);sc=so*(1-om)+sn*om;sc[om==0]=so[om==0]
    for _ in range(14): t_=GC['M']@sc;sc=np.where(om>.5,.5*sc+.5*t_,sc)
    sub=(om[FU]>0).any(1)&np.isin(LF,il+[ia_]);print('fete reimpartite',int(sub.sum()))
    ao=np.zeros(len(q));no=np.zeros((len(q),3));ct=np.zeros(len(q));
    for k,a in zip(ks,cu[:-1]): d_=RC.get(k,PC[k]);j=iv[a:a+len(PC[k]['v'])];ao[j]=np.asarray(d_['ao'],float);no[j]=np.asarray(d_['n'],float)
    AT=np.c_[ap(T,q),no,ao];f=FU[sub];s3=sc[f];ch={};nv=[];Fl=[];Fa=[]
    def mij(i,j):
        a,b=min(i,j),max(i,j)
        if (a,b) not in ch: t_=np.clip(sc[a]/(sc[a]-sc[b]),.05,.95);ch[a,b]=len(q)+len(nv);nv.append(AT[a]*(1-t_)+AT[b]*t_)
        return ch[a,b]
    for t,s_ in zip(f,s3):
        if (s_>=0).all() or (s_<=0).all(): (Fl if s_.sum()>0 else Fa).append(list(t));continue
        for sg,dst in((1,Fl),(-1,Fa)):
            po=[]
            for i in range(3):
                a,b=t[i],t[(i+1)%3];x_,y_=sg*s_[i],sg*s_[(i+1)%3]
                if x_>=0: po.append(a)
                if x_*y_<0: po.append(mij(a,b))
            for i in range(1,len(po)-1): dst.append([po[0],po[i],po[i+1]])
    AT=np.r_[AT,np.array(nv)] if nv else AT;Fl=np.array(Fl);Fa=np.array(Fa);px=np.r_[q[:,0],ap(Ti,AT[len(q):,:3])[:,0]] if nv else q[:,0];st=px[Fl].mean(1)<0;print('scoarta',len(Fl),'alb',len(Fa),'varfuri noi pe hotar',len(nv))
    limv=np.zeros(len(AT),bool)
    for k,a in zip(ks,cu[:-1]):
        if PC[k].get('lim') is not None: limv[iv[a:a+len(PC[k]['v'])][np.asarray(PC[k]['lim'],bool)]]=True
    def piesa(F_): g,i=np.unique(F_,return_inverse=True);n_=AT[g,3:6];return dict(v=AT[g,:3].astype(np.float32),f=i.reshape(-1,3),n=(n_/np.maximum(np.linalg.norm(n_,axis=1,keepdims=True),1e-9)).astype(np.float32),ao=np.clip(AT[g,6],.05,1).astype(np.float32),lim=limv[g])
    for k,i,e in((KL[0],il[0],Fl[st]),(KL[1],il[1],Fl[~st]),(AL,ia_,Fa)): RC[k]=piesa(np.r_[FU[(LF==i)&~sub],e]);print('  ',k,len(PC[k]['v']),'->',len(RC[k]['v']))
    cm=CB[MD];n0=len(cm['v'])-na;al2=RC.pop(AL);f0=np.asarray(cm['f'],np.int64);f0=f0[(f0<n0).all(1)];R[MD]=dict(cm,v=np.r_[cm['v'][:n0],al2['v']],f=np.r_[f0,al2['f']+n0],n=np.r_[cm['n'][:n0],al2['n']],ao=None);pickle.dump(al2,open(W+'out/cbl_alb2.pkl','wb'));R.update(RC)
    # aceeasi deplasare pentru suprafata inchisa a cerebelului, din care se fac fetele de taietura
    z=dict(np.load(W+'ex/cbl3.npz'));P3=z['v'].astype(float);d_,j_=cKDTree(GC['u']).query(P3,k=4);pw=1/(d_+.02)**2;dp=((GC['q']-GC['u'])[j_]*pw[...,None]).sum(1)/pw.sum(1,keepdims=True)*r(1.5-d_[:,:1],0,1.);z['v']=(P3+dp).astype(z['v'].dtype);np.savez(W+'ex/cbl3_punte.npz',**z);print('suprafata inchisa: varfuri mutate',int((np.linalg.norm(dp,axis=1)>.05).sum()),'din',len(P3))
    pickle.dump(R,open(W+'out/rep_zzzzzz_zb_punte.pkl','wb'));print(list(R))
