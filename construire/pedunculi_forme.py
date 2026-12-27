# Formele 3D ale pedunculului cerebral, tractului optic si capsulei interne urmeaza hotarele trasate de pedunculi.py (a cincisprezecea verificare). In zona redesenata (z MNI intre -11 si -2,5) forma este cea din eticheta
# de 0,2 mm, iar in afara ei ramane forma veche; trecerea se face treptat, pe 1,5 mm. Pedunculul era doar relieful de pe fata trunchiului (se oprea la z = -12): primeste si miezul lui plin, care urca pe sub tractul optic pana la capsula interna. Ruleaza dupa pedunculi.py si inainte de fibre_forme.py: python3 pedunculi_forme.py volum.npy -> out/rep_zzzzzz_zeb_pedunculi.pkl
import sys;VOL=sys.argv[1];PICIOR='picior' in sys.argv;import re
from fibre_forme import *
from common import ap,Ti
s0=open(W+'scripts/acord_sectiuni.py').read();N_={'__name__':'ac'};a_=sys.argv;sys.argv=['x'];exec(compile(s0[:s0.index('def una(')],'ac','exec'),N_);sys.argv=a_;ID=N_['ID'];REP='rep_zzzzzz_zeb_pedunculi';H=.25;OA=np.array([-72,-107.5,-69.])
K={'Tractus opticus':['tractus-opticus-'],'Capsula interna, crus posterius (massa alba':['capsula-interna-crus-posterius-massa-alba-'],'Capsula interna, pars retrolentiformis (massa alba':['capsula-interna-pars-retrolentiformis-massa-alba-'],
 'Capsula interna':['capsula-interna-'],'Substantia alba basalis (massa alba':['substantia-alba-basalis-massa-alba-'],'Nucleus reticularis thalami':[]} # din reticular se scoate doar marginea de langa corpul geniculat lateral
NUC=['Nucleus subthalamicus','Substantia nigra','Globus pallidus lateralis','Globus pallidus medialis','Zona incerta','Nucleus reticularis thalami','Corpus geniculatum laterale','Corpus amygdaloideum','Putamen']
def harta_ret(g,ax): # locul scos din nucleul reticular (pedunculi.py), pe grila ax
    D=np.load(W+'out/pedunculi.npz');I=D['I_'+g];q=[np.round((ax[k]-D['o_'+g][k])/.2).astype(int) for k in(2,1,0)];ok=[(a>=0)&(a<n) for a,n in zip(q,I.shape)];M=np.zeros([len(a) for a in q],bool);M[np.ix_(*ok)]=I[np.ix_(*[a[b] for a,b in zip(q,ok)])];return M
def lucru(t):
    la,l=t;g='sd'['lr'.index(l)];r=ultima(la,l,REP);P=np.asarray(r['v'],float);F=np.asarray(r['f']);A=ap(T,np.array([[(-1 if g=='s' else 1)*x,y,z] for x in(4,34) for y in(-34,-2) for z in(-12,-2)],float));lo=np.minimum(P.min(0),A.min(0));hi=np.maximum(P.max(0),A.max(0));o,n=cutie(np.stack([lo,hi]),H,5)
    U=umple(P,F,o,n,H);e=lambda m:edt_.edt(np.ascontiguousarray(m),parallel=1)*H
    # etichetele de 0,2 mm in punctele grilei (sistemul corpului -> MNI)
    zz,yy,xx=np.meshgrid(*[o[k]+H*np.arange(n[k]) for k in(2,1,0)],indexing='ij');M=ap(Ti,np.stack([xx,yy,zz],-1).reshape(-1,3));x_,y_,z_=(M[:,k].reshape(U.shape) for k in range(3));x_=np.abs(x_)
    lim=np.minimum.reduce([(z_+11.),(-2.5-z_),(x_-4.5),(33.5-x_),(y_+33.5),(-1.6-y_)]);w=np.clip(lim/1.5,0,1);ax=[np.arange(-34.,-4.,.2)+.1 if g=='s' else np.arange(4.,34.,.2)+.1,np.arange(-34.,-1.9,.2)+.1,np.arange(-12.,-1.9,.2)+.1]
    V=np.load(VOL,mmap_mode='r');L=np.asarray(V[np.ix_(*[np.round((ax[k]-OA[k])*2).astype(int) for k in(2,1,0)])]).copy();L=N_['membrane'](L,ax);nr=[i for i,k in enumerate(ID) if K[la] and k.startswith(tuple(K[la])) and k.endswith('-'+g)]
    B=np.isin(L,nr) if nr else harta_ret(g,ax);Q=[np.round((M[:,k]-ax[k][0])/.2).astype(int) for k in range(3)];ok=np.all([(Q[k]>=0)&(Q[k]<len(ax[k])) for k in range(3)],0);E=np.zeros(len(M),bool);E[ok]=B[Q[2][ok],Q[1][ok],Q[0][ok]];E=E.reshape(U.shape)
    d=lambda m:np.clip(e(m)-e(~m),-4,4);S=d(U)*(1-w)+gf(d(E),1.6)*w;R=S>0 if nr else U&~(gf(E.astype(np.float32),1.2)>.4)
    for a in NUC if nr else []:
        q=ultima(a,l,REP);v=q['inch'][0] if q.get('inch') is not None else q['v'];f=q['inch'][1] if q.get('inch') is not None else q['f'];G=umple(np.asarray(v,float),np.asarray(f),o,n,H);R&=~(G&(w>0))
    D=e(~(e(R)>.45))<=.47;R=np.where(w>0,R&D,R);k,_=label(R);c=np.bincount(k.ravel());c[0]=0;R=(c>.02*c.max())[k] if la.startswith('Substantia') else k==c.argmax()
    q=plasa(R,o,H,.35,.05,max(len(F),2500));d_=dict(v=np.asarray(q['v'],np.float32),f=np.asarray(q['f']),n=np.asarray(q['n'],np.float32),vol=round(float(R.sum()*H**3)))
    if r.get('ao') is not None: from scipy.spatial import cKDTree;d_['ao']=np.asarray(r['ao'])[cKDTree(P).query(np.asarray(d_['v'],float))[1]]
    return t,d_,f'volum {U.sum()*H**3:.0f} -> {R.sum()*H**3:.0f}, in zona {(U&(w>0)).sum()*H**3:.0f} -> {(R&(w>0)).sum()*H**3:.0f}, fete {len(F)} -> {len(d_["f"])}'
ADC=.15 # mm: cat de adanc sta fata partii pline sub relieful trunchiului, ca sa il umple fara sa iasa prin el
def sus(l): # partea de sus a pedunculului, intre relieful trunchiului si capsula interna
    def nor(p,f): p=np.asarray(p,float);c=np.cross(p[f[:,1]]-p[f[:,0]],p[f[:,2]]-p[f[:,0]]);m=np.zeros_like(p);[np.add.at(m,f[:,k],c) for k in range(3)];return m/np.maximum(np.linalg.norm(m,axis=1,keepdims=True),1e-9)
    from scipy.spatial import cKDTree
    g='sd'['lr'.index(l)];r=ultima('Basis pedunculi',l,REP);P0=np.asarray(r['v'],float);ax=[np.arange(-34.,-2.,.2)+.1 if g=='s' else np.arange(2.,34.,.2)+.1,np.arange(-34.,-1.9,.2)+.1,np.arange(-25.,-3.9,.2)+.1]
    V=np.load(VOL,mmap_mode='r');L=N_['membrane'](np.asarray(V[np.ix_(*[np.round((ax[k]-OA[k])*2).astype(int) for k in(2,1,0)])]).copy(),ax);E=L==ID.index('basis-pedunculi-'+g)
    A=ap(T,np.array([[x,y,z] for x in ax[0][[0,-1]] for y in ax[1][[0,-1]] for z in ax[2][[0,-1]]]));o,n=cutie(np.stack([A.min(0),A.max(0)]),H,2);zz,yy,xx=np.meshgrid(*[o[k]+H*np.arange(n[k]) for k in(2,1,0)],indexing='ij');X=np.stack([xx,yy,zz],-1).reshape(-1,3);M=ap(Ti,X)
    Q=[np.round((M[:,k]-ax[k][0])/.2).astype(int) for k in range(3)];ok=np.all([(Q[k]>=0)&(Q[k]<len(ax[k])) for k in range(3)],0);U=np.zeros(len(M),bool);U[ok]=E[Q[2][ok],Q[1][ok],Q[0][ok]];e=lambda m:edt_.edt(np.ascontiguousarray(m),parallel=1)*H
    from scipy.ndimage import map_coordinates as mc
    U=U.reshape(xx.shape);U=gf(np.clip(e(U)-e(~U),-4,4),1.6)>0;z_=M[:,2].reshape(U.shape);U&=z_>-21.4
    for a in NUC: # nucleii vecini raman ai lor
        q=ultima(a,l,REP);v=q['inch'][0] if q.get('inch') is not None else q['v'];f=q['inch'][1] if q.get('inch') is not None else q['f'];U&=~umple(np.asarray(v,float),np.asarray(f),o,n,H)
    # fata libera a partii pline este marginea tesutului (crus_fata.py). Sub z = -16,5 ramane cu 0,15 mm inauntrul reliefului, ca sa nu iasa prin fata trunchiului; peste z = -14,5 il acopera cu 0,1 mm, asa ca trecerea nu se vede
    K_=np.load(W+'ex/crus_sM.npz');la_=lambda D,p,c=0.:mc(D,((p-K_['o'])/float(K_['H']))[:,::-1].T,order=1,mode='constant',cval=c);sm=la_(K_['sM'],M);gm=np.stack([la_(q_,M) for q_ in np.gradient(gf(K_['sM'],1.5),float(K_['H']))][::-1],1);gm/=np.maximum(np.linalg.norm(gm,axis=1,keepdims=True),1e-6)
    pr=-ADC+(ADC+.1)*np.clip((M[:,2]+16.5)/2,0,1);u=U.ravel().copy();i=np.flatnonzero((np.abs(sm)<2)&(M[:,2]<-6)&~u&(sm>-pr));A1=ap(T,M[i]+1.2*gm[i]);k_=[np.round((A1[:,c]-o[c])/H).astype(int).clip(0,n[c]-1) for c in range(3)];u[i[U[k_[2],k_[1],k_[0]]]]=True;u&=~((sm<-pr)&(sm>-3)&(M[:,2]<-7)&(sm!=0))
    B=[(ultima(*k,REP)) for k in(('Mesencephalon','m'),('Fossa interpeduncularis','m'),('Pons','m'))]+[r];bv=np.concatenate([np.asarray(b['v'],float) for b in B]);bn=np.concatenate([nor(b['v'],np.asarray(b['f'],np.int64)) for b in B]);al_=np.arange(len(bv))<len(bv)-len(P0);lat=bn[:,1]<.4;bv,bn,al_=bv[lat],bn[lat],al_[lat];i=np.flatnonzero(u&(M[:,2]<-14.5));d,j=cKDTree(bv).query(X[i]);w=X[i]-bv[j];h=(w*bn[j]).sum(1);t=np.sqrt(np.maximum(d*d-h*h,0));u[i[(h>np.where(al_[j],-.55,pr[i]))&(t<.7)&(d<4)]]=False;U=u.reshape(U.shape)
    for a in NUC:
        q=ultima(a,l,REP);v=q['inch'][0] if q.get('inch') is not None else q['v'];f=q['inch'][1] if q.get('inch') is not None else q['f'];U&=~umple(np.asarray(v,float),np.asarray(f),o,n,H)
    D=np.where(z_>-14,e(~(e(U)>.7))<=.72,e(~(e(U)>.4))<=.42);U&=D;U=gf(U.astype(np.float32),1.6)>.48;k,_=label(U);c=np.bincount(k.ravel());c[0]=0;U=k==c.argmax();q=plasa(U,o,H,.35,.05,6000);v,f,nn=(np.asarray(q[k]) for k in 'vfn');M2=ap(Ti,np.asarray(v,float))
    # varfurile de pe fata libera se aseaza exact fata de relief: cu 0,15 mm sub el pana la z = -16,5, pe marginea tesutului (si cel putin cu 0,12 mm peste relief) de la z = -15 in sus
    Pr=ap(Ti,P0);nr=nor(P0,np.asarray(r['f'],np.int64));kr=np.flatnonzero((np.abs(la_(K_['sM'],Pr,9.))<1.2)&(nr[:,1]<.35));tr=cKDTree(Pr[kr]);sr=la_(K_['sM'],Pr[kr]);f=np.asarray(f,np.int64);E_=np.r_[f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]];import scipy.sparse as sp;MV=sp.csr_matrix((np.ones(2*len(E_)),(np.r_[E_[:,0],E_[:,1]],np.r_[E_[:,1],E_[:,0]])),(len(v),)*2);MV.data[:]=1;MV=sp.diags(1/np.maximum(np.asarray(MV.sum(1)).ravel(),1))@MV
    gK=[q_ for q_ in np.gradient(gf(K_['sM'],1.5),float(K_['H']))][::-1]
    for it in range(12):
        nv_=nor(ap(T,M2),f);s1=la_(K_['sM'],M2,9.);g1=np.stack([la_(q_,M2) for q_ in gK],1);g1/=np.maximum(np.linalg.norm(g1,axis=1,keepdims=True),1e-6);nm=nv_@T[:3,:3];nm/=np.maximum(np.linalg.norm(nm,axis=1,keepdims=True),1e-9);fl=np.clip((-(nm*g1).sum(1)-.45)/.3,0,1)*np.clip((1.9-np.abs(s1))/.6,0,1)*np.clip((-9.-M2[:,2])/2,0,1)*np.clip((M2[:,2]+16.5)/1.5,0,1)
        dr,jr=tr.query(M2,k=12);wr=np.exp(-(dr/.8)**2)+1e-12;mn=np.where(dr<1.2,sr[jr],9.).min(1);lv=(sr[jr]*wr).sum(1)/wr.sum(1);lv=np.where(dr[:,0]<3,lv,0.);hs=np.clip((M2[:,2]+16.5)/1.5,0,1);tz=(lv+ADC)*(1-hs)+np.minimum(0.,mn-.12)*hs;dp=(fl*(s1-tz))[:,None]*-g1
        for _ in range(3): dp=.5*dp+.5*(MV@dp)
        M2=M2+.7*dp
        # sub z = -15 fata urmeaza relieful trunchiului: cu 0,15 mm sub cel al pedunculului, cu cel putin 0,35 mm sub punte si fosa
        if it==0: tb=cKDTree(bv)
        x2=ap(T,M2);nv2=nor(x2,f);d2,j2=tb.query(x2,k=6);w2=np.exp(-(d2/.6)**2)+1e-12;w2/=w2.sum(1,keepdims=True);nb=(bn[j2]*w2[...,None]).sum(1);nb/=np.maximum(np.linalg.norm(nb,axis=1,keepdims=True),1e-9);h2=((x2[:,None]-bv[j2])*bn[j2]).sum(2);h2=(h2*w2).sum(1);ca=(al_[j2]*w2).sum(1);tg=-ADC-.2*ca;al2=np.clip(((nv2*nb).sum(1)-.45)/.3,0,1)*np.clip((-15.-M2[:,2])/1.,0,1)*(d2[:,0]<1.8);dh=tg-h2;dh=np.where(dh<0,dh,np.where(dh<1.3,dh,0)*(1-ca));dp=(al2*dh)[:,None]*nb
        for _ in range(3): dp=.5*dp+.5*(MV@dp)
        M2=ap(Ti,x2+.7*dp)
    v=ap(T,M2);nn=nor(v,f);gN=-np.stack([la_(q_,M2) for q_ in np.gradient(gf(K_['sM'],4.),float(K_['H']))][::-1],1);gN/=np.maximum(np.linalg.norm(gN,axis=1,keepdims=True),1e-6);gN=gN@np.linalg.inv(T[:3,:3]);gN/=np.maximum(np.linalg.norm(gN,axis=1,keepdims=True),1e-6);nn=nn*(1-fl[:,None])+gN*fl[:,None];nn/=np.maximum(np.linalg.norm(nn,axis=1,keepdims=True),1e-9);print('   fata libera fata de tinta',l,np.quantile((s1-tz)[fl>.9],[.05,.5,.95]).round(2))
    d_=dict(v=np.r_[r['v'],v].astype(np.float32),f=np.r_[r['f'],f+len(P0)],n=np.r_[r['n'],nn].astype(np.float32),ao=np.r_[r['ao'],np.full(len(v),float(np.mean(r['ao'])))].astype(np.float32),fid=r['fid'],inch=(np.asarray(v,np.float32),np.asarray(f)))
    return ('Basis pedunculi',l),d_,f'parte de sus {U.sum()*H**3:.0f} mm3, z MNI {M2[:,2].min():.1f}..{M2[:,2].max():.1f}, fete {len(f)}'
def margini_relief(R): # relieful pedunculului trecea medial peste fosa interpedunculara si lateral peste tegment: fetele sub care eticheta nu este a pedunculului trec la vecin
    import scipy.sparse as sp;V=np.load(VOL,mmap_mode='r');FO=('Fossa interpeduncularis','m');ME=('Mesencephalon','m');Q={k:dict(ultima(*k,REP)) for k in(FO,ME)}
    for l in 'lr':
        g='sd'['lr'.index(l)];r=ultima('Basis pedunculi',l,REP);P=np.asarray(r['v'],float);F=np.asarray(r['f'],np.int64);M=ap(Ti,P);c=M[F].mean(1);nb=np.asarray(r['n'],float)[F].mean(1)@T[:3,:3];nb/=np.maximum(np.linalg.norm(nb,axis=1,keepdims=True),1e-9);nr=ID.index('basis-pedunculi-'+g);w=np.zeros(len(F))
        for a in(.6,1.,1.4): q=np.round((c-a*nb-OA)*2).astype(int);w+=V[q[:,2],q[:,1],q[:,0]]!=nr
        _,iu=np.unique(P.round(2),axis=0,return_inverse=True);fu=iu.ravel()[F];ee=np.sort(np.r_[fu[:,[0,1]],fu[:,[1,2]],fu[:,[2,0]]],1);_,ej=np.unique(ee,axis=0,return_inverse=True);fi=np.tile(np.arange(len(F)),3);B=sp.csr_matrix((np.ones(len(fi)),(fi,ej.ravel())),(len(F),ej.max()+1));A=(B@B.T).tocsr();A.setdiag(0);A.data[:]=np.minimum(A.data,1);D=np.maximum(np.asarray(A.sum(1)).ravel(),1);w/=3
        for _ in range(25): w=.4*w+.6*(A@w)/D
        from scipy.spatial import cKDTree;pl=np.asarray(R['Basis pedunculi',l]['inch'][0],float);ds=cKDTree(pl).query(P[F].mean(1))[0];w=np.maximum(w,np.clip((ds-.3)/.4,0,1)) # fete fara partea plina in spatele lor
        for _ in range(6): w=.4*w+.6*(A@w)/D
        str_=w>.5
        from scipy.sparse.csgraph import connected_components as cc
        for val in(True,False): # insulele raman la bucata din jur
            i=np.flatnonzero(str_==val);_,k=cc(A[i][:,i],directed=False);b=np.bincount(k);ar=np.bincount(k,np.linalg.norm(np.cross(M[F[i,1]]-M[F[i,0]],M[F[i,2]]-M[F[i,0]]),axis=1)/2);str_[i[(ar[k]<(2 if val else .5*ar.max()))]]=not val
        med=str_&(np.abs(c[:,0])<9)&(c[:,1]>-19);lat=str_&~med;d=R['Basis pedunculi',l];n0=len(F);assert np.array_equal(np.asarray(d['f'])[:n0],F);print('relief',g,'mm2 catre fosa si mezencefal',*(round(float(np.linalg.norm(np.cross(M[F[m,1]]-M[F[m,0]],M[F[m,2]]-M[F[m,0]]),axis=1).sum()/2),1) for m in(med,lat)))
        for k,m in((FO,med),(ME,lat)):
            if m.any(): u,iv=np.unique(F[m],return_inverse=True);q=Q[k];b=len(q['v']);q.update({a:np.concatenate([np.asarray(q[a]),np.asarray(r[a])[u]]) for a in('v','n','ao') if q.get(a) is not None});q['f']=np.r_[np.asarray(q['f'],np.int64),iv.reshape(-1,3)+b]
        f=np.asarray(d['f'],np.int64);f=np.r_[f[:n0][~str_],f[n0:]];u,iv=np.unique(f,return_inverse=True)
        for a in('v','n','ao'): d[a]=np.asarray(d[a])[u]
        d['f']=iv.reshape(-1,3)
    return {k:{a:q[a] for a in('v','f','n','ao','fid') if a in q} for k,q in Q.items()}
if __name__=='__main__':
    from scipy.ndimage import gaussian_filter as gf
    if PICIOR: # numai partea plina a pedunculului, umpluta pana la punte si pana la marginea mediala (a saisprezecea verificare); restul formelor raman
        R=pickle.load(open(W+'out/'+REP+'.pkl','rb'));[ultima(a,l,REP) for a in NUC for l in 'lr']
        with Pool(2) as p:
            for t,d,m in p.imap(sus,'lr'): print(t,m,flush=True);R[t]=d
        R.update(margini_relief(R))
        pickle.dump(R,open(W+'out/'+REP+'.pkl','wb'));sys.exit()
    R={};[ultima(a,l,REP) for a in list(K)+NUC for l in 'lr']
    with Pool(4) as p:
        S_=[p.apply_async(sus,(l,)) for l in 'lr']
        for t,d,m in list(p.imap(lucru,[(a,l) for a in K for l in 'lr']))+[s_.get() for s_ in S_]: print(t,m,flush=True);R[t]=d
    pickle.dump(R,open(W+'out/'+REP+'.pkl','wb'))
