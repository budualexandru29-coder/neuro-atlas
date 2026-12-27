# Pedunculul cerebral dintr-o singura bucata (a saptesprezecea verificare). Pana acum era relieful vechi, o placa de pe fata trunchiului, peste partea plina (pedunculi_forme.py): intre ele se vedea o treapta, iar fetele
# trecute la fosa interpedunculara si la mezencefal aveau marginea zimtata. Aici fata partii pline se aseaza exact pe locul reliefului, relieful dispare, iar ce ramane in afara pedunculului se taie neted, pe o curba, si trece
# la fosa (medial) si la mezencefal (lateral). La urma, normalele se egalizeaza pe 3,5 mm de o parte si de alta a liniei, ca lumina sa treaca lin. Relieful vechi ramane in out/relief_peduncul.pkl, pentru fata de taietura (taieturi_bs.py).
# Ruleaza dupa forme_pline.py: python3 cusatura.py -> out/rep_zzzzzz_zk_cusatura.pkl
import sys,pickle,numpy as np;sys.argv=['x','proba']
from fibre_forme import ultima,W
from common import ap,Ti,T as T_MNI
from scipy.spatial import cKDTree as KD
import scipy.sparse as sp
REP='rep_zzzzzz_zk_cusatura';PLINE='rep_zzzzzz_zeb_pedunculi';RAZA,SIG=3.5,1.1;SUS=.04
un=lambda a:a/np.maximum(np.linalg.norm(a,axis=1,keepdims=True),1e-9)
def arii(p,f): a=np.linalg.norm(np.cross(p[f[:,1]]-p[f[:,0]],p[f[:,2]]-p[f[:,0]]),axis=1)/6;m=np.zeros(len(p));[np.add.at(m,f[:,k],a) for k in range(3)];return m
def fata(p,f): c=np.cross(p[f[:,1]]-p[f[:,0]],p[f[:,2]]-p[f[:,0]]);m=np.zeros_like(p);[np.add.at(m,f[:,k],c) for k in range(3)];return un(m)
def vecini(n,f): e=np.r_[f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]];A=sp.csr_matrix((np.ones(2*len(e)),(np.r_[e[:,0],e[:,1]],np.r_[e[:,1],e[:,0]])),(n,n));A.data[:]=1;return sp.diags(1/np.maximum(np.asarray(A.sum(1)).ravel(),1))@A
def afara(x,b,nb,t): # distanta cu semn fata de suprafata b, ca medie pe varfurile apropiate
    d,j=t.query(x,k=6);w=np.exp(-(d/.6)**2)+1e-12;w/=w.sum(1,keepdims=True);return (((x[:,None]-b[j])*nb[j]).sum(2)*w).sum(1),d[:,0]
def taie(r,phi): # partea unei suprafete unde phi > 0, taiata prin triunghiuri, cu varfuri noi pe linia phi = 0
    f=np.asarray(r['f'],np.int64);A={k:np.asarray(r[k],float) for k in('v','n','ao') if r.get(k) is not None};noi=[];m={};n0=len(phi)
    def pe(a,b):
        k=(min(a,b),max(a,b))
        if k not in m: t=phi[k[0]]/(phi[k[0]]-phi[k[1]]);m[k]=n0+len(noi);noi.append((k[0],k[1],t))
        return m[k]
    F=[]
    for t in f:
        s=phi[t]>0;c=s.sum()
        if c==3: F.append(t)
        elif c==1: i=int(np.argmax(s));a,b,d=t[i],t[(i+1)%3],t[(i+2)%3];F.append((a,pe(a,b),pe(a,d)))
        elif c==2: i=int(np.argmin(s));a,b,d=t[i],t[(i+1)%3],t[(i+2)%3];p,q=pe(a,b),pe(a,d);F+=[(b,d,p),(d,q,p)]
    F=np.array(F,np.int64).reshape(-1,3)
    if noi: a,b,t=(np.array(x) for x in zip(*noi));A={k:np.concatenate([x,x[a]*(1-(t if x.ndim==1 else t[:,None]))+x[b]*(t if x.ndim==1 else t[:,None])]) for k,x in A.items()}
    u,iv=np.unique(F,return_inverse=True);return {**{k:x[u] for k,x in A.items()},'f':iv.reshape(-1,3)}
def lipit(a,b): # doua bucati in aceeasi forma
    q=dict(a);n=len(a['v']);q['f']=np.r_[np.asarray(a['f'],np.int64),b['f']+n]
    for k in('v','n','ao'): q[k]=np.concatenate([np.asarray(a[k],float),b[k]]).astype(np.float32)
    return q
MV0=lambda r:ap(Ti,np.asarray(r['v'] if isinstance(r,dict) else r,float))
def SANT(x,y): # inaltimea santului in jurul pedunculului, dupa unghi (0 = lateral, 90 = anterior)
    t=UNGHI(x,y);return np.interp(t,[-78,-60,-45,-20,10,35,118,130,145],[-10,-19.1,-19.8,-20.5,-21,-21.35,-21.35,-19.5,-10])
UNGHI=lambda x,y:np.degrees(np.arctan2(y+25,x-10)) # in jurul pedunculului: 0 = lateral, 90 = anterior
MEDIAL=([-21,-20.3,-19,-17.8,-16,-14],[130,122,109,97,91.5,92]) # marginea dinspre fosa: jos picioarele se apropie, sus se departeaza
POST={'l':([-21.5,-20,-19,-18,-17,-16,-15,-14,-13,-12,-11],[-32,-42,-48,-52,-52,-53,-57.5,-59,-58.5,-53.5,-46]),'r':([-21.5,-20.5,-19.5,-18.5,-17.5,-16.5,-15.5,-14.5,-13.5,-12],[-34,-40,-47,-53,-60,-68,-72,-66,-61,-50])} # marginea dinspre tegment
def margini(r,l): # distantele, in mm, pana la marginea mediala si la cea posterioara (pozitive in peduncul)
    M=MV0(r);s=1 if l=='r' else -1;t=UNGHI(M[:,0]*s,M[:,1]);h=np.maximum(np.hypot(M[:,0]*s-10,M[:,1]+25),2)*np.pi/180;g=np.linspace(-23,-8,151);C=[np.convolve(np.pad(np.interp(g,*q),6,'edge'),np.ones(13)/13,'valid') for q in(MEDIAL,POST[l])];return (np.interp(M[:,2],g,C[0])-t)*h,(t-np.interp(M[:,2],g,C[1]))*h
CUTA={'r':[(9,-9,-15.4),(10.3,-10.4,-16),(12.9,-12,-16),(15.1,-13.9,-15.9),(17,-16,-15.4)],'l':[(-10.4,-11.8,-15.1),(-12,-11.6,-14.5),(-14,-12.6,-14.6),(-16,-15.8,-15),(-17.5,-19,-15)]} # cuta dintre relief si partea de sus
def netezeste_cuta(S,F,l,hp=.12,r=1.6): # in jurul cutei (3,4 mm) suprafata se umple: inchidere morfologica cu raza r pe grila hp, apoi varfurile se aseaza pe fata rezultata si se egalizeaza in lungul ei
    from scipy.ndimage import distance_transform_edt as edt,gaussian_filter,map_coordinates
    M=ap(Ti,S);L=np.array(CUTA[l],float);seg=np.concatenate([a+(b-a)*np.linspace(0,1,12)[:,None] for a,b in zip(L[:-1],L[1:])]);dl=KD(seg).query(M)[0];w=np.clip((3.4-dl)/1.9,0,1);w=w*w*(3-2*w)
    lo=seg.min(0)-6.5;n=np.ceil((seg.max(0)+6.5-lo)/hp).astype(int);U=np.zeros(n+1,np.int16);T=(M[F]-lo)/hp # numar de infasurare pe coloane in lungul axei y
    for a,b,c in T[((T[:,:,[0,2]].max(1)>0)&(T[:,:,[0,2]].min(1)<n[[0,2]])).all(1)]:
        i=np.arange(max(0,int(np.ceil(min(a[0],b[0],c[0])))),min(n[0],int(max(a[0],b[0],c[0])))+1);k=np.arange(max(0,int(np.ceil(min(a[2],b[2],c[2])))),min(n[2],int(max(a[2],b[2],c[2])))+1)
        de=(b[0]-a[0])*(c[2]-a[2])-(c[0]-a[0])*(b[2]-a[2])
        if len(i)==0 or len(k)==0 or abs(de)<1e-12: continue
        X,Z=np.meshgrid(i+1e-5,k+2e-5,indexing='ij');u=((X-a[0])*(c[2]-a[2])-(c[0]-a[0])*(Z-a[2]))/de;v=((b[0]-a[0])*(Z-a[2])-(X-a[0])*(b[2]-a[2]))/de;q=(u>=0)&(v>=0)&(u+v<1);y=a[1]+u*(b[1]-a[1])+v*(c[1]-a[1]);j=np.clip(np.ceil(y[q]),0,n[1]).astype(int);np.add.at(U,(X[q].astype(int),j,Z[q].astype(int)),int(np.sign(de)))
    U=np.cumsum(U,1);I=U!=0;D=np.where(I,-edt(I),edt(~I))*hp;D=np.where(D>0,D-hp/2,D+hp/2);A=D<r;C=-edt(A)*hp+r;C=np.where(A,np.where(C>-3,C,D),D);C=np.minimum(C,D);C=gaussian_filter(C,.4/hp);gr=np.gradient(C,hp) # C: distanta cu semn fata de forma inchisa
    cit=lambda x,V:map_coordinates(V,((x-lo)/hp).T,order=1,mode='nearest');m=w>0;P=M.copy();Q=vecini(len(S),F)
    def pune(x):
        for _ in range(4): g=np.c_[[cit(x,q) for q in gr]].T;x=x-cit(x,C)[:,None]*g/np.maximum((g*g).sum(1),.25)[:,None]
        return x
    for it in range(40): P[m]=(1-w[m,None])*M[m]+w[m,None]*pune((.4*P+.6*(Q@P))[m])
    print('   cuta',l,'varfuri',m.sum(),'mutate cel mult %.2f mm'%np.linalg.norm(P-M,axis=1).max());return np.where(m[:,None],ap(T_MNI,P),S)
if __name__=='__main__':
    ME,FO,PO=(('Mesencephalon','m'),('Fossa interpeduncularis','m'),('Pons','m'));Q={ME:dict(ultima(*ME,PLINE)),FO:dict(ultima(*FO,PLINE)),PO:dict(ultima(*PO,REP))};RV={}
    for l in 'lr':
        k=('Basis pedunculi',l);R0=ultima(*k,PLINE);b=ultima(*k,REP);S=np.asarray(b['inch'][0],float);F=np.asarray(b['inch'][1],np.int64);N0=np.asarray(b['n'],float)[-len(S):]
        # fata puntii de deasupra santului pontin superior (adancitura cea mai mare, z = -21,5) este tot peduncul: trece la relief, taiata neted in sant
        MP=ap(Ti,np.asarray(Q[PO]['v'],float));s_=1 if l=='r' else -1;fi=np.minimum(MP[:,2]-SANT(MP[:,0]*s_,MP[:,1]),margini(Q[PO],l)[1]);fi=np.where(MP[:,0]*s_<1,-1,fi);Q[PO]['n']=un(np.asarray(Q[PO]['n'],float));fs_=taie(Q[PO],fi);Q[PO]=taie(Q[PO],-fi);R0=lipit({a:np.asarray(R0[a]) for a in('v','f','n','ao')},fs_);print('   fasie trecuta de la punte',round(arii(fs_['v'],fs_['f']).sum(),1),'mm2')
        RV[k]={a:np.asarray(R0[a]) for a in('v','f','n','ao')};P=np.asarray(R0['v'],float);Fr=np.asarray(R0['f'],np.int64);nr=fata(P,Fr)
        if ((nr*np.asarray(R0['n'],float)).sum(1)>0).mean()<.5: nr=-nr
        e=np.sort(np.r_[Fr[:,[0,1]],Fr[:,[1,2]],Fr[:,[2,0]]],1);_,iq=np.unique(P.round(2),axis=0,return_inverse=True);iq=iq.ravel();eq=np.sort(iq[e],1);_,ie,c=np.unique(eq,axis=0,return_index=True,return_counts=True);rim=P[np.unique(e[ie[c==1]])];tr,tm=KD(P),KD(rim);MV=vecini(len(S),F)
        z_=MV0(b['inch'][0])[:,2];S[:,1]-=.9*np.clip((-20.4-z_)/1,0,1); # fundul coboara putin sub sant, ca linia sa nu ramana goala
        for it in range(8): # fata plina, asezata pe relief; dincolo de marginea lui coboara la loc sub punte si mezencefal
            nv=fata(S,F);h,d=afara(S,P,nr,tr);dm=tm.query(S)[0];j=tr.query(S)[1];w=np.clip(((nv*nr[j]).sum(1)-.5)/.25,0,1)*np.clip((1.1-np.abs(h))/.4,0,1)*np.clip((.75-np.sqrt(np.maximum(d*d-h*h,0)))/.25,0,1);w=np.where((dm<d+.02)|(h>SUS),0,w);dp=(w*(SUS-h))[:,None]*nr[j]
            for _ in range(2): dp=np.where(w[:,None]>.98,dp,.5*dp+.5*(MV@dp))
            S=S+.8*dp
        # deasupra reliefului deplasarea se stinge treptat, pe 4 mm, ca sa nu ramana o treapta; sub punte si mezencefal ramane zero
        S0=np.asarray(b['inch'][0],float);D=S-S0;Vx=np.concatenate([np.asarray(Q[t]['v'],float) for t in(ME,FO,PO)]);asc=KD(Vx).query(S)[0]<.9;nv=fata(S,F);j=tr.query(S)[1];fix=np.linalg.norm(D,axis=1)>.02;lib=~fix&~asc&(tr.query(S)[0]<4.5)&((nv*nr[j]).sum(1)>.2);print('   varfuri asezate',fix.sum(),'de trecere',lib.sum())
        for _ in range(220): D=np.where(lib[:,None],.985*(MV@D),D)
        S=S0+D;z=lib|(fix&~asc)
        for _ in range(12): Sn=.5*S+.5*(MV@S);h,d=afara(Sn,P,nr,tr);S=np.where((z&(tr.query(S)[0]<3.5))[:,None],Sn+((SUS-h).clip(0,.5)*(d<.8)*fix)[:,None]*nr[tr.query(Sn)[1]],S)
        # dincolo de marginile pedunculului fata plina sta putin sub trunchi, ca linia dintre ele sa fie cea trasa, neteda; langa fosa coboara si unde fata ei se intoarce in lateral (altfel iese ca o muchie subtire)
        X_=np.concatenate([P]+[np.asarray(Q[t]['v'],float) for t in(ME,FO,PO)]);n_=np.concatenate([nr]+[(lambda a:a*np.sign((a*np.asarray(Q[t]['n'],float)).sum(1).mean()))(fata(np.asarray(Q[t]['v'],float),np.asarray(Q[t]['f'],np.int64))) for t in(ME,FO,PO)]);tx=KD(X_)
        for _ in range(3): MS=MV0(S);gm,gp=margini(S,l);u=np.minimum(MS[:,2]-SANT(MS[:,0]*s_,MS[:,1]),np.where(MS[:,2]<-15.5,np.minimum(gm,gp),9));u=np.clip(u/.8,0,1);d_,j_=tr.query(S);u=np.where((gm<3.5)&(d_<1.5)&(MS[:,2]<-15),np.minimum(u,np.clip(((fata(S,F)*nr[j_]).sum(1)-.75)/.2,0,1)),u);lim=-.3+(SUS+.3)*u*u*(3-2*u);h,d=afara(S,X_,n_,tx);S=S+(np.minimum(lim-h,0)*(d<1.2)*(u<1))[:,None]*n_[tx.query(S)[1]]
        S=netezeste_cuta(S,F,l)
        h,d=afara(P,S,fata(S,F),KD(S));ac=np.clip((.42-h-SUS)/.3,0,1)*np.clip((.9-np.sqrt(np.maximum(d*d-h*h,0)))/.3,0,1)*(d<3);MR=vecini(iq.max()+1,iq[Fr]);a_=np.zeros(iq.max()+1);a_[iq]=ac
        for _ in range(30): a_=.5*a_+.5*(MR@a_)
        T0=taie(R0,.97-a_[iq])
        from scipy.sparse.csgraph import connected_components as cc;gm,gp=margini(T0,l);tot=[];piele=None
        for t,fi in((FO,-gm),(ME,-gp),(None,np.minimum(gm,gp))): # ce ramane descoperit: dincolo de marginea mediala la fosa, dincolo de cea posterioara la mezencefal, intre ele la peduncul; firimiturile sub 1 mm2 nu se pastreaza
            T_=taie(T0,fi);fo=T_['f'];_,g=np.unique(T_['v'].round(2),axis=0,return_inverse=True);g=g.ravel()[fo];_,lc=cc(sp.coo_matrix((np.ones(2*len(g)),(np.r_[g[:,0],g[:,1]],np.r_[g[:,1],g[:,2]])),(g.max()+1,)*2),False);ar=np.linalg.norm(np.cross(T_['v'][fo[:,1]]-T_['v'][fo[:,0]],T_['v'][fo[:,2]]-T_['v'][fo[:,0]]),axis=1)/2;m=np.bincount(lc[g[:,0]],ar,lc.max()+1)[lc[g[:,0]]]>(1. if t else .1);tot.append(round(ar[m].sum(),1))
            if m.any():
                u,iv=np.unique(fo[m],return_inverse=True);x={**{a:T_[a][u] for a in('v','n','ao')},'f':iv.reshape(-1,3)}
                if t: Q[t]=lipit(Q[t],x)
                else: piele=x
        print(k,'relief ramas (mm2): fosa, mezencefal, peduncul',tot,'mutare maxima',np.abs(S-np.asarray(b['inch'][0],float)).max().round(2))
        nv=fata(S,F);w_=np.clip(np.linalg.norm(S-np.asarray(b['inch'][0],float),axis=1)/.05,0,1)[:,None];N_=un(un(N0)*(1-w_)+nv*w_);fs=dict(b);fs.update(v=S.astype(np.float32),f=F,n=N_.astype(np.float32),ao=np.asarray(b['ao'])[-len(S):],inch=(S.astype(np.float32),F));Q[k]=fs
        if piele: q=lipit(piele,{a:np.asarray(fs[a],float) for a in('v','n','ao')}|{'f':F});fs.update({a:q[a] for a in('v','f','n','ao')})
    pickle.dump(RV,open(W+'out/relief_peduncul.pkl','wb'))
    X,N,A,PL,G=[],[],[],[],[]
    for k,r in Q.items(): v,f=np.asarray(r['v'],float),np.asarray(r['f'],np.int64);X.append(v);N.append(un(np.asarray(r['n'],float)));A.append(arii(v,f));PL.append(np.full(len(v),k[0][0]=='B'));G.append(fata(v,f))
    of=np.r_[0,np.cumsum([len(v) for v in X])];X,N,A,PL,G=map(np.concatenate,(X,N,A,PL,G));tr,pl=np.flatnonzero(~PL),np.flatnonzero(PL);t1,t2=KD(X[tr]),KD(X[pl]);viz=np.ones(len(X),bool)
    h,d=afara(X[pl],X[tr],G[tr],t1);viz[pl]=(h>-.02)|(d>1.2);h,d=afara(X[tr],X[pl],G[pl],t2);viz[tr]=(h>-.02)|(d>1.2)
    va,vb=pl[viz[pl]],tr[viz[tr]];d,j=KD(X[vb]).query(X[va]);J=va[d<.45];print('varfuri pe linie',len(J),'ascunse',(~viz).sum())
    dj,_=KD(X[J]).query(X);i=np.flatnonzero(dj<RAZA);S=np.flatnonzero(viz&(A>0));tS=KD(X[S]);n2=N.copy()
    for a in range(0,len(i),2000):
        q=i[a:a+2000];C=KD(X[q]).sparse_distance_matrix(tS,3*SIG,output_type='coo_matrix');r,c,dd=C.row,S[C.col],C.data;g=np.clip((N[q[r]]*N[c]).sum(1),0,1);w=np.exp(-dd**2/(2*SIG**2))*A[c]*g;m=np.zeros((len(q),3));np.add.at(m,r,w[:,None]*N[c]);u=np.minimum(1,1.6*np.clip(1-dj[q]/RAZA,0,1));u=(u*u*(3-2*u))[:,None];b=np.linalg.norm(m,axis=1)>1e-9;z=un(un(m)*u+N[q]*(1-u));n2[q[b]]=z[b]
    pickle.dump({k:{**r,'n':n2[a:b].astype(np.float32)} for (k,r),a,b in zip(Q.items(),of[:-1],of[1:])},open(W+'out/'+REP+'.pkl','wb'))
