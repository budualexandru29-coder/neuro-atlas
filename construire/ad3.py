# Pasul 3: suprafete netede din campurile fine; nucleii mici urmeaza, printr-o deformare neteda, mutarea intregului lor; palidul se imparte dupa lama medulara mediala -> out/ad_{s,d}.pkl
import re,sys;sys.path.insert(0,'/home/user/w/scripts');A3=sys.argv[1:];sys.argv=['x','nimic']
from ad1 import *
from rep_n import plasa,vol_,taubin,simp,marching_cubes,unit
from scipy.ndimage import map_coordinates as mc,binary_fill_holes
AD=['caudat','putamen','palid','talamus','hipocamp','amigdala','subtalamic','neagra','rosu','hipotalamus'];h=.2
def camp(M,pad=14): b=np.nonzero(M);return tuple(slice(max(0,x.min()-pad),x.max()+pad+1) for x in b)
def deform(vechi,nou,hh,it=40): # x_vechi = x + D(x): campul care duce forma noua peste cea veche
    q=camp(vechi|nou,12);Dm=np.zeros((3,)+vechi.shape,np.float32);vechi,nou=vechi[q],nou[q]
    a=np.clip(E(vechi,hh)-E(~vechi,hh),-7,7).astype(np.float32);b=np.clip(E(nou,hh)-E(~nou,hh),-7,7).astype(np.float32);G=[g.astype(np.float32) for g in np.gradient(a)];X_=np.stack(np.meshgrid(*[np.arange(n,dtype=np.float32) for n in a.shape],indexing='ij'));D=np.zeros_like(X_)
    for k in range(it):
        s_=2.4 if k<it//2 else 1.6;p=X_+D;av=mc(a,p,order=1,mode='nearest');g=np.stack([mc(q_,p,order=1,mode='nearest') for q_ in G]);g2=(g*g).sum(0)+.05;D+=(b-av)*g/g2*.6
        if k%2: D=np.stack([gf(d,s_/hh,truncate=2.5) for d in D])
    m=np.abs(b)<.9;e=float(np.abs(b-mc(a,X_+D,order=1,mode='nearest'))[m].mean());Dm[(slice(None),)+q]=D;return Dm,e
def supraf(f,o,tri,hh=h,tau=3):
    f=np.pad(f,2,constant_values=-1);v,t,_,_=marching_cubes(f,0.);v-=2;v=taubin(v,t,tau);p=v[:,::-1]*hh+o;_,ar=vol_(p,t);q,t=simp(v,t,max(400,int(ar/tri)));gg=gf(f,.8);n_=unit(-np.stack([mc(d,(q+2).T,order=1) for d in np.gradient(gg)],1))[:,::-1];p=q[:,::-1]*hh+o;t=np.asarray(t,np.int64)
    if (np.cross(p[t[:,1]]-p[t[:,0]],p[t[:,2]]-p[t[:,0]])*n_[t[:,0]]).sum()<0: t=t[:,::-1]
    return dict(v=p,f=t,n=n_)
def partitie(M,F0,q,o,parti,D,oD,hD,sig=.45): # M = intregul nou in cadrul q; parti = [(nume, masca veche pe grila hD)]
    ix=np.stack(np.nonzero(M)).astype(np.float32);pw=ix*h;c=pw/hD;d=np.stack([mc(D[k],c,order=1,mode='nearest') for k in range(3)]);c=c+d
    Q=np.stack([mc(np.clip(E(m,hD)-E(~m,hD),-9,9).astype(np.float32),c,order=1,mode='nearest') for _,m in parti]);l=Q.argmax(0);out=[];LB=np.full(M.shape,-1,np.int16);LB[M]=l
    ze=edt_.edt(M)>0;G=[]
    ii=distance_transform_edt(LB<0,return_distances=False,return_indices=True);LX=LB[tuple(ii)]
    for k,(nm,_) in enumerate(parti): G.append(gf((LX==k).astype(np.float32),sig/h))
    G=np.stack(G);s=np.sort(G,0)[-2:];mx=s[1]
    for k,(nm,_) in enumerate(parti):
        al=np.where(G[k]>=mx,s[0],mx);f=np.minimum((G[k]-al)*2,F0)
        if (f>0).sum()*h**3<.3: out.append((nm,None));continue
        out.append((nm,f))
    return out,LX,M
CUR=dict(caudat=(.55,.7,1.1),putamen=(.5,.9,1.),palid=(.6,1.,1.3),talamus=(1.5,1.2,2.),hipocamp=(.45,.6,1.3),amigdala=(1.8,2.2,3.2),subtalamic=(.4,.6,1.6),neagra=(.6,1.,1.6),rosu=(.8,.6,1.6),hipotalamus=(1.3,1.4,2.2)) # deschidere, inchidere (mm), netezire (voxeli de 0,2)
def curat(R,k,op,cl): # scoate foitele si tepii mai subtiri decat 2*op, umple crapaturile sub 2*cl
    M=R==k;q=camp(M,16);M=M[q];lib=M|(R[q]==0);l,_=label(E(M,h)>op);c=np.bincount(l.ravel());c[0]=0;K_=(c>.03*c.max())[l] if k==2 else l==c.argmax();M=M&(E(~K_,h)<=op+.12);M=(E(E(~M,h)<=cl,h)>cl)&lib|M;M=binary_fill_holes(M)&lib;N=R[q].copy();N[N==k]=0;N[M]=k;R[q]=N
GR=dict(talamus=('thalamus-%s','th'),hipocamp=('hippocampus-%s','hp'),amigdala=('corpus-amygdaloideum-%s','am'))
MESE=[r['id'] for r in S if r['g'] in('hy','di','bg','bn') and re.match('nucleus-interst|stria-diag|nuclei-cholin|zona-inc|habenula|stria-medullaris-thal|area-tegmentalis-v|hypothalamus-regio|nucleus-(preopt|suprach|supraopt|paravent|perivent|arcuat|ventromed|dorsomed|tuberom|posterior-hyp)|area-hypothal|corpus-mamm|area-pretect',r['id'])]
if __name__=='__main__':
    sd=A3[0];z=np.load(X+f'ad2_{sd}.npz');R=z['L'];o=z['o'];n=np.array(R.shape)[::-1];oo=o+.0;hD=.6;nD=(n//3);oD=o+.2;OUT={};mic=lambda M:gf(M.astype(np.float32),1.)[1::3,1::3,1::3][:nD[2],:nD[1],:nD[0]]>.5
    for k,a in enumerate(AD): v0=(R==k+1).sum();curat(R,k+1,*CUR[a][:2]);say(a,'curatat',round(v0*h**3),round((R==k+1).sum()*h**3))
    m4=np.load(X+f'ad4_{sd}.npz')['m'];R[m4&(R==0)]=1;say('coada caudatului',round(m4.sum()*h**3)) # ad4.py
    IDS=lambda k:{a%sd for a in VE[k]};Wt=np.zeros(nD[::-1],np.float32);DD=np.zeros((3,)+tuple(nD[::-1]),np.float32);DK={}
    FC=X+f'ad3_{sd}.npz'
    if os.path.exists(FC) and 'refa' not in A3: z_=np.load(FC);DK={a:z_[a].astype(np.float32) for a in AD};DD,Wt=z_['DD'],z_['Wt']
    else:
        for k,a in enumerate(AD):
            nou=mic(R==k+1);v=corp(IDS('palid_l')|IDS('palid_m') if a=='palid' else IDS(a),oD,nD,hD);D,er=deform(v,nou,hD);DK[a]=D;d=np.minimum(E(~nou,hD),E(nou,hD)+0*hD);w=np.exp(-np.minimum(E(~nou,hD),E(nou,hD).max()+E(~nou,hD))**2/(2*2.5**2)).astype(np.float32);DD+=w*D;Wt+=w;say(a,'mutare medie',round(float(np.linalg.norm(D,axis=0)[nou].mean()*hD),2),'rest',round(er*1.,2),'volum',round((R==k+1).sum()*h**3))
        np.savez(FC,DD=DD,Wt=Wt,**{a:D.astype(np.float16) for a,D in DK.items()})
    DD/=(Wt+.15)[None];nr_=np.linalg.norm(DD,axis=0)*hD;DD*=np.minimum(1,1.8/np.maximum(nr_,1e-6))[None]
    TRI=dict(caudat=.2,putamen=.2,palid=.24,talamus=.24,hipocamp=.19,amigdala=.24,subtalamic=.14,neagra=.17,rosu=.13,hipotalamus=.16);SG={a:c[2] for a,c in CUR.items()}
    F={};LIPSA=[]
    for k,a in enumerate(AD):
        M=R==k+1;q=camp(M);f=gf(M[q].astype(np.float32),SG.get(a,1.6))-.5;og=o+h*np.array([q[2].start,q[1].start,q[0].start]);F[a]=(q,f,og)
        if a in('putamen','palid'): continue
        nm={'caudat':'nucleus-caudatus','talamus':'thalamus','hipocamp':'hippocampus','amigdala':'corpus-amygdaloideum','subtalamic':'nucleus-subthalamicus','neagra':'substantia-nigra','rosu':'nucleus-ruber','hipotalamus':'hypothalamus'}[a];OUT[nm+'-'+sd]=supraf(f,og,TRI[a])
    def parti(a,L_,tri,sig,M=None):
        q,f,og=F[a];M=f>0 if M is None else M;oq=(np.array([q[2].start,q[1].start,q[0].start]))*h;P=[(i,corp({i},oD,nD,hD)) for i in L_];cc=np.stack([D_ for D_ in DK[a]])
        # indicii crop-ului in grila lui D
        ix=np.stack(np.nonzero(M)).astype(np.float32);c=(ix+np.array([q[0].start,q[1].start,q[2].start])[:,None]-1)/3;c=c+np.stack([mc(cc[k],c,order=1,mode='nearest') for k in range(3)])
        Q=np.stack([mc(np.clip(E(m,hD)-E(~m,hD),-9,9).astype(np.float32),c,order=1,mode='nearest') for _,m in P]);LB=np.full(M.shape,-1,np.int16);LB[M]=Q.argmax(0);LX=LB[tuple(distance_transform_edt(LB<0,return_distances=False,return_indices=True))]
        return P,LX
    from scipy.ndimage import distance_transform_edt
    def scoate(a,nume,LX,tri,sig,extra=None):
        q,f,og=F[a];G=np.stack([gf((LX==k).astype(np.float32),sig/h) for k in range(len(nume))]);s=np.sort(G,0)[-2:]
        for k,i in enumerate(nume):
            if i is None: continue
            g=np.minimum((G[k]-np.where(G[k]>=s[1],s[0],s[1]))*2,f)
            if (g>0).sum()*h**3<.4: say('PREA MIC',i,(g>0).sum()*h**3);LIPSA.append(i);continue
            b=camp(g>-.02,3) if 0 else camp(g>0,4);OUT[i]=supraf(g[b],og+h*np.array([b[2].start,b[1].start,b[0].start]),tri)
    P,LX=parti('putamen',['putamen-'+sd,'nucleus-accumbens-'+sd],.12,.6);scoate('putamen',[p[0] for p in P],LX,.2,.6)
    P,LX=parti('palid',['globus-pallidus-lateralis-'+sd,'globus-pallidus-medialis-'+sd],.16,.5);scoate('palid',[p[0] for p in P],LX,.24,.5)
    for a,(w,g) in GR.items():
        L_=[s['id'] for s in S if s['g']==g and s['s']==sd and s['id']!=w%sd];P,LX=parti(a,L_,.16,.5);nume=[p[0] for p in P]
        if a=='talamus': # nucleul reticular: invelisul de 1,2 mm dinspre capsula interna
            q,f,og=F[a];M=f>0;x=np.abs(og[0]+h*np.arange(M.shape[2]))[None,None];al=(R[q]==0)&~M&(np.load(X+f'ad1_{sd}.npz')['L'].repeat(2,0).repeat(2,1).repeat(2,2)[q]==1);dl,jj=distance_transform_edt(~al,return_indices=True);dl*=h;ex=E(~M,h);K_=np.arange(M.shape[2])[None,None];lat=(np.abs(og[0]+h*jj[2])-x);mz=og[2]+h*np.arange(M.shape[0])[:,None,None];ret=M&(dl<1.25)&(lat>.35*dl)&(mz>-6)&(x>7);ret=gf(ret.astype(np.float32),2.5)>.42;l,qn=label(ret);c=np.bincount(l.ravel());c[0]=0;ret=l==c.argmax();LX=np.where(ret,len(nume),LX);nume.append('nucleus-reticularis-thalami-'+sd);say('reticular mm3',ret.sum()*h**3)
        scoate(a,nume,LX,.26,.45);say(a,'parti',len(nume))
    for nm,k,sg_,tr in(('claustrum-','cl',1.5,.3),('pontes-grisei-caudolenticulares-','pu',.8,.17)):
        M=z[k];q=camp(M);M=M[q]
        if k=='cl': M=E(E(~M,h)<=.9,h)>.9;l,_=label(M);c=np.bincount(l.ravel());c[0]=0;M=(c>.05*c.max())[l]
        else: # o punte sta intre cei doi nuclei: spre caudat si spre putamen se merge in directii opuse; petele de pe fata unui nucleu cad
            v_=[];Lq=z['L'][q]
            for n_ in(1,2): jx=distance_transform_edt(Lq!=n_,return_distances=False,return_indices=True).astype(np.float32);jx-=np.indices(M.shape,dtype=np.float32);nn=np.sqrt((jx**2).sum(0));v_.append((jx/np.maximum(nn,1e-3),nn))
            M=M&(((v_[0][0]*v_[1][0]).sum(0)<-.1)|(np.minimum(v_[0][1],v_[1][1])<1.5)&(gf(((v_[0][0]*v_[1][0]).sum(0)<-.1).astype(np.float32),2.)>.5));l,_=label(M);c=np.bincount(l.ravel());c[0]=0;M=(c>250)[l]
        f=gf(M.astype(np.float32),sg_)-.42;OUT[nm+sd]=supraf(f,o+h*np.array([q[2].start,q[1].start,q[0].start]),tr,tau=2)
    # nucleii mici fara intreg propriu: varfurile se muta cu aceeasi deformare
    for i in MESE+LIPSA:
        s=next(s for s in S if s['id']==i)
        if s['s']!=sd: continue
        Pv,Fv=ia(s)[:2];p=ap(Ti,Pv);x=p.copy()
        for _ in range(25): c=((x-oD)/hD).T[::-1];d=np.stack([mc(DD[k],c,order=1,mode='nearest') for k in range(3)],1)[:,::-1]*hD;x=x*.5+(p-d)*.5
        OUT[i]=dict(v=x,f=np.asarray(Fv),n=None);say(i,'mutat',round(float(np.linalg.norm(x-p,axis=1).mean()),2))
    pickle.dump(OUT,open(W+f'out/ad_{sd}.pkl','wb'));say('gata',len(OUT),sum(len(r['f']) for r in OUT.values()),{i:len(r['f']) for i,r in list(OUT.items())[:12]})
