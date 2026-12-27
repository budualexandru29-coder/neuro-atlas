# Corpurile geniculate, capatul din spate al pulvinarului drept si zona incerta dreapta (a cincisprezecea verificare). Ruleaza dupa mezencefal_nume.py, pe harta lui la 0,2 mm:
#  - corpul geniculat medial: ovalul cenusiu cu umflatura posterioara (y -24,6...-30,6); banda intunecata din fata lui (lemnisc medial, bratul coliculului inferior) tine de mezencefal
#  - corpul geniculat lateral: corpul luminos din spatele benzii intunecate a tractului optic; foita cenusie dinaintea benzii tine de nucleul reticular (nucleul pregeniculat)
#  - pulvinarul drept se opreste la crapatura cu lichid dinspre fimbrie; zona incerta dreapta are banda de deasupra nucleului subtalamic, ca in stanga
#  - vasele si foitele din cisterna raman fara nume, insulele mai mici de 15 mm3 iau numele vecinului
# Contururile sunt urmarite pe sectiuni coronale ale scanarii la 0,2 mm (|x|, z). Iesire: out/mezencefal_nume.npz primeste C_s, C_d (0 = neschimbat, 65535 = fara nume, altfel eticheta) si N_s, N_d puse la zi
import sys;import numpy as np;from scipy.ndimage import gaussian_filter as gf,distance_transform_edt as edt,label;sys.path.insert(0,'/home/user/w/scripts');import mezencefal_nume as MZ;from mezencefal_nume import W,ID,OU,H,pliu,poli,et,FIB,FIX,E as EM
CM=dict(s={-24.6:[(16.8,-6),(17.6,-7.4),(16.8,-8.2),(15.5,-7.9),(15.3,-6.6),(16,-5.8)],-25.5:[(16.5,-4.4),(18.2,-5),(18.8,-7),(18.2,-8.6),(16,-9),(14.2,-8.4),(13.6,-6.8),(14.4,-5)],-26.5:[(16,-4),(18.3,-4.4),(18.8,-6.5),(18.3,-8.4),(16.5,-9.8),(14,-9.8),(12.7,-8.2),(12.6,-6),(13.8,-4.4)],-27.2:[(15.5,-3.8),(17.9,-4.3),(18.3,-6.8),(17.3,-8.8),(15,-9.7),(13,-9.9),(11.9,-8.5),(11.8,-6),(12.9,-4.2)],
-28:[(15,-3.8),(16.8,-4.6),(17.2,-6.6),(16.4,-8.3),(14.4,-9.4),(12.3,-9.7),(11.6,-8.6),(11.2,-6),(12.3,-4.2)],-28.8:[(13.5,-3.8),(15.5,-4.5),(16.2,-6),(15.5,-7.7),(13.9,-8.6),(12,-9.2),(11.1,-8.6),(10.6,-6.2),(11.4,-4.3)],-29.6:[(12.5,-4),(14,-4.7),(14.6,-6),(14.1,-7.5),(12.8,-8.4),(11.3,-8.9),(10.6,-8.2),(10.2,-6),(11,-4.4)],-30:[(12,-4.4),(13.4,-4.9),(14,-6.2),(13.5,-7.7),(12.5,-8.2),(11.4,-8.5),(10.5,-8),(10.3,-6),(10.8,-4.7)],-30.6:[(12,-5.2),(13,-5.5),(13,-6.5),(12.5,-7),(11.5,-7.2),(11,-6.8),(10.9,-6),(11.2,-5.3)]},
d={-24.6:[(16.2,-5.9),(17.4,-6.4),(17.5,-7.6),(16.6,-8.2),(15.3,-7.8),(15.2,-6.6)],-25.5:[(16,-4.5),(17.8,-5),(18.3,-6.8),(17.7,-8.4),(16,-8.9),(14.1,-8.6),(13.2,-7),(14,-5.2)],-26.5:[(15.3,-4.2),(17.6,-4.6),(18.1,-6.5),(17.8,-8.4),(16.4,-9.3),(14,-9.8),(12.6,-9),(12.1,-6.6),(13.2,-4.7)],-27.2:[(14.8,-3.9),(17,-4.4),(17.4,-6.4),(16.8,-8.2),(15,-9.2),(13,-9.8),(12,-9),(11.6,-6.4),(12.7,-4.4)],
-28:[(13.6,-3.9),(15,-4.6),(15.5,-6),(15.2,-7.7),(14,-8.7),(12.4,-9.3),(11.4,-8.6),(11.1,-6.2),(12,-4.4)],-28.6:[(13,-4.2),(14.3,-4.8),(14.8,-6.2),(14.3,-7.8),(13,-8.8),(11.7,-8.8),(11.1,-7.8),(10.9,-6),(11.7,-4.6)],-29.2:[(12.3,-4.9),(13.6,-5.4),(14,-6.4),(13.4,-7.2),(12.6,-7.6),(11.6,-7.8),(11,-7),(10.9,-6),(11.4,-5.2)],-29.7:[(12,-5.5),(12.6,-5.7),(12.7,-6.2),(12.4,-6.6),(12,-6.8),(11.5,-6.7),(11.2,-6.3),(11.3,-5.8)]})
CL_=dict(s={-22.6:[(23.6,-8.6),(24.2,-9.3),(23.2,-10),(21.6,-10.2),(21.4,-9.6),(22.5,-8.8)],-23.5:[(23,-8.2),(25.5,-8.6),(26.3,-9.4),(25,-9.9),(22,-10.1),(20.3,-10.1),(20.1,-9.2),(21,-8.5)],-24.5:[(22.5,-6),(24.8,-6.6),(25.8,-8.2),(26.8,-9.6),(24,-10),(20.5,-10),(19.3,-9.6),(19.3,-8),(20.3,-6.6)],-25.5:[(22.4,-4.8),(24.6,-5.7),(25.6,-7.4),(26.1,-9),(27.4,-9.6),(24.3,-9.7),(22.1,-9),(20.6,-8.6),(19.2,-8.7),(19.3,-7),(20.6,-5.4)],
-27:[(21.5,-4.2),(23.6,-4.6),(24.4,-6),(25,-8),(26.5,-9.2),(23.5,-9),(21.5,-8.1),(19.4,-6.9),(19,-5.6),(20,-4.6)],-28:[(21,-4.4),(23.8,-4.8),(25,-6.3),(25.5,-8.2),(23.5,-8.2),(21,-6.9),(19.2,-5.8),(19.2,-4.9)],-28.8:[(22.5,-5.6),(24,-6.1),(24.7,-7.4),(23.4,-7.4),(21.8,-6.7),(21.2,-5.9)]},
d={-22.8:[(23.3,-8.9),(24.6,-8.9),(24.4,-9.5),(23,-9.9),(21.8,-9.9),(22,-9.2)],-23.5:[(23,-8.1),(24.8,-8.2),(25.3,-9),(24,-9.6),(21.5,-10.1),(20,-10),(20,-9.2),(21.3,-8.5)],-24.5:[(22.3,-4.9),(24.3,-5.2),(25.5,-7),(26,-8.6),(26.8,-9.4),(23.5,-10.2),(19.4,-10.3),(18.6,-9.2),(19.3,-7.6),(20.7,-5.9)],-25.5:[(22.3,-4.6),(23.8,-5.2),(24.6,-7),(25.7,-8.8),(26.8,-9.4),(24,-9.8),(21.9,-9.8),(19.7,-9.3),(18.5,-8.8),(19.2,-7.2),(20.5,-5.2)],
-26.5:[(21.8,-4.5),(23.4,-4.6),(23.7,-6.2),(24.9,-7.8),(26.6,-9),(23.9,-9.5),(21.4,-9.1),(19,-8.2),(18.6,-7),(19,-5.9),(20.2,-5.3)],-27.5:[(20.8,-4.9),(22.7,-5.6),(24,-7),(25,-8.2),(23,-8.3),(21,-7.8),(19.3,-6.8),(18.8,-5.8),(19.6,-5)],-28.3:[(21,-6),(22.5,-6.5),(23.4,-7.1),(22,-7.2),(20.8,-6.8),(20.2,-6.2)]})
PD={-31.2:[(8,12),(22,12),(26.5,8),(27,2),(26.3,-1),(25,-2.6),(23,-3.7),(13,-4.2),(8,-4.2)],-32:[(8,12),(16,12),(20.5,8),(23.5,4.5),(25,1.5),(24.8,.3),(23.6,-1.4),(22,-2.5),(8,-2.9)],-32.8:[(6,12),(12,10),(16.8,7.2),(19.8,5.2),(21.9,3.1),(23.5,1.2),(22.9,.2),(21.5,-.1),(19.5,-1.6),(6,-2.2)],-33.6:[(6,11),(11,9.5),(15,7.2),(17,3.6),(17.3,2),(16.3,.1),(13.5,-.8),(6,-1.3)],-34.4:[(6,8),(9,7),(12.5,4.8),(13.4,3.3),(12.7,1.2),(10,.6),(6,.3)]} # pulvinarul drept, in spate
# hotarul din fata al pulvinarului: marginea dinainte a fasiei luminoase oblice dintre nucleul ventral posterolateral si pulvinar, urmarita pe sectiuni axiale; cheie z, puncte (|x|, y)
VP=dict(s={-4:[(24,-27.3),(22.5,-26.5),(20.5,-25.7),(18,-27),(15.5,-28.6),(12.5,-29.6)],-2:[(24,-27.3),(22.5,-26.5),(20.5,-25.7),(18,-27),(15.5,-28.4),(12.5,-29)],0:[(24,-26.6),(22.5,-25.6),(20.3,-25),(18,-25.2),(16,-25.6),(14,-26)],2:[(24,-26.6),(22.5,-25.6),(21,-24.9),(18,-24),(14.5,-23.1),(12.3,-22.8)],4:[(24.4,-27),(23,-25.6),(21.4,-24.6),(18,-23.9),(14.7,-23.2),(12.4,-22.1)],6:[(24.2,-26.8),(21.6,-24.8),(18.3,-24.1),(15.3,-23.4),(13,-22.1)],9:[(23.3,-27.5),(21,-26),(18.5,-25.2),(16,-24.6)],13:[(23.3,-32),(21,-31),(18.5,-30),(16,-29)]},
d={-4:[(23.5,-26),(21.5,-25.3),(19.5,-25.6),(17.5,-26.6),(15.5,-27.6),(13,-28.4)],-2:[(23.5,-26),(21.5,-25.3),(19.5,-25.6),(17.5,-26.6),(15.5,-27.4),(13,-28)],0:[(23,-26.6),(21.5,-25.8),(19.5,-25.2),(17,-25),(15,-25.1),(13,-25.3)],2:[(23,-26.4),(21.5,-25.5),(18.9,-24.5),(16.2,-23.4),(13,-22.5)],4:[(23.6,-27),(21.9,-26),(19.3,-25),(16,-23.5),(12.6,-22)],6:[(23.3,-26.2),(20.4,-25.3),(17.1,-24.2),(14.4,-22.6),(12.5,-21.3)],9:[(23,-27),(21,-25.8),(18.2,-24.7),(15.5,-23.3),(13.5,-22)],13:[(23,-31),(21,-30),(18.2,-29),(15.5,-28)]})
PRAG=dict(s=98,d=108);CEN=dict(s=128,d=150) # tesut / cenusiu fata de fibre
def forma(D,y0,y1,N,x,y,z):
    M=np.zeros(N.shape,bool)
    for q,v in enumerate(y):
        if y0<=v<=y1: M[:,q]=poli(pliu(D,v),x,z)
    return gf(M.astype(np.float32),1.5)>.5
def harta(Q,U,g):
    n=lambda k:ID.index(k if k=='mesencephalon' else f'{k}-{g}');o=Q['o_'+g];N=(Q['N0_'+g] if 'N0_'+g in Q else Q['N_'+g]).copy();a=np.round((o-OU)/H).astype(int);r=np.asarray(U[a[2]:a[2]+N.shape[0],a[1]:a[1]+N.shape[1],a[0]:a[0]+N.shape[2]]).astype(np.float32)
    x=np.abs(o[0]+H*np.arange(N.shape[2]));y=o[1]+H*np.arange(N.shape[1]);z=o[2]+H*np.arange(N.shape[0]);X,Y,Z=x[None,None],y[None,:,None],z[:,None,None];CL,CG,PI,PL,PM,TT,ME,LI,AP,RT,ZI,BP,RL,VPL=(n(k) for k in('corpus-geniculatum-laterale','corpus-geniculatum-mediale','nucleus-pulvinaris-inferior','nucleus-pulvinaris-lateralis','nucleus-pulvinaris-medialis','thalamus','mesencephalon','nucleus-limitans-et-suprageniculatus','area-pretectalis','nucleus-reticularis-thalami','zona-incerta','basis-pedunculi','capsula-interna-pars-retrolentiformis-massa-alba','nucleus-ventralis-posterolateralis-thalami'))
    s=gf(r,.5);B=s>PRAG[g];K=edt(B)*H>.6;j,k=label(K);K=j==np.bincount(j.ravel())[1:].argmax()+1;dK=edt(~K)*H;T=gf((B&(dK<=.75)).astype(np.float32),1.)>.5;S_=dK<=.62 # T = tesut fara fire si foite, S_ = numai corpul gros
    cel=lambda C,M:C[tuple(edt(~M,return_distances=False,return_indices=True))];L=N.copy();cs=gf(r,1.2)
    M=forma(CM[g],min(CM[g])-.1,max(CM[g])+.1,N,x,y,z)&T&~FIX[N];G=forma(CL_[g],min(CL_[g])-.1,max(CL_[g])+.1,N,x,y,z)&T&~M&~FIX[N]
    if g=='s': j,k=label(M);M=j==np.bincount(j.ravel())[1:].argmax()+1
    L[M]=CG;L[G]=CL;lib=np.isin(N,[CG,CL])&~M&~G;L[lib&~T]=0;lib&=T
    # ce ramane din vechile etichete
    f=lib&(N==CG)&(Y>-26.2)&(Z<-3.6)&(X<16.2);L[f]=ME;lib&=~f
    f=lib&(N==CL)&(Y>-25.6)&(cs>CEN[g])&(edt(~G)*H<3.);L[f]=RT;lib&=~f
    ok=np.isin(L,[PI,PL,PM,VPL,LI,RT,ZI])&~lib&~M&~G;fb=(FIB[L]|np.isin(L,[BP,ME]))&~lib;f=lib&(cs<=CEN[g])&(Y>-26.5);L[f]=cel(np.where(fb,L,0),fb)[f];lib&=~f;L[lib]=cel(np.where(ok,L,0),ok)[lib]
    if g=='d':
        P=forma(PD,-34.5,-31.3,N,x,y,z);w=(Y<=-31.4)&(Y>=-35.4)&(Z>-9);tal=np.isin(L,[PI,PM,PL,TT,RT,LI,VPL]);f=w&P&T&(FIB[L]|np.isin(L,[TT,RT])|(L==0));tm=np.isin(L,[PI,PM]);L[f]=cel(np.where(tm,L,0),tm)[f]
        f=w&~P&(np.isin(L,[PI,TT,RT])|((L==RL)&(Z<3)));dn=(L>0)&~f&~np.isin(L,[PI,PM,TT,RT,CL,CG,LI]);v=cel(np.where(dn,L,0),dn);L[f]=np.where(S_,v,0)[f]
        # zona incerta: banda dintre nucleul subtalamic si talamus, ca in stanga (hartile celor doua parti se potrivesc dupa marginea fibrelor)
        Ns=Q['N0_s'] if 'N0_s' in Q else Q['N_s'];os_=Q['o_s'];xs=np.abs(os_[0]+H*np.arange(Ns.shape[2]));zi=ID.index('zona-incerta-s')
        for q,v in enumerate(y):
            if not -20<=v<=-7: continue
            e=[pliu(EM[p],v) for p in 'sd'];e=[p_[np.argsort(p_[:,1],kind='stable')] for p_ in e]
            for i in np.flatnonzero((z>-5)&(z<-.8)): dx=np.interp(z[i],e[1][:,1],e[1][:,0])-np.interp(z[i],e[0][:,1],e[0][:,0]);k_=np.abs(xs[None]-(x[:,None]-dx)).argmin(1);f=(Ns[int(round((z[i]-os_[2])/H)),int(round((v-os_[1])/H)),k_]==zi)&np.isin(L[i,q],[RT,ME,TT])&(x>8.5)&(x<18);L[i,q,f]=ZI
    # cisterna
    f=(X<27.5)&(Y>-34.5)&(Y<-21.5)&(Z<0)&(Z>-13);afara=(~T|(~S_&np.isin(L,[PI,TT,LI,CG])&~M&(Y<-28.6)))&f;j,k=label(afara);e=np.unique(j[afara&((L==0)|(Z<-11))]);ok=np.zeros(k+1,bool);ok[e]=True;ok[0]=False;afara&=ok[j];ST=et('substantia-alba-lobi-temp')
    q=afara&(np.isin(L,[CL,CG,PI,PL,PM,TT,ME,LI,RT,RL])|ST[L]);w=q|(L==0);w=edt(~(edt(w)>1.5))<=1.5;q&=w;q&=edt(~(edt(q)>1.5))<=2.;L[q]=0
    # nucleul ventral posterolateral | pulvinar; in pulvinar, partea de jos (inferioara) si cea laterala se despart aproximativ, dupa pozitia din atlasul Morel (nu exista hotar vizibil)
    PA=n('nucleus-pulvinaris-anterior');jos=Z<=np.interp(X,[14,24],[2.5,-.5]);f=np.zeros(L.shape,bool)
    for i in np.flatnonzero((z>-4)&(z<13)): p_=pliu(VP[g],z[i]);p_=p_[np.argsort(p_[:,0],kind='stable')];f[i]=(Y[0]<np.interp(x,p_[:,0],p_[:,1])[None])&(x>12)[None]
    f&=T;v=f&(L==VPL);a_=v&(X+.45*(Y+24.5)<15.8)&(Z>1.5)&(edt(L!=PA)*H<2.8);L[(v&~a_)|((L==PI)&f)]=PL;L[a_]=PA;L[(L==PL)&jos&(Y<-20)]=PI;f=~f&T&(L==PI)&(X>14)&(Z>-3.5)&(Z<13)&(Y>-29.5);L[f]=VPL
    # hotarele numelor schimbate se netezesc, apoi insulele mici iau numele vecinului
    ch=(L!=N)&(L>0)&~M&~G;zn=(edt(~ch)<=2)&T&~M&~G&~FIX[L]&(L>0)&(L!=N[0,0,0]);b=np.full(L.shape,-1.,np.float32);q=L.copy()
    for k in np.unique(L[zn]): u=gf((L==k).astype(np.float32),1.4);c=u>b;q=np.where(c,k,q);b=np.maximum(b,u)
    L[zn]=q[zn].astype(L.dtype);ins=np.zeros(L.shape,bool);mic=[CG,CL,PI,TT,RT,ZI,LI,ME,BP,RL,VPL,PL,PM,PA,0,n('substantia-alba-basalis-massa-alba'),n('substantia-alba-lobi-temporalis-massa-alba'),n('capsula-interna-crus-posterius-massa-alba')]
    for k in mic:
        j,c=label((L==k)&T);w=np.bincount(j.ravel());brd=np.unique(np.r_[j[0].ravel(),j[-1].ravel(),j[:,0].ravel(),j[:,-1].ravel(),j[:,:,0].ravel(),j[:,:,-1].ravel()]);sm=w<(15 if k else 8)/.008;sm[brd]=False;sm[0]=False
        if k==TT: sm[:]=False
        ins|=sm[j]
    ins&=(Y>-34.6)&(Z>-22)&(edt(~((Q['z0_'+g])|(L!=N)))*H<=1.2);ins&=(L>0)|((X>16.5)&(X<28.5)&(Y>-30)&(Y<-22)&(Z>-11));bun=(L>0)&~ins&T;L[ins]=cel(np.where(bun,L,0),bun)[ins]
    u=np.unique(np.c_[N[L!=N],L[L!=N]],axis=0,return_counts=True);print(g,'mm3',*[(ID[a_][:34] or '-',ID[b_][:34] or '-',round(c_*.008,1)) for (a_,b_),c_ in zip(*u) if c_>125],sep='\n  ');print('  volum acum: medial',round((L==CG).sum()*.008,1),'lateral',round((L==CL).sum()*.008,1),'zona incerta',round((L==ZI).sum()*.008,1),'pulvinar inferior',round((L==PI).sum()*.008,1),'lateral',round((L==PL).sum()*.008,1),'anterior',round((L==PA).sum()*.008,1),'medial',round((L==PM).sum()*.008,1),'VPL',round((L==VPL).sum()*.008,1))
    return np.where(L!=N,np.where(L==0,65535,L),0).astype(np.uint16),L,T
if __name__=='__main__':
    F=W+'out/mezencefal_nume.npz';Q=dict(np.load(F));U=np.load(W+'ex/u200.npy',mmap_mode='r')
    for g in 'sd': Q.setdefault('N0_'+g,Q['N_'+g]);Q.setdefault('z0_'+g,Q['z_'+g])
    for g in 'sd': C,L,T=harta(Q,U,g);Q['N_'+g]=L;Q['z_'+g]=Q['z0_'+g]|(C>0);Q['C_'+g]=C
    np.savez_compressed(sys.argv[1] if len(sys.argv)>1 else F,**Q)
