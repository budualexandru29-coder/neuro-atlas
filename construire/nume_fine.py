# Ultimele corecturi de nume, dupa scanarea la 0,2 mm (a unsprezecea verificare). Fiecare loc este inundat din semne sigure pana la liniile intunecate (lichid, pia) sau pana la o treapta de luminozitate.
#   pas(A,ID,U5,pune): este chemat de retusuri.py la pasul 20      python3 nume_fine.py volum.npy iesire.npy : proba pe un volum gata facut
import re,os,numpy as np;from scipy.ndimage import label,find_objects,distance_transform_edt as edt,gaussian_filter as gf,binary_dilation as dil,binary_closing as clo
from skimage.segmentation import watershed
O=np.array([-72,-107.5,-69]);OU=np.array([-98.05,-134.05,-72.05]);FU='/home/user/w/ex/u200.npy'
def pas(A,ID,U5,pune):
    NR={k:i for i,k in enumerate(ID)};et=lambda r:np.array([i for i,k in enumerate(ID) if i and re.search(r,k)]);Z,Y,X=A.shape;U2=np.load(FU,mmap_mode='r')
    def loc(a,b,c,d,e,f): return tuple(slice(int(round((p-O[k])*2)),int(round((q-O[k])*2))+1) for k,p,q in((2,e,f),(1,c,d),(0,a,b)))
    def gr(s): return np.meshgrid(*[O[2-k]+.5*np.arange(s[k].start,s[k].stop) for k in range(3)],indexing='ij')[::-1] # x,y,z
    def scrie(s,m,n,nume,cls=3): M=np.zeros(A.shape,bool);M[s]=m;V=np.zeros(A.shape,np.uint16);V[s]=n;pune(M,V,nume,cls)
    def aprop(B,m,C,d_): k=np.isin(B,C)&~m;d,ix=edt(~k,return_indices=True,sampling=.5);return np.where(d<=d_,B[tuple(ix)],65535)
    def fin(s,sg_=.7): # scanarea la 0,2 mm in locul s; f = indicele voxelului de 0,5 mm pentru fiecare voxel fin
        i0=np.array([O[k]+.5*s[2-k].start-.25 for k in range(3)]);n_=[s[2-k].stop-s[2-k].start for k in range(3)];j0=np.ceil((i0-OU)/.2-.001).astype(int);N=[int(n_[k]*2.5) for k in range(3)];g=[np.clip(((np.arange(N[k])*.2+OU[k]+j0[k]*.2-i0[k])/.5).astype(int),0,n_[k]-1) for k in range(3)];return tuple(np.meshgrid(g[2],g[1],g[0],indexing='ij')),gf(np.asarray(U2[j0[2]:j0[2]+N[2],j0[1]:j0[1]+N[1],j0[0]:j0[0]+N[0]]).astype(np.float32),sg_),g
    def media(M,f,sh): a=np.bincount(np.ravel_multi_index(f,sh).ravel(),M.ravel(),int(np.prod(sh)));k=np.bincount(np.ravel_multi_index(f,sh).ravel(),minlength=int(np.prod(sh)));return (a/np.maximum(k,1)).reshape(sh)
    # a. stria terminala si nucleul ei sunt doar fasia luminoasa de langa ventricul; restul zonei cenusii, omogene, este genunchiul capsulei interne
    for sg,s_,pr in((-1,'s',157.),(1,'d',163.)):
        s=loc(*sorted((sg*3.,sg*13.)),-4.,6.,-6.,12.);B=A[s].copy();x,y,z=gr(s);u=gf(U5[s].astype(np.float32),.6);SB=np.isin(B,et('^(substantia-alba-basalis.*|stria-terminalis|nucleus-interstitialis-striae-terminalis)-'+s_+'$'))
        ve=np.isin(B,np.r_[0,et('^(ventric|plexus)')]);m=SB&(u<pr)&(u>110)&(y<3.6)&(y>-2.6)&(z>-3.6)&(z<9)&(np.abs(x)>4.6)&(edt(~ve,sampling=.5)>1.2);m=gf(m.astype(np.float32),1.)>.5
        zona=SB&(y<3.6)&(y>-2.6)&(z>-3.6)&(z<9)&(np.abs(x)>4.6);m&=SB;CI=et('^capsula-interna-(genu|crus).*-'+s_+'$');l,n=label(m|np.isin(B,CI));c=np.unique(l[np.isin(B,CI)]);m&=np.isin(l,c)
        r_=zona&~m&np.isin(B,et('^substantia-alba-basalis'));l,n=label(r_);c=np.bincount(l.ravel(),minlength=n+1);ub=np.bincount(l.ravel(),u.ravel(),n+1)/np.maximum(c,1);k=(ub<pr)&(np.bincount(l.ravel(),dil(m).ravel(),n+1)>0);k[0]=False;m|=k[l]&(u<pr+6);cp=np.isin(B,CI);V=np.stack([gf((B==k_).astype(np.float32),2.5) for k_ in CI]);ins=cp&(np.abs(x)<12)&(y>-3)&(y<5)&(z>-3)&(z<10);m|=ins;scrie(s,m,CI[V.argmax(0)],'genunchiul capsulei numit stria terminala, '+s_)
        B=A[s].copy();r_=zona&np.isin(B,et('^substantia-alba-basalis'))&(u>=pr-4);scrie(s,r_,aprop(B,r_,et('^(nucleus-interstitialis-striae|stria-terminalis|nucleus-caudatus|commissura-ant)'),2.5),'fasia luminoasa: nucleul striei terminale, '+s_)
    # b. plexul de la gaura interventriculara: lichid cu puncte luminoase, nu fornix sau sept
    s=loc(-6,6,-3,7,-1,13);B=A[s].copy();x,y,z=gr(s);u=U5[s].astype(np.float32);FO=et('^(columna-forn|fornix|septum-pell|nuclei-septales|substantia-alba-basalis)');VE=np.r_[0,et('^(ventric|plexus)')]
    i0=np.array([loc(-6,6,-3,7,-1,13)[2-k].start*.5+O[k]-.25 for k in range(3)]);j0=np.round((i0-OU)/.2).astype(int);n_=[int(B.shape[2-k]*2.5)+1 for k in range(3)];J=gf(np.asarray(U2[j0[2]:j0[2]+n_[2],j0[1]:j0[1]+n_[1],j0[0]:j0[0]+n_[0]]).astype(np.float32),.01)
    g=[np.clip(((np.arange(n_[k])*.2+OU[k]+j0[k]*.2-i0[k])/.5).astype(int),0,B.shape[2-k]-1) for k in range(3)];sd=np.sqrt(np.maximum(gf(J*J,1.)-gf(J,1.)**2,0));T=(sd<14)&(gf(J,1.)>125);l,n=label(T);c=np.bincount(l.ravel());c[0]=0;T=edt(~(c[l]>1500))*.2<=.6 # tesutul gros; punctele plexului si membranele subtiri cad
    f=np.zeros(B.shape);k=np.zeros(B.shape);gz,gy,gx=np.meshgrid(g[2],g[1],g[0],indexing='ij');np.add.at(f,(gz,gy,gx),T);np.add.at(k,(gz,gy,gx),1);gol=f/np.maximum(k,1)<.4
    m=np.isin(B,FO)&gol&(np.abs(x)>1.4)&(z>0)&(z<11);l,n=label(m|np.isin(B,VE));c=np.unique(l[np.isin(B,VE)&np.isin(B,et('^ventriculus-lat'))]);m&=np.isin(l,c[c>0]);scrie(s,m,np.where(x<0,NR['ventriculus-lateralis-s'],NR['ventriculus-lateralis-d']),'plexul de la gaura interventriculara')
    # c. fimbria de sub fisura coroidiana, numita capsula retrolentiforma: se inunda pe 0,2 mm de la hipocamp si de la capsula pana la linia intunecata a fisurii
    for sg,s_,zc in((-1,'s',-9.2),(1,'d',-8.6)):
        s=loc(*sorted((sg*15.,sg*39.)),-26.,-15.,-20.,-4.);B=A[s].copy();x,y,z=gr(s);HI=et('^(cornu-ammonis|subiculum|gyrus-dentatus|hippocampus|cauda-hippocampi|fimbria).*-'+s_+'$');KP=et('^(capsula-interna-pars-retro.*|substantia-alba-lobi-temporalis.*|corona-radiata.*)-'+s_+'$');SUS=np.r_[KP,et('^(basis-ped|tractus-opt|zona-inc|nucleus-|corpus-gen|putamen|globus|stria-term|stratum-sag|tapetum)')]
        f,J,g=fin(s);b_=B[f];t=O[2]+.5*s[0].start-.25+.5*f[0]+.1;M=np.zeros(J.shape,np.int32);M[np.isin(b_,HI)&(edt(np.isin(b_,HI))>2)&(J>95)]=1;M[np.isin(b_,SUS)&(t>zc)&(J>95)]=2;M[np.isin(b_,SUS[len(KP):])&(edt(np.isin(b_,SUS[len(KP):]))>2)&(J>95)]=2;M[J<72]=3
        w=watershed(np.maximum(150-J,0),M);r=media(w==1,f,B.shape);m=np.isin(B,KP)&((r>.5) if sg<0 else (r>.35)&(x<26.6)&(z<-10.4))&(U5[s]>85)&(y>-24.6)&(y<-17.4)&(z<-8);m&=np.isin(B,et('^capsula'))|(z>-13.6)&(edt(B!=NR['fimbria-hippocampi-'+s_],sampling=.5)<=1.1);l,n=label(m);c=np.bincount(l.ravel());at=np.bincount(l.ravel(),dil(np.isin(B,HI)).ravel(),n+1);k=(c>=4)&(at>0);k[0]=False;scrie(s,k[l],NR['fimbria-hippocampi-'+s_],'fimbria sub fisura coroidiana, '+s_)
        B=A[s].copy();FI=NR['fimbria-hippocampi-'+s_];KR=NR['capsula-interna-pars-retrolentiformis-massa-alba-'+s_];l,n=label(B==KR);c=np.bincount(l.ravel());k=((c<12)[l])&(l>0)&(z<-9.8)&(z>-14)&(edt(B!=FI)<=2);scrie(s,k,FI,'firimituri de capsula langa fimbrie, '+s_)
    # d. valul medular superior, varful pedunculului cerebelos superior si firimiturile dintre folii (loc: x -14…14, y -47…-34, z -34…-12)
    s=loc(-14,14,-47.5,-34,-34,-12);B=A[s].copy();x,y,z=gr(s);u=U5[s].astype(np.float32);PO,CM,LS,LD=(NR[k] for k in('pons','corpus-medullare-cerebelli-arbor-vitae','lobuli-i-iv-cerebelli-s','lobuli-i-iv-cerebelli-d'))
    f,J,g=fin(s,.6);SP=np.load('/home/user/w/ex/sant_ponto.npz');j0=np.round((np.array([O[k]+.5*s[2-k].start-.25 for k in range(3)])-OU)/.2-.001);j0=np.ceil((np.array([O[k]+.5*s[2-k].start-.25 for k in range(3)])-OU)/.2-.001).astype(int);d0=j0-np.round((SP['o']-OU)/.2).astype(int);q_=np.zeros(J.shape,bool)
    def ia_(M): # masca fina din sant_ponto.npz, pe locul s
        r=q_.copy();a=np.maximum(-d0[::-1],0);b=np.maximum(d0[::-1],0);n=[min(r.shape[k]-a[k],M.shape[k]-b[k]) for k in range(3)];r[tuple(slice(a[k],a[k]+n[k]) for k in range(3))]=M[tuple(slice(b[k],b[k]+n[k]) for k in range(3))];return r
    Bm,Cm=media(ia_(SP['B'])&(J>78),f,B.shape),media(ia_(SP['C'])&(J>78),f,B.shape);L_=J<78;L_=edt(~(edt(L_)*.2>.4))*.2<=.5;gros=media(L_&(J<82),f,B.shape)>.5;tes=media(J>95,f,B.shape)>.6;e=y-(-41.5+(np.clip(z,-34,-19)+21)*.35)
    zb=np.interp(y,[-47.5,-46,-44,-42,-40,-38,-36,-34],[-31.5,-32.5,-33.5,-34,-31.4,-31.4,-29.2,-26.8]);sus=(z>zb+.3)&(y<-34.5)&(np.abs(x)<13);lob=np.where(x<0,LS,LD);N_=B.copy();CMS=[PO,CM,LS,LD,0]
    zt=np.interp(y,[-46,-44,-42,-40,-39,-38,-37],[-25,-23.6,-21.8,-19.8,-18.5,-17.3,-12]);bp=sus&(np.abs(x)>2.4)&(Bm>.5)&np.isin(B,CMS)&(z<zt)
    N_[bp&(e>=0)]=PO;k=bp&(e<0)&((B==PO)|(B==CM)|(u<150));N_[k]=CM # pedunculul: puntea pana la capatul formei 3D, apoi substanta alba a cerebelului, la fel in ambele parti
    k=(N_==PO)&(y<-44.8)&(z>-33.6)&(np.abs(x)<13);N_[k]=CM # limita dreapta la y = -45, fara dungi de punte
    k=(N_==CM)&sus&(Bm<=.5)&(e<0)&(e>-3.5)&(np.abs(x)<5)&(z>zt-2);N_[k]=lob[k] # santul subtire dintre peduncul si lobul
    k=(N_==CM)&sus&(u<90)&(np.abs(x)<7.5)&(y>-46.5);N_[k]=lob[k] # santul dintre lingula si folia urmatoare
    k=sus&(Cm>.5)&(N_==PO)&(u>178);N_[k]=lob[k];N_[sus&gros&np.isin(N_,np.r_[PO,LS,LD,CM,et('^(nuclei-sensorii-nervi-trig|nucleus-parabr|locus-caer|mesenceph|colliculus-inf)')])]=0 # lichidul din cisterna si din sant nu are nume
    VQ=[NR['ventriculus-quartus'],NR['aqueductus-mesencephali']];v_=np.isin(B,VQ);k=(np.abs(x)<4)&gros&(N_==0)&(y>-37.4)&(z<-13);l,n=label(k|v_);c=np.unique(l[v_]);k&=np.isin(l,c)&(edt(~v_,sampling=.5)<=1.2);a_=aprop(N_,k,VQ,1.6);N_[k&(a_<65535)]=a_[k&(a_<65535)]
    for nm in(CM,PO,LS,LD): # firimituri de nume pe scoarta sau in peduncul: iau numele tesutului din jur
        l,n=label(N_==nm);c=np.bincount(l.ravel(),minlength=n+1);k=(c<70)[l]&(l>0)&(np.abs(x)<13)&(y<-34.5)&(y>-46.5);a_=aprop(N_,k,[CM,PO,LS,LD],2.);k&=a_<65535;N_[k]=a_[k]
    k=(N_==CM)&(u>np.where(x<0,146,162))&(z>-33)&(np.abs(x)<13)&(edt(~np.isin(N_,[LS,LD]))<=2);N_[k]=lob[k]
    k=(N_==0)&tes&(np.abs(x)<5.5)&(y>-38.6)&(z>-24);l,n=label(k);c=np.bincount(l.ravel(),minlength=n+1);k=(c>=6)[l]&k;k&=edt(edt(k)<1.5)>0;a_=aprop(N_,k,np.r_[PO,LS,LD,et('^(mesenceph|colliculus-inf)')],1.1);k&=a_<65535;N_[k]=a_[k]
    k=np.isin(N_,[LS,LD])&(u<np.where(x<0,126,141))&(u>97)&(z<-29.9)&(z>-35)&(y<-34.5)&(y>-40)&(np.abs(x)<16)&(np.abs(x)>8.4)&(edt(N_!=PO,sampling=.5)<=2.);l,n=label(k|(N_==PO));k&=np.isin(l,np.unique(l[N_==PO]));a_=aprop(N_,k,[PO,CM],3.);k&=a_<65535;N_[k]=a_[k] # substanta alba de sub lobul, langa punte
    for iy in np.unique(np.nonzero(k)[1]): # insulele de substanta alba ramase in punte, pe fiecare sectiune coronala
        l,n=label(N_[:,iy]==CM);c=np.bincount(l.ravel(),minlength=n+1);t=(c<40)[l]&(l>0)&(edt(~k[:,iy])<=3)&(u[:,iy]<150);t&=~(edt(~np.isin(N_[:,iy],[LS,LD]))<=1.1)|(edt(N_[:,iy]!=PO)<=1.1);N_[:,iy][t]=PO
    q=sus&(edt(~(sus&(Bm>.5)&(z<zt)),sampling=.5)<=1.)&(np.abs(x)>2.4) # colturi si dungi de o celula pe marginea pedunculului
    for _ in range(2):
        w=np.stack([gf((N_==c).astype(np.float32),1.1) for c in(CM,PO,LS,LD)]);t=w.max(0);n_=np.array([CM,PO,LS,LD],N_.dtype)[w.argmax(0)];own=np.choose(np.clip(np.searchsorted(np.sort([CM,PO,LS,LD]),N_),0,3),[w[i] for i in np.argsort([CM,PO,LS,LD])]);k=q&np.isin(N_,[CM,PO,LS,LD])&(own<.3)&(t>.5);N_[k]=n_[k]
    scrie(s,N_!=B,N_,'pedunculul superior, valul medular si foliile I-IV')
    # e. nucleii senzitivi ai trigemenului nu trec in lichid si nici pe scoarta cerebelului
    for sg,s_ in((-1,'s'),(1,'d')):
        s=loc(*sorted((sg*4.,sg*16.)),-45.,-30.,-38.,-22.);B=A[s].copy();u=gf(U5[s].astype(np.float32),.4);TR=np.isin(B,et('^nuclei-sensorii-nervi-trigemini-'+s_+'$'));LO=NR['lobuli-i-iv-cerebelli-'+s_];m=TR&(u<86);l,n=label(m);c=np.bincount(l.ravel(),minlength=n+1);m&=(c>=6)[l]
        r_=TR&~m;l,n=label(edt(r_)>1.);c=np.bincount(l.ravel(),minlength=n+1);c[0]=0;d=edt(l!=c.argmax(),sampling=.5);k=r_&(d>1.2);k|=r_&(u>(146 if sg<0 else 168))&(edt(B!=LO,sampling=.5)<=1.5);N_=B.copy();N_[m]=0;N_[TR&k]=0;q=TR&k;a_=aprop(N_,q,[LO,NR['pons']],2.);N_[q]=np.where(a_<65535,a_,B)[q];scrie(s,N_!=B,N_,'nucleii trigemenului in afara trunchiului, '+s_)
    # g. lichidul nu poarta nume: voxelii cu semnal de lichid pe scanarea bruta (46), legati de lichidul din jur, isi pierd numele de tesut sau il iau pe cel al ventriculului. Pragul fiecarei structuri: prag_lichid.json. Santurile dintre folii si circumvolutii raman cum sunt.
    import json;PL=json.load(open('/home/user/w/scripts/prag_lichid.json'));LI=np.array([not i or bool(re.match('ventric|aqued|canalis|plexus|recess|arteri|vena|dura|sinus|nervus',i)) for i in ID]);NU=np.array([bool(re.match('substantia-alba-lobi|stratum-sag|forceps-major|globus|gyr(?!us-dent)|sulc|lobul|cuneus|precun|polus|planum|isthmus|nodul|floccul|tonsil|uvula|pyramis-verm|vermis|medulla-spin|septum-pell',i)) for i in ID]);PR=np.array([80. if LI[i] else np.clip(46+.6*(PL.get(k,100)-46),57,90) for i,k in enumerate(ID)])
    M=np.zeros(A.shape,np.float32);ix=[np.floor((np.arange(U2.shape[2-k])*.2+OU[k]-(O[k]-.25))/.5+1e-6).astype(int) for k in range(3)];ok=[np.flatnonzero((i>=0)&(i<A.shape[2-k])) for k,i in enumerate(ix)];nz=np.zeros(Z)
    def red(a,i,n): s_=np.r_[0,np.flatnonzero(np.diff(i))+1];o_=np.zeros(a.shape[:-1]+(n,),np.float32);o_[...,i[s_]]=np.add.reduceat(a,s_,axis=-1)/np.diff(np.r_[s_,len(i)]);return o_
    for z_ in ok[2]: k=ix[2][z_];nz[k]+=1;M[k]+=red(red(np.asarray(U2[z_,ok[1][0]:ok[1][-1]+1,ok[0][0]:ok[0][-1]+1]).astype(np.float32),ix[0][ok[0]],X).T,ix[1][ok[1]],Y).T
    M/=np.maximum(nz,1)[:,None,None];dk=(M<PR[A])&(M>20);l,n=label(dk);c=np.bincount(l.ravel(),LI[A].ravel(),n+1);c[0]=0;t=(c>=6)[l]&~LI[A]&~NU[A];CH=NR['chiasma-opticum'];t&=(A!=CH)|(edt(A==CH)<=2.1)
    d=edt(~LI[A]);t&=edt(~(t&(d>=1.9)))<=2.5;c,n=label(t);t&=(np.bincount(c.ravel())>=4)[c];ix=edt(~(dk&LI[A]),return_distances=False,return_indices=True);pune(t,A[tuple(ix)],'lichid cu nume de tesut')
    # cisternele cu vase si fire de pie: tesutul adevarat este cel mai gros de 1,2 mm; ce ramane in afara lui si comunica cu lichidul nu tine de structurile groase din jur
    GR=et('^(basis-ped|mesenceph|area-(tegm|trans)|corpus-(mamm|genic)|nucleus-(pulv|tegm|paraf|mediod|tubero|arcu|limit|raphes|interped)|thalamus|pons|nuclei-pontis|medulla-ob|colliculus|substantia-(nigra|grisea-cent)|cornu-amm|subiculum|presub|parasub|hippocampus|gyrus-dent|lamina-med|hypothal|regio-hyp|area-hyp)');s=loc(-33,33,-50,14,-62,12)
    f,J,g=fin(s,1.);T=J>76;co=edt(T)>=3.;l,n=label(co);c=np.bincount(l.ravel());c[0]=0;co=(c>5000)[l];del l,T;T=edt(~co)<=3.4;del co;r=media(~T,f,A[s].shape);del T
    J0=fin(s,.01)[1];sd=np.sqrt(np.maximum(gf(J0*J0,1.2)-gf(J0,1.2)**2,0));del J0;co=edt((J>76)&(sd<15))>=1.5;del J,sd;l,n=label(co);c=np.bincount(l.ravel());c[0]=0;co=(c>5000)[l];del l;T=edt(~co)<=5.;del co;r2=media(~T,f,A[s].shape);del f,T # plasa deasa de vase: semnal neuniform
    B=A[s].copy();nt=(r>.6)|(r2>.6)&np.isin(B,np.r_[np.flatnonzero(LI),et('^(basis-ped|area-(tegm|trans)|corpus-(mamm|genic)|nucleus-(pulv|paraf|limit)|cornu-amm|subiculum|presub|parasub|hippocampus|gyrus-dent|lamina-med)')]);l,n=label(nt);c=np.bincount(l.ravel(),(LI[B]&(M[s]<62)).ravel(),n+1);c[0]=0;q=(c>=20)[l]&np.isin(B,GR);t2=np.zeros(A.shape,bool);t2[s]=q
    c,n=label(t2);t2&=(np.bincount(c.ravel())>=4)[c];pune(t2,A[tuple(ix)],'cisterne cu nume de tesut');t|=t2
    c,n=label(~LI[A]&~NU[A]);k=np.bincount(c.ravel());j=np.unique(c[dil(t)&(c>0)]);j=j[k[j]<=12];k=np.isin(c,j)&(c>0);pune(k,A[tuple(ix)],'fire ramase singure in lichid');np.savez_compressed('/home/user/w/out/lichid_vol.npz',m=t|k)
    # h. genunchiul capsulei interne langa linia mediana: aceeasi limita in stanga si in dreapta (media celor doua), pana la 10 mm de linia mediana, apoi trecere treptata spre limita fiecarei parti
    s=loc(-16.,16.,-16.,16.,-6.,15.);B=A[s].copy();x,y,z=gr(s);K3=('capsula-interna-crus-anterius','capsula-interna-genu','capsula-interna-crus-posterius');CC={g_:[NR[k_+'-massa-alba-'+g_] for k_ in K3] for g_ in 'sd'};Pg={}
    for g_ in 'sd': ix=edt(~(np.isin(B,CC[g_])&((x<0) if g_=='s' else (x>0))),return_distances=False,return_indices=True);E_=B[tuple(ix)];Pg[g_]=np.stack([gf((E_==k_).astype(np.float32),2.) for k_ in CC[g_]])
    w=np.clip((13-np.abs(x))/3,0,1)*.5
    for g_,o_ in('sd','ds'): V=(1-w)*Pg[g_]+w*Pg[o_][...,::-1];m=np.isin(B,CC[g_])&(w>0);scrie(s,m,np.array(CC[g_])[V.argmax(0)],'genunchiul capsulei, aceeasi limita in ambele parti, '+g_)
    B=A[s].copy();q=np.isin(B,[CC['s'][0],CC['d'][0]])&(np.abs(x)>6)&(np.abs(x)<14)&(y>2.2)&(y<5.6)&(z>0)&(z<12) # o limba a bratului anterior ramasa medial de genunchi: tine de genunchi
    for g_,sg in(('s',-1),('d',1)): G_=(B==CC[g_][1]);G_=G_ if sg>0 else G_[...,::-1];l_=(np.cumsum(G_[...,::-1],-1)[...,::-1]>=3);l_=l_ if sg>0 else l_[...,::-1];m=q&(B==CC[g_][0])&l_;scrie(s,m,CC[g_][1],'limba medial de genunchi, '+g_)
    # i. pedunculii cerebrali: tesutul inchis fara nume dintre substanta neagra, baza pedunculului si pia
    s=loc(-22.,22.,-21.,-6.,-24.,-7.);B=A[s].copy();DN=np.isin(B,et('^(basis-ped|substantia-nigra)'));x=gr(s)[0];t=(B==0)&(M[s]>=70)&(M[s]<112)&(np.abs(x)>6.2);t&=edt(~(edt(t|DN)>=2.8))<=2.8;l,n=label(t);c=np.bincount(l.ravel(),dil(DN).ravel(),n+1)>=2;c[0]=False;t=c[l];ix=edt(~DN,return_distances=False,return_indices=True);scrie(s,t,B[tuple(ix)],'tesut fara nume in pedunculii cerebrali')
    # f. bucati mici ramase departe (peste 4 mm) de forma 3D a structurii cu acelasi nume: iau numele tesutului care le inconjoara
    os.environ.setdefault('ATLAS','/home/user/w/site/data/');from citire import S as ST,ia;from common import Ti,ap;from scipy.spatial import cKDTree;SI={q_['id']:q_ for q_ in ST}
    INT=re.compile('^(thalamus|hippocampus|mesencephalon|pons|medulla-ob|hypothalamus|corpus-amygdal|cerebellum|ventric|aquaed|aqueduct|plexus)');VE_=np.r_[0,et('^(ventric|aqueduct|plexus|glandula|chiasma|tractus-opt|nervus|neurohypo|infundib)')];gata=0;ndep=[]
    for i,o_ in enumerate(find_objects(A.astype(np.int32))):
        if o_ is None or INT.match(ID[i+1]) or not SI.get(ID[i+1]): continue
        l,n=label(A[o_]==i+1,np.ones((3,3,3)))
        if n<2: continue
        c=np.bincount(l.ravel());c[0]=0;mic=np.flatnonzero((c>0)&(c<320));mic=mic[mic!=c.argmax()]
        if not len(mic): continue
        try: T_=cKDTree(ap(Ti,np.asarray(ia(SI[ID[i+1]])[0],float)))
        except Exception: continue
        for j in mic:
            q=np.argwhere(l==j)+[w.start for w in o_];d=np.median(T_.query(O+q[:,::-1]/2)[0])
            if d<4: continue
            s=tuple(slice(max(int(a_)-7,0),int(b_)+8) for a_,b_ in zip(q.min(0),q.max(0)));B=A[s];m=np.zeros(B.shape,bool);m[tuple((q-[w.start for w in s]).T)]=True;ok=~np.isin(B,np.r_[VE_,i+1]);C_=np.unique(B[dil(m,iterations=2)&ok])
            if not len(C_): continue
            u=U5[s].astype(np.float32);um=float(np.median(u[m]));V=np.stack([gf(((B==k_)&~m).astype(np.float32),1.3)*np.exp(-((float(np.median(u[(B==k_)]))-um)/45)**2) for k_ in C_]);n_=C_[V.argmax(0)];scrie(s,m,n_,'departe de forma lui: '+ID[i+1]+' '+str((O+q.mean(0)[::-1]/2).round(1).tolist()));gata+=len(q)
    print('bucati departe de forma lor',gata/8,'mm3')
if __name__=='__main__':
    import sys,json
    A=np.load(sys.argv[1]).copy();ID=['']+[s['id'] for s in json.load(open('/home/user/w/site/data/atlas.json'))['structuri']];U5=np.load('/home/user/w/ex/u5.npy',mmap_mode='r')
    def pune(m,n,nume,cls=3):
        m=m&(n!=A)&(n!=65535);u,c=np.unique(np.c_[A[m],n[m]],axis=0,return_counts=True);print(nume,m.sum()/8,'mm3',[(ID[a],ID[b],k/8) for (a,b),k in zip(u,c)]);A[m]=n[m]
    pas(A,ID,U5,pune);np.save(sys.argv[2],A)
