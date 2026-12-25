# Pasul 2: conturul fin, la 0,2 mm. Suprafata trece pe unde intensitatea este la jumatate intre interior si exterior; claustrul si puntile cenusii caudolenticulare se cauta ca foi, respectiv fire luminoase in substanta alba -> ex/ad2_{s,d}.npz
import sys;sys.path.insert(0,'/home/user/w/scripts');A2=sys.argv[1:];sys.argv=['x','nimic']
from ad1 import *
from scipy.ndimage import binary_fill_holes,distance_transform_edt
from scipy.ndimage import median_filter,map_coordinates
import cv2
h=.2
FIN=dict(caudat=(.7,.35,1),putamen=(.9,.5,1),palid=(.8,.5,-1),talamus=(1.4,.8,1),hipocamp=(1.1,.4,1),amigdala=(1.2,.9,1),subtalamic=(.6,.4,-1),neagra=(.8,.5,-1),rosu=(.8,.6,-1),hipotalamus=(1.,.8,1)) # inchidere, deschidere (mm), +1 mai luminos decat vecinii
def mare2(a): return zoom(a.astype(np.float32),2,order=1,grid_mode=True,mode='nearest')
def cute(m): l,q=label(m);c=np.bincount(l.ravel());c[0]=0;return l==c.argmax()
if __name__=='__main__':
    sd=A2[0];u,o=scan(sd);u=u.astype(np.float32);z=np.load(X+f'ad1_{sd}.npz');L=z['L'].copy();I=u.reshape(L.shape[0],2,L.shape[1],2,L.shape[2],2).mean((1,3,5));say(L.shape)
    n4=np.array(L.shape)[::-1];oo=o+.1;sh=u.shape;R=np.zeros(sh,np.uint8);AD=list(FIN);Fl={}
    f4=lambda a:a.reshape(a.shape[0]//4,4,a.shape[1]//4,4,a.shape[2]//4,4).mean((1,3,5));mr=lambda a:zoom(np.pad(a,1,mode='edge'),4,order=1,grid_mode=True,mode='nearest')[4:-4,4:-4,4:-4]
    def med(m): m=m.astype(np.float32);b=lambda a:gf(a,1.6)+.02*gf(a,5)+2e-4*gf(a,16);return mr(b(f4(m*I))/(b(f4(m))+1e-9))
    csf=L==0;Us=gf(u,.8);Um=gf(u,1.6);g0=L.copy()
    IT,LT,CT=I,L,csf
    def med0(m): m=m.astype(np.float32);b=lambda a:gf(a,1.6)+.02*gf(a,5)+2e-4*gf(a,16);return mr(b(f4(m*IT))/(b(f4(m))+1e-9))
    for a in AD:
        cl,de,sg=FIN[a];k=[NM.index(q) for q in(['palid_l','palid_m'] if a=='palid' else [a])];m=np.isin(LT,k)
        if a=='caudat': de=.5
        bb=np.nonzero(m);Q=tuple(slice(max(0,(x.min()-14)//4*4),min(N_,(x.max()+18)//4*4)) for x,N_ in zip(bb,LT.shape));q=tuple(slice(2*c.start,2*c.stop) for c in Q);m,I,L,csf=m[Q],IT[Q],LT[Q],CT[Q]
        def med(m): m=m.astype(np.float32);b=lambda a:gf(a,1.6)+.02*gf(a,5)+2e-4*gf(a,16);return mr(b(f4(m*I))/(b(f4(m))+1e-9))
        i=E(E(~m)<=cl)>cl;i&=(L<=1)|m if a!='hipocamp' else ~np.isin(L,[2,9]);i=binary_fill_holes(i) # inchidere
        dd=E(i);j=dd>de;i&=E(~cute(j))<=de+.15;i&=(~csf)|(a=='hipocamp')&(E(csf)<.5);m4=i
        ex=(E(~m4)<2.4)&~m4&~csf;mi=med(m4&(dd>.5));me=med(ex);df=np.where((mi-me)*sg<8,8*sg,mi-me)
        s=np.clip(((Us if a in('caudat','putamen') else Um)[q]-mare2(mi+me)/2)/mare2(df)*2,-1,1)
        p=mare2(gf(m4.astype(np.float32),1.));sdf=E(p>.5,h)-E(p<=.5,h);bd=np.clip(1.3-np.abs(sdf),0,1)
        f=np.clip(sdf/.9,-1,1)+1.1*s*bd
        f=np.where(u[q]<np.clip(.40*mare2(gf(I,12)),28,55),-1.,f);f=gf(f,.9 if a in('caudat','putamen') else 1.2)
        if a=='hipocamp': c=gf((u[q]<45).astype(np.float32),1.2);f=np.where(c>.5,-np.abs(f)-.1,f)
        w=binary_fill_holes(cute(f>0));f=np.where((f>0)&~w,-.05,np.where(w&(f<=0),.05,f));Fl[a]=(q,f.astype(np.float32));say(a,'0,4:',int(m.sum()*H**3),'inchis',int(m4.sum()*H**3),'fin:',int(w.sum()*h**3))
    I,L,csf=IT,LT,CT
    # suprapuneri: castiga campul mai mare
    B=np.full(sh,0.,np.float32)
    for k,a in enumerate(AD): q,f=Fl[a];c=f>B[q];R[q][c]=k+1;B[q][c]=f[c]
    # foi si fire luminoase; capsula externa (foaie intunecata) desparte putamenul de claustru
    k_=lambda a:AD.index(a)+1;x=np.abs(o[0]+h*np.arange(sh[2]));y=o[1]+h*np.arange(sh[1]);zz=o[2]+h*np.arange(sh[0]);ii=np.flatnonzero((x>9)&(x<44));jj=np.flatnonzero((y>-32)&(y<30));kk=np.flatnonzero((zz>-22)&(zz<34));q=tuple(slice(v[0],v[-1]+1) for v in(kk,jj,ii))
    r=R[q];U=u[q];x,y,zz=x[ii][None,None],y[jj][None,:,None],zz[kk][:,None,None];mw=mare2(med0(L==1))[q];mg=mare2(med0(L==NM.index('putamen')))[q];ct=np.maximum(mg-mw,25);cx=mare2((L==2).astype(np.float32))[q]>.5
    from skimage.feature import hessian_matrix,hessian_matrix_eigvals
    def foaie(s_): e=hessian_matrix_eigvals(hessian_matrix(U,sigma=s_,order='rc',use_gaussian_derivatives=False)).astype(np.float32)*s_*s_/ct;return np.maximum(-e[2]-np.maximum(np.abs(e[1]),0)*.6,0),np.maximum(e[0]-np.abs(e[1])*.6,0)
    B1,N1=foaie(1.7);B2,N2=foaie(3.2);say('foi')
    Pu=r==k_('putamen');Ga=r==k_('palid');Cd=r==k_('caudat');Th=r==k_('talamus');de=E(~(E(Pu,h)>1.6),h);lat=x>25.5 # latura spre insula
    val=(np.maximum(N1,N2)>.075)|(U<mw+.12*ct);nuc=Pu&~(val&lat);nuc=cute(E(nuc,h)>.5);nuc=(E(~nuc,h)<.62)&Pu;pr=E(cx,h);l,qn=label(Pu&~nuc&~lat);
    dx=E(~cx,h);rest=Pu&~nuc;l,qn=label(rest&~val);c=np.bincount(l.ravel());c[0]=0;med_y=np.zeros(qn+1);dm=np.full(qn+1,0.);np.maximum.at(dm,l.ravel(),dx.ravel());sup=np.bincount(l.ravel(),((y<-11)|(x<24)|(zz>14)).__and__(dx>.5).astype(float).ravel(),minlength=qn+1)/np.maximum(c,1);ins=((c>25)&(sup>.85)&(dm>1.2))[l] # insulele posterioare ale putamenului raman
    P2=nuc|ins;un=P2|Ga;g_=(E(E(~un,h)<=2.4,h)>2.4)&(r==0)&~un&~cx&(E(~Ga,h)<4)&(E(~P2,h)<3)&(x<27);un|=g_;UU=un.copy()
    for ax_ in(0,1,2):
        for v_ in range(un.shape[ax_]):
            s_=[slice(None)]*3;s_[ax_]=v_;s_=tuple(s_);UU[s_]|=binary_fill_holes(un[s_])
    idx=np.arange(un.shape[2]);PF=P2[:,:,::-1] if sd=='s' else P2;GF=Ga[:,:,::-1] if sd=='s' else Ga;are=PF.any(2)&GF.any(2);gl=np.where(are,un.shape[2]-1-np.argmax(GF[:,:,::-1],2),9999);pl=np.where(are,un.shape[2]-1-np.argmax(PF[:,:,::-1],2),-1);RD=(idx>=gl[...,None])&(idx<=pl[...,None]);UU|=(RD[:,:,::-1] if sd=='s' else RD) # intre palid si marginea laterala totul este putamen
    g_=UU&~Ga&((r==0)|Pu)&~cx;P2=cute(gf((g_|nuc).astype(np.float32),1.)>.5)|ins;say('putamen',Pu.sum()*h**3,'nou',P2.sum()*h**3)
    r[Pu]=0;r[P2&((r==0)|Pu)]=k_('putamen');Pu=r==k_('putamen');dp,dc=E(~Pu,h),E(~Cd,h)
    gol=(r==0)&~cx&(U>mw*.75);dG=E(~Ga,h);dT=E(~Th,h)
    # claustrul: o foaie; pe fiecare raza latero-mediala dintre putamen si scoarta insulei se cauta varful de lumina, iar pozitia lui se netezeste pe suprafata
    fl=(lambda a:a[:,:,::-1]) if sd=='s' else (lambda a:a) # indicele creste spre lateral
    V=fl(gf(U,(1.5,1.5,.6)));Pf,Cf,Rf,xf=fl(Pu),fl(cx),fl(r>0),np.abs(x[0,0]);xf=xf[::-1] if sd=='s' else xf;nx=V.shape[2];ax_=np.arange(nx)
    hp=Pf.any(2);xp=np.where(hp,nx-1-np.argmax(Pf[:,:,::-1],2),0).astype(float);ix=distance_transform_edt(~hp,return_distances=False,return_indices=True);dz=distance_transform_edt(~hp)*h;xp=gf(median_filter(xp[tuple(ix)],5),3)
    dupa=Cf&(ax_>xp[...,None]+3);hc=dupa.any(2);xc=np.where(hc,np.argmax(dupa,2),nx).astype(float)
    d2=-(np.roll(V,-3,2)+np.roll(V,3,2)-2*V)/fl(ct*np.ones_like(U));ok3=(ax_>xp[...,None]+2.5)&(ax_<xc[...,None]-2.5)&(xf>22);sc_=np.where(ok3,d2,-9);bun=hc&(dz<3.5)&((xc-xp)>8)&((xc-xp)<50)
    x0=sc_.argmax(2).astype(float);wt=np.clip(sc_.max(2),0,.3)*bun
    for s_,lim in((9,12),(7,8),(5,5),(4,4)):
        xs=gf(x0*wt,s_)/(gf(wt,s_)+1e-6);xs=np.where(gf(wt,s_)>1e-4,xs,(xp+xc)/2);sw=np.where(np.abs(ax_-xs[...,None])<=lim,sc_,-9);x0=np.where(sw.max(2)>-5,sw.argmax(2),xs);wt=np.clip(sw.max(2),0,.3)*bun
    xs=gf(x0*wt,2.5)/(gf(wt,2.5)+1e-6);J,K_=np.meshgrid(np.arange(V.shape[1]),np.arange(V.shape[0]));T_=np.arange(-14,14.1,.5);pr=map_coordinates(V/fl(ct*np.ones_like(U)),[np.repeat(K_[...,None],len(T_),2),np.repeat(J[...,None],len(T_),2),xs[...,None]+T_],order=1,mode='nearest');m0=len(T_)//2;pk=pr[...,m0-2:m0+3].max(2)
    # minimele de o parte si de alta (pana la putamen, respectiv scoarta) si latimea la jumatatea inaltimii
    lim1=xs-xp;lim2=xc-xs;L1=np.where((-T_[:m0+1]<=np.maximum(lim1,2)[...,None]),pr[...,:m0+1],9);L2=np.where(T_[m0:]<=np.maximum(lim2,2)[...,None],pr[...,m0:],9);a1,a2=L1.min(2),L2.min(2);con=pk-np.maximum(a1,a2)
    t1,t2=(pk+a1)/2,(pk+a2)/2;w1=np.where(pr[...,:m0+1][...,::-1]<t1[...,None],-T_[:m0+1][::-1],99).min(2);w2=np.where(pr[...,m0:]<t2[...,None],T_[m0:],99).min(2);w1=np.clip(median_filter(w1,5),.8,6);w2=np.clip(median_filter(w2,5),.8,6)
    m2=gf((bun&(con>.025)).astype(np.float32),2.)>.5;l,qn=label(m2);c=np.bincount(l.ravel());c[0]=0;m2=(c>.05*c.max())[l];m2=distance_transform_edt(distance_transform_edt(~m2)<=6)>6;m2=binary_fill_holes(m2);m2=gf(m2.astype(np.float32),3.)>.5;l,qn=label(m2);c=np.bincount(l.ravel());c[0]=0;m2=l==c.argmax();tm=np.clip(distance_transform_edt(m2)/4,0,1);w1,w2=gf(w1,1.5)*tm,gf(w2,1.5)*tm
    F=np.minimum(ax_-(xs-w1)[...,None],(xs+w2)[...,None]-ax_);Cl=fl((F>0)&m2[...,None])&(r==0)&~cx;say('claustru',round(Cl.sum()*h**3),'arie mm2',round(m2.sum()*h*h),'grosime',round(np.median((w1+w2)[m2])*h,2))
    rr=(gf(U,1.)-gf(U,6))/ct;p_=gol&~Cl&(dp+dc<15)&(rr>.13)&(dT>1.5)&(dG>.5)&(zz>-7)&(x<33)&(dp<13);l2,qn=label(p_,np.ones((3,3,3)));c=np.bincount(l2.ravel());c[0]=0;dpm=np.full(qn+1,99.);np.minimum.at(dpm,l2.ravel(),dp.ravel());dcm=np.full(qn+1,99.);np.minimum.at(dcm,l2.ravel(),dc.ravel());ok=(c>60)&(np.minimum(dpm,dcm)<1.);p_=ok[l2];say('punti',qn,int(ok.sum()),round(p_.sum()*h**3,1))
    R[q]=r;pu=np.zeros(sh,bool);pu[q]=p_;C=np.zeros(sh,bool);C[q]=Cl
    np.savez_compressed(X+f'ad2_{sd}.npz',L=R,o=o,h=.2,pu=pu,cl=C,**{'f_'+a:np.clip(f*100,-120,120).astype(np.int8) for a,(q,f) in Fl.items()},**{'q_'+a:np.array([[s.start,s.stop] for s in q]) for a,(q,f) in Fl.items()});say('gata')
