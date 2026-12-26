import sys;sys.path.insert(0,'/home/user/w/scripts/fata_mediala');import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): from cg4 import *
from scipy.ndimage import grey_dilation
w=np.load('/home/user/w/ex/fm/cg_w.npz')['w'];D=lambda m:edt(m,sampling=H).astype(np.float32)
LOW=et('^(septum|fornix|corpus-forn|columna|ventric|plexus|nucleus|commiss|stria|hypoth|mesenc|tela|genu-caps|capsula|crus|pars|globus|putamen|area-hypo|regio)')
CA=np.where((yy<-40)&(zz>7),gf(CA.astype(np.float32),2.4)>.5,CA) # langa spleniu marginea corpului calos fara treptele etichetelor
# fata dorsala a corpului calos, de unde se masoara inaltimea
dCA=D(~CA);CAz=np.where((CA&(np.abs(xx)<4)).any((0,2)),(CA&(np.abs(xx)<4)).any(2)[::-1].argmax(0),0);zt=Zv[len(Zv)-1-CAz];zt=np.where((CA&(np.abs(xx)<4)).any((0,2)),zt,np.nan);last=np.nanmax(Yv[~np.isnan(zt)]);zt=np.interp(Yv,Yv[~np.isnan(zt)],zt[~np.isnan(zt)]);zt=np.where(Yv>30,np.minimum(zt,np.interp(Yv,[30,34,40],[8,6,2])),zt)
print('genunchi y',last,[(int(y),round(float(np.interp(y,Yv,zt)),1)) for y in range(-44,48,8)])
ss=lambda t:np.clip(t,0,1)**2*(3-2*np.clip(t,0,1))
sub=(zz<np.interp(np.clip(yy,-53,56),Yv,zt)-3)&(yy<30) # sub corpul calos: nimic nou
Wz=(ss((yy+44)/2.6)*ss((51-yy)/6)*ss((zt[None,:,None]+np.interp(yy,[-17,-6],[9,21])-zz)/5)*ss((zz+9)/6)*ss((10.5-np.abs(xx))/3)).astype(np.float32)
Wz=np.where(sub&(yy<26),0,Wz)
# in spatele spleniului: numai banda de langa corpul calos (santul de sablon trecea prin mijlocul scoartei istmului)
gs_=gf(dCA,2.);gy_,gz_=np.gradient(gs_,axis=1),np.gradient(gs_,axis=0);sp_=np.where(dCA>0,(gz_*.35-gy_)/(np.hypot(gy_,gz_)+1e-6),1);Ws=(ss((5.6-gf(dCA,1.))/2.2)*ss((-41-yy)/2)*ss((zz-8)/3)*ss((10.5-np.abs(xx))/3)*gf(ss((sp_+.1)/.4),1.)*(yy<-40.5)).astype(np.float32);Wz=np.maximum(Wz,Ws)
foot=D(~(SC))
def nou(iO,p): # p=1 stanga, 2 dreapta
    tis=(G>-1)|dil(opn(WM|CA,iterations=1),iterations=1)&(G>45);cs=~tis;v=(A==0)&(np.abs(xx)<6);cs|=v
    ax=np.abs(xx);up=~CA&~LOW # domeniul de deasupra corpului calos
    # fante vechi (santuri inchise): subtiri pe z sau pe y
    out=~iO;gs=gf(dCA,1.5);gy=np.gradient(gs,axis=1);gz=np.gradient(gs,axis=0);n_=np.hypot(gy,gz)+1e-6;gy/=n_;gz/=n_;I3=np.nonzero(out&(w==p)&up&(Wz>0));K_=np.stack(I3,1).astype(float);d_=np.stack([gz[I3],gy[I3],0*gy[I3]],1);dd=[]
    for sg in(1,-1): # grosimea golului pe directia care se departeaza de corpul calos
        t_=np.full(len(K_),9.)
        for u_ in np.arange(2.1,0,-.15): q_=np.round(K_+sg*d_*u_/H).astype(int);q_=np.clip(q_,0,np.array(S)-1);t_=np.where(iO[q_[:,0],q_[:,1],q_[:,2]],u_,t_)
        dd.append(t_)
    sl=np.zeros(S,bool);sl[I3]=dd[0]+dd[1]<=2.1
    jos=(dCA<4.2)&(foot<1.2)   # santul vechi al corpului calos, prea sus: se inlocuieste
    sl_jos=sl&jos;sl&=~jos;l,n=label(sl);c=np.bincount(l.ravel());c[0]=0;sl=c[l]>40
    # fanta se prelungeste spre fisura prin banda adaugata
    xs=xx if p==2 else -xx;o_=np.argsort(xs.ravel());med=np.zeros_like(sl)
    s=sl[:,:,o_];b=(out&(w==p)&up)[:,:,o_];r=np.zeros(S[:2],bool)
    for i in range(S[2]-1,-1,-1): r=(r&b[:,:,i])|s[:,:,i];med[:,:,i]=r
    ext=np.zeros_like(sl);ext[:,:,o_]=med
    # santul corpului calos: intre scoarta si corpul calos, pana la 1 mm de varful girului
    itf=dil(SC,iterations=1)&dil(CA,iterations=1)&(D(~WM)>1.2)&(w==p)
    trans=(Wz>.001)&(Wz<.98)&(yy<-99);so=sl_jos;ds,ix=edt(~so,sampling=H,return_indices=True);carve=trans&up&(w==p)&(ds+dCA<=dCA[tuple(ix)]+.35)&(D(~WM)>.6)
    q=np.load('/home/user/w/ex/fm/cg_v.npz');bt=q['bt'].astype(np.float32);from scipy.ndimage import maximum_filter as mxf;va=(bt>11)&(bt>.5*mxf(bt,5))&up&~dil(WM,iterations=2)|(G<92)&~deep&up;va&=(w==p);l,n=label(va,np.ones((3,3,3)));fz=np.zeros(n+1,bool);fz[np.unique(l[dil(w!=p,iterations=2)&(G<120)])]=True;fz[0]=False;va=fz[l];sb=va&~opn(va,np.ones((3,3,3)));va|=dil(sb)
    va|=clo(np.pad(va,6),iterations=4)[6:-6,6:-6,6:-6]&(w==p)&up&~dil(WM,iterations=1);dv=D(~va);xl=np.abs(xx)>2.2
    ext=ext&(np.where(yy<-39,Wz<.5,Wz<.98)|(dv<1.4)&xl)|va;FI=dil(clo(np.pad(itf,6),iterations=3)[6:-6,6:-6,6:-6]&up)|itf|va
    I=np.where(up,(w==p)&tis&~cs&~ext&~itf&~carve,iO&~itf&~(cs&(w>0)&(dCA<1.)&(np.abs(xx)<6)&(zz>zt[None,:,None]-3)))
    I=opn(I,iterations=1)|I&deep;l,n=label(I);c=np.bincount(l.ravel());c[0]=0;I=l==c.argmax()
    return I,ext,FI&(w==p),carve
if __name__=='__main__':
    R={}
    for h,iO,p in(('L',iL,1),('R',iR,2)): I,e,t,c=nou(iO,p);R[h]=I;R['e'+h]=e;R['i'+h]=t;R['c'+h]=c;print(h,'nou in plus',((I&~iO)*Wz).sum()*H**3,'in minus',((iO&~I)*Wz).sum()*H**3)
    R['W']=Wz;np.savez_compressed('/home/user/w/ex/fm/cg_n.npz',**R);W1=Wz>.5
    vezi('/home/user/w/ex/fm/k7.png',[(R['L']&W1,(255,160,60),0),(R['R']&W1,(90,170,255),0),(R['iL']|R['iR'],(255,0,255),0),(R['cL']|R['cR'],(0,255,0),0),(iL,(255,0,0),1),(iR,(0,0,255),1)],[-40,-36,-32,-28,-24,-20,-16,-12,-8,-2,1,4,8,16,24,30,36,42],zc,lambda y:zc(y)+30)
    vezi('/home/user/w/ex/fm/k8.png',[(R['eL']|R['eR'],(255,0,255),0),(R['cL']|R['cR'],(0,255,0),0),(iL,(255,0,0),1),(iR,(0,0,255),1),(w==1,(255,255,0),1)],[-44,-42,-40,-38,-36,-34,-32,-30,-28,-26,-24,-22,-20,-18,-14,-10,-5,0],zc,lambda y:zc(y)+30)
