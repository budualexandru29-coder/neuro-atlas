import sys;sys.path.insert(0,'/home/user/w/scripts/fata_mediala');import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): from cg6 import *
from scipy.spatial import cKDTree
from skimage.measure import marching_cubes as mcub
XX='/home/user/w/ex/'
def semn(V,F,iO): # distanta cu semn (+ inauntru) pana la suprafata veche
    lo=o-3;hi=o+(np.array(S[::-1])-1)*H+3;t=V[F];k=((t.min(1)<hi)&(t.max(1)>lo)).all(1);t=t[k];n=np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]);ar=np.linalg.norm(n,axis=1);n/=np.maximum(ar,1e-12)[:,None];r=np.random.default_rng(1);m=np.maximum((ar/2/.012).astype(int),1);i=np.repeat(np.arange(len(t)),m);a=r.random((len(i),2));f=a.sum(1)>1;a[f]=1-a[f];p=t[i,0]+a[:,:1]*(t[i,1]-t[i,0])+a[:,1:]*(t[i,2]-t[i,0])
    P=np.stack(np.meshgrid(Zv,Yv,X,indexing='ij'),-1)[...,::-1].reshape(-1,3);d,j=cKDTree(p).query(P,distance_upper_bound=2.5,workers=4);ok=np.isfinite(d);s=np.where(iO.ravel(),1,-1);out=s*2.5;jj=j[ok];pl=((P[ok]-p[jj])*n[i[jj]]).sum(1);e=np.where(d[ok]<.5,np.abs(pl),d[ok]);out[ok]=s[ok]*e;return out.reshape(S).astype(np.float32)
q=np.load('/home/user/w/ex/fm/cg_n.npz');W=q['W'];R={}
for h,iO in(('L',iL),('R',iR)):
    P=np.load(XX+f'fm/bk/pial_{h}.npz');V,F=P['v'].astype(float),P['f'].astype(np.int64);fo=semn(V,F,iO);I=q[h];fn=np.clip(edt(I,sampling=H)-edt(~I,sampling=H),-2.5,2.5);fn-=np.sign(fn)*H/2;fn=gf(fn,.38/H);fa=np.clip(edt(~q['i'+h],sampling=H)-.45,-.45,2.5);fn=np.minimum(fn,gf(fa,.25/H));f=(1-W)*fo+W*fn
    # santul corpului calos in spatele spleniului ramane deschis pe toata lungimea, fara punti intre scoarta si corpul calos
    sc_=gf(np.where(CA,-edt(CA,sampling=H),edt(~CA,sampling=H)),1.);f_c=np.maximum(np.abs(sc_-.3)-.4,gf(foot,1.)-.9);w_=ss((-39-yy)/1.5)*ss((zz-9)/2)*ss((9.5-np.abs(xx))/2);f=(1-w_)*f+w_*np.minimum(f,f_c)
    if h=='L': # santul scurt de deasupra spleniului: pe scanare este o fanta subtire care se deschide in cisterna pericaloasa; sablonul avea alaturi un sant fals
        A_,B_=np.array([-45.6,31.2]),np.array([-40.7,23.2]);d_=B_-A_;u_=np.clip(((yy-A_[0])*d_[0]+(zz-A_[1])*d_[1])/(d_@d_),0,1);dl=np.hypot(yy-A_[0]-u_*d_[0],zz-A_[1]-u_*d_[1]);f_s=np.hypot(np.maximum(-3.4-xx,0),dl)-.42
        F_=np.load('/home/user/w/ex/fm/cg_v.npz')['F'];t_=(F_>128)&(w==1)&~dil(CA,iterations=2)&(zz<34);b_=np.clip(edt(t_,sampling=H)-edt(~t_,sampling=H),-2.5,2.5);b_-=np.sign(b_)*H/2;b_=gf(b_,.4/H);w_=ss((4.8-dl)/1.6)*ss((30.6-zz)/2)*ss((zz-21.8)/1.2)*ss((xx+5.6)/1.2);f=(1-w_)*f+w_*np.minimum(np.maximum(f,b_),f_s)
    # pe unde nou = vechi (sub 0,25 mm) ramane exact cel vechi
    dif=(np.abs(np.clip(f,-1,1)-np.clip(fo,-1,1))>.25)&(W>.01)&((np.abs(f)<.6)|(np.abs(fo)<.6));dif=opn(dif,np.ones((2,2,2)));l,n=label(dif);c=np.bincount(l.ravel());c[0]=0;print(h,'bucati schimbate',[(round(x*H**3),(np.argwhere(l==i).mean(0)*H+o[::-1])[::-1].round().tolist()) for i,x in sorted(enumerate(c),key=lambda a:-a[1])[:14] if x]);R['f'+h]=f.astype(np.float32);R['o'+h]=fo;R['d'+h]=dif
np.savez_compressed('/home/user/w/ex/fm/cg_f.npz',**R)
def linii(out,ys,k=5,col=6,xr=(-12,12)):
    from skimage.measure import find_contours
    from PIL import ImageDraw
    Fv=np.load('/home/user/w/ex/fm/cg_v.npz')['F'];T=[];xa,xb=[int((a-o[0])/H) for a in xr]
    for y in ys:
        j=int(round((y-o[1])/H));a,b=max(int((zc(y)-o[2])/H),0),int((zc(y)+30-o[2])/H);g=Fv[a:b,j,xa:xb][::-1].repeat(k,0).repeat(k,1);im=np.stack([g]*3,-1);r=Image.fromarray(im.copy());D_=ImageDraw.Draw(r)
        for m,c in((R['oL'],(255,170,120)),(R['oR'],(120,190,255)),(R['fL'],(255,0,0)),(R['fR'],(0,60,255))):
            for l in find_contours(m[a:b,j,xa:xb],0): D_.line([(float(x+.5)*k,float(b-a-1-z+.5)*k) for z,x in l],fill=c,width=2)
        T.append(np.concatenate([im,np.asarray(r)],1))
    h=max(t.shape[0] for t in T);wd=T[0].shape[1];J=np.zeros((-(-len(T)//col)*(h+4),col*(wd+4),3),np.uint8)
    for i,t in enumerate(T): J[i//col*(h+4):i//col*(h+4)+t.shape[0],i%col*(wd+4):i%col*(wd+4)+wd]=t
    Image.fromarray(J).save(out)
if __name__=='__main__' and len(sys.argv)<2: linii('/home/user/w/ex/fm/k10.png',[-55,-54,-53,-52,-51,-50,-49,-48,-47,-46,-45,-44,-43,-42,-41,-40,-39,-38]);linii('/home/user/w/ex/fm/k11.png',[-39,-38,-37,-36,-35,-34,-33,-31,-28,-25,-20,-14])
np.savez_compressed('/home/user/w/ex/mediala_dif.npz',o=o,H=H,L=(R['fL']>0).astype(np.int8)-iL.astype(np.int8),R=(R['fR']>0).astype(np.int8)-iR.astype(np.int8)) # pentru umbrirea scoartei in taieturi2.py
