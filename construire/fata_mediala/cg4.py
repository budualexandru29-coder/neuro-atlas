import numpy as np,json,re,sys
from PIL import Image
from scipy.ndimage import gaussian_filter as gf,label,distance_transform_edt as edt,binary_dilation as dil,binary_opening as opn,binary_closing as clo
z=np.load('/home/user/w/ex/fm/cg_old.npz');o=z['o'];H=float(z['H']);iL,iR=z['L'],z['R'];S=iL.shape;q=np.load('/home/user/w/ex/fm/cg_in.npz');G,w,A=q['G'],q['w'],q['A']
ID=['']+[s['id'] for s in json.load(open('/home/user/w/site/data/atlas.json'))['structuri']];et=lambda r:np.isin(A,[i for i,k in enumerate(ID) if re.search(r,k)])
SC=et(r'^(gyr(?!us-dent)|sulc|area-subc|isthmus|precun|lobulus-par|cuneus)');CA=et('^corpus-callosum');WM=et('massa-alba')&~CA
X=o[0]+H*np.arange(S[2]);Yv=o[1]+H*np.arange(S[1]);Zv=o[2]+H*np.arange(S[0]);xx=X[None,None];yy=Yv[None,:,None];zz=Zv[:,None,None]
def runs(m,lung): # randurile pe x: golurile din m marginite de m in ambele parti, mai scurte decat lung mm
    n=m.shape[2];i=np.arange(n);l=np.maximum.accumulate(np.where(m,i,-999),2);r=np.minimum.accumulate(np.where(m,i,9999)[:,:,::-1],2)[:,:,::-1];return ~m&(r-l-1<=lung/H)&(l>=0)&(r<n)
deep=opn(WM|CA,iterations=1);csf=(G<92)&~deep
gr=runs(iL,5.)&(w==1)&(yy>-8)&(yy<46)&~csf
bad=iL&(w==2)&~CA&~et('^(septum|fornix|ventric)')&(yy>-8)&(yy<46)
def comp(m,k): l,n=label(m);c=np.bincount(l.ravel());c[0]=0;return c[l]>=k
gr=comp(opn(gr,np.ones((2,2,2))),300);bad=comp(opn(bad,np.ones((2,2,2))),300)
for n,m in(('sant fals',gr),('trece dincolo',bad)):
    l,k=label(m)
    for j in range(1,k+1): p=np.argwhere(l==j)*H+o[::-1];print(n,(l==j).sum()*H**3,p.min(0)[::-1].round(1),p.max(0)[::-1].round(1))
np.savez_compressed('/home/user/w/ex/fm/cg_k.npz',gr=gr,bad=bad)
def vezi(out,L,ys,z0=-12,z1=48,k=3,col=6): # L: lista de (masca, culoare, contur?)
    T=[]
    for y in ys:
        j=int(round((y-o[1])/H));a,b=int((z0(y) if callable(z0) else z0-o[2])/H) if not callable(z0) else int((z0(y)-o[2])/H),int(((z1(y) if callable(z1) else z1)-o[2])/H);a=max(a,0);g=np.clip(G[a:b,j][::-1],0,255).repeat(k,0).repeat(k,1);r=np.stack([g]*3,-1);im=r.copy()
        for m,c,e in L:
            s=m[a:b,j][::-1].repeat(k,0).repeat(k,1)
            if e: s=s&~(np.roll(s,1,0)&np.roll(s,-1,0)&np.roll(s,1,1)&np.roll(s,-1,1));r[s]=c
            else: r[s]=.6*r[s]+.4*np.array(c)
        T.append(np.concatenate([im,r],1))
    h=max(t.shape[0] for t in T);wd=T[0].shape[1];J=np.zeros((-(-len(T)//col)*(h+4),col*(wd+4),3),np.uint8)
    for i,t in enumerate(T): J[i//col*(h+4):i//col*(h+4)+t.shape[0],i%col*(wd+4):i%col*(wd+4)+wd]=t
    Image.fromarray(J).save(out)
zc=lambda y:np.interp(y,[-53,-46,-40,-20,0,10,20,30,40,56],[2,4,10,14,17,14,9,0,-8,-10])
if __name__=='__main__': vezi('/home/user/w/ex/fm/k2.png',[(gr,(0,255,0),0),(bad,(255,0,0),0),(iL,(255,120,60),1),(iR,(70,170,255),1),(w==1,(255,255,0),1)],[-8,-4,-2,0,2,4,6,8,10,12,16,20,24,28,32,36,40,44],zc,lambda y:zc(y)+30)
