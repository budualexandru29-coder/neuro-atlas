import numpy as np,sys
from PIL import Image
X='/home/user/w/ex/';u=np.load(X+'u200.npy',mmap_mode='r');A=np.load(X+'A200.npy');s=np.load(X+'cb_org.npy')+(np.load(X+'cb3_b.npy')[:,0] if 'cb3' in sys.argv[2] or 'wm3' in sys.argv[2] else 0);O=A[:3,3]+.2*s[::-1]
M=[(np.load(X+f,mmap_mode='r'),c) for f,c in zip(sys.argv[2].split(','),((255,70,60),(90,160,255)))]
sh=M[0][0].shape;out=[]
for a in sys.argv[3:]:
    ax,p,c1,c2=a.split(':');p,c1,c2=float(p),float(c1),float(c2);N=90 # voxeli de 0,2 => 36 mm, marit 3x
    i={'x':2,'y':1,'z':0}[ax];k=int(round((p-O['xyz'.index(ax)])/.2));ce={'x':(c2,c1),'y':(c2,c1),'z':(c2,c1)}[ax];o2={'x':(2,1),'y':(2,0),'z':(1,0)}[ax]
    r0=int(round((ce[0]-O[o2[0]])/.2));c0=int(round((ce[1]-O[o2[1]])/.2));sl=[slice(max(r0-N,0),r0+N),slice(max(c0-N,0),c0+N)]
    ix=list(sl);ix.insert(i,k);ig=[(q+s[j] if not isinstance(q,slice) else slice(q.start+s[j],q.stop+s[j])) for j,q in enumerate(ix)]
    g=np.asarray(u[tuple(ig)]).astype(float);g=np.clip((g-40)*1.7,0,255).astype(np.uint8);b=[np.asarray(m[tuple(ix)])>0 for m,_ in M];h=min(g.shape[0],b[0].shape[0]);w=min(g.shape[1],b[0].shape[1]);g=g[:h,:w][::-1];b=[q[:h,:w][::-1] for q in b]
    g=g.repeat(3,0).repeat(3,1);r=np.stack([g]*3,-1);e_=r.copy()
    for q,(_,c) in zip(b,M): q=q.repeat(3,0).repeat(3,1);e=(q!=np.roll(q,1,0))|(q!=np.roll(q,1,1));e_[e]=c
    I=np.zeros((540,1084,3),np.uint8);t=np.concatenate([r,e_],1);I[:t.shape[0],:t.shape[1]]=t[:540,:1084];out.append(I)
Image.fromarray(np.concatenate([np.concatenate(out[i:i+2] if len(out[i:i+2])==2 else [out[i],out[i]*0],1) for i in range(0,len(out),2)],0)).save(sys.argv[1],quality=86)
