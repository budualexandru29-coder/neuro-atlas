# Fasciculele masei albe ramase in bucati se leaga prin substanta alba dintre ele, pe drumul cel mai scurt. Citeste out/alb_reg0.npz (iesirea lui alb_reg.py), scrie out/alb_reg.npz; dupa el se ruleaza rep_w.py
import sys;sys.path.insert(0,'/home/user/w/scripts')
import numpy as np,edt as E
from alb_reg import REG
from scipy.ndimage import label,distance_transform_edt as edt
from skimage.graph import route_through_array
W='/home/user/w/out/';z=np.load(W+'alb_reg0.npz');L=z['L'].copy();SUP=[REG.index(k)+1 for k in('sfr','spa','ste','soc','sins','sbaz','semioval')]
for sd,sl in(('l',slice(0,145)),('r',slice(145,289))):
    A=L[:,:,sl]
    for i,k in enumerate(REG,1):
        if i in SUP: continue
        l,n=label(A==i);b=np.bincount(l.ravel());b[0]=0;o=[j for j in np.argsort(-b) if b[j]>=80]
        if len(o)<2: continue
        mare=l==o[0];cost=np.where(np.isin(A,SUP),1.,np.where(A>0,5.,1e4));cost[A==i]=.2
        for j in o[1:]:
            d,ix=edt(~mare,return_indices=True);p=np.argwhere(l==j);p=p[d[tuple(p.T)].argmin()];c,_=route_through_array(cost,p,ix[(slice(None),*p)],fully_connected=True,geometric=True);c=np.array(c);v=A[tuple(c.T)]
            if (v==0).any() or len(c)>70: print(sd,k,b[j]/8,'fara drum',len(c)*.5);continue
            w=np.ones(A.shape,bool);w[tuple(c.T)]=False;q=(E.edt(w,parallel=4)*.5<=2.)&(A>0);A[q]=i;mare|=(l==j)|q;print(sd,k,b[j]/8,'legat',len(c)*.5,'mm prin',{REG[x-1]:int((v==x).sum()) for x in np.unique(v)})
np.savez_compressed(W+'alb_reg.npz',L=L,S=z['S'])
