# Regiunile masei albe, reluate dupa scoarta si nucleii noi: lobii dupa malul santului lateral de care tine substanta alba, capsula externa si cea extrema intre putamen, claustru si insula, fara firimituri.
# Citeste harta de 0,5 mm iesita din `ultim_tal.py fara_masa vol` (copiata in /home/user/w/ex/eti5.bin) -> out/masa.npz (L = numarul regiunii, 0 in rest)
import sys;sys.path.insert(0,'/home/user/w/scripts')
import os;os.environ['ATLAS']='/home/user/w/ex/atlas3/';sys.argv=['x','nimic']
import numpy as np,json,gzip,re,time,pickle
from neted import *
from citire import S,D
import edt as edt_
H=.5;ID=['']+[s['id'] for s in S];NR={i:k for k,i in enumerate(ID)};G=np.array(['']+[s['g'] for s in S]);q=json.load(open('/home/user/w/site/data/irm.json'));X,Y,Z=q['dim'];O=np.array(q['org'],float);N=X*Y*Z
def citeste(p): b=np.frombuffer(gzip.decompress(open(p,'rb').read()),np.uint8);return (b[:N].astype(np.uint16)|b[N:].astype(np.uint16)<<8).reshape(Z,Y,X)
DE=lambda m:edt_.edt(np.ascontiguousarray(~m),parallel=4)*H if m.any() else np.full(m.shape,99.,np.float32)
KA='-massa-alba-';LUT=lambda c:np.isin(np.arange(len(ID)),c)
if __name__=='__main__':
    L=citeste('/home/user/w/ex/eti5.bin');L0=L.copy();LN=np.zeros_like(L);xx=O[0]+H*np.arange(X)
    nume=[str(a) for a in np.load(W+'ex/lab2_L.npz')['names']];kf=nume.index('Lat_Fis-post')
    for sd,hh in(('s','L'),('d','R')):
        own=np.array([i.endswith('-'+sd) for i in ID]);reg=[k for k,i in enumerate(ID) if i.endswith(KA+sd)];M=np.isin(L,reg);n=lambda k:NR[k+KA+sd]
        # 1. lobii
        cl={'cxf':'frontalis','cxp':'parietalis','cxt':'temporalis','cxo':'occipitalis','cxi':'insulae'};LB=['substantia-alba-lobi-'+v if v!='insulae' else 'substantia-alba-insulae' for v in cl.values()];ln=[n(b) for b in LB]
        lob=np.zeros(L.shape,np.uint8)
        for j,k in enumerate(cl): lob[np.isin(L,np.flatnonzero((G==k)&own))]=j+1
        lp=NR['sulcus-lateralis-ramus-posterior-'+sd];m=L==lp;z=np.load(W+f'ex/pial_{hh}.npz');v,nn=z['v'],z['n'];lab=np.load(W+f'ex/lab2_{hh}.npz')['lab'];k=lab==kf;p=np.argwhere(m)[:,::-1]*H+O;i=KD(v[k]).query(p)[1];sus=nn[k][i][:,2]<0 # normala priveste spre lichid: in jos la malul de sus
        lob[m]=np.where(sus,np.where(p[:,1]>-12,1,2),3);say(sd,'malul de sus / de jos al santului lateral, mm3',sus.sum()/8,(~sus).sum()/8)
        T_=np.isin(L,ln);ii=DT(lob==0,return_distances=False,return_indices=True);nou=np.array([0]+ln,np.uint16)[lob[tuple(ii)]]
        # se schimba numai langa santul lateral: acolo unde cea mai apropiata scoarta este malul santului sau o arie renumita
        ap_=L[tuple(ii)];LS=np.isin(ap_,[lp]+[NR[f'{a}-{sd}'] for a in('gyri-temporales-transversi','planum-polare','planum-temporale','gyri-breves-insulae','gyrus-longus-et-sulcus-centralis-insulae','sulcus-circularis-insulae-pars-superior','sulcus-circularis-insulae-pars-inferior','sulcus-circularis-insulae-pars-anterior','sulcus-temporalis-transversus','gyrus-frontalis-inferior-pars-opercularis','gyrus-frontalis-inferior-pars-triangularis','gyrus-subcentralis','gyrus-subcentralis-et-sulcus-subcentralis','gyrus-et-sulcus-subcentralis','gyrus-supramarginalis') if f'{a}-{sd}' in NR])
        ch=T_&LS&(nou!=L);A=L.copy();A[ch]=nou[ch]
        # netezire a limitei dintre lobi, numai in zona schimbata
        zn=T_&(DE(ch)<4);best=np.zeros(L.shape,np.float32);B=A.copy()
        for k in ln: f=gf((A==k).astype(np.float32),2.2);t=(f>best)&zn;B[t]=k;best[t]=f[t]
        say(sd,'lobi schimbati mm3',ch.sum()/8);A=B
        # 2. capsula externa si cea extrema
        pu=L==NR['putamen-'+sd];cla=L==NR['claustrum-'+sd];ins=np.isin(L,np.flatnonzero((G=='cxi')&own));dp,dk,di=DE(pu),DE(cla),DE(ins);w=np.nonzero((dp<12)&(di<14)|cla);b=tuple(slice(max(0,a.min()-12),a.max()+13) for a in w)
        ip=np.stack(DT(~pu[b],return_distances=False,return_indices=True));ic=np.stack(DT(~ins[b],return_distances=False,return_indices=True));g=np.stack(np.indices(pu[b].shape));vp=(ip-g).astype(np.float32);vi=(ic-g).astype(np.float32);cos=(vp*vi).sum(0)/np.maximum(np.linalg.norm(vp,axis=0)*np.linalg.norm(vi,axis=0),1e-6)
        f=dp[b]/np.maximum(dp[b]+di[b],.01);intre=(cos<-.45)&(dp[b]+di[b]<13);c_=cla[b]&(dp[b]+di[b]<16);num=gf(np.where(c_,f,0).astype(np.float32),5);den=gf(c_.astype(np.float32),5);fc=np.where(den>1e-4,num/np.maximum(den,1e-6),.42);fc=np.clip(fc,.12,.8)
        ex=[n('capsula-externa'),n('capsula-extrema')];deep=np.isin(A[b],ex+[n('substantia-alba-insulae'),n('substantia-alba-basalis')]);Mb=M[b];C=A[b].copy();vechi=np.isin(C,ex)
        e1=Mb&intre&(f<fc)&(dp[b]<3.2);e1|=Mb&(dp[b]<=1.0)&(cos<-.1)&(di[b]<13)&(np.isin(C,ex+[n('substantia-alba-insulae'),n('substantia-alba-lobi-temporalis')]));e2=Mb&intre&(f>=fc)&(dk[b]<2.4)&(di[b]>.6)&~e1
        L1=C.copy();L1[vechi]=0;L1[e2&(deep|vechi)]=ex[1];L1[e1&(deep|vechi)]=ex[0];r=(L1==0)&Mb;L1[r]=0;A2=A.copy();A2[b]=L1;r=(A2==0)&M;okk=M&~r&~np.isin(A2,ex)&(~np.isin(A2,[n('cingulum'),n('forceps-minor'),n('forceps-major')]));ii=DT(~okk,return_distances=False,return_indices=True);A2[r]=A2[tuple(ii)][r];say(sd,'capsule',[(int((A==k).sum()/8),int((A2==k).sum()/8)) for k in ex],'bucati',[sorted(np.bincount(label(A2==k,np.ones((3,3,3)))[0].ravel())[1:].tolist())[::-1][:5] for k in ex]);A=A2
        # 3. firimituri: in regiunile adanci, sub 60 mm3 sau 3% din bucata mare; la lobi, sub 6 mm3
        for _ in range(3):
            mic=np.zeros(L.shape,bool)
            for k in reg:
                l,c=label(A==k,np.ones((3,3,3)));s=np.bincount(l.ravel());s[0]=0
                if c: mic|=(A==k)&(s[l]<(48 if 'lobi' in ID[k] else max(480 if 'capsula-ext' not in ID[k] else 100,(.5 if 'basalis' in ID[k] else .12 if 'insulae' in ID[k] else .03)*s.max())))
            ii=DT(~(M&~mic),return_distances=False,return_indices=True);w=A[tuple(ii)];w=np.where(np.isin(w,reg),w,A);say(sd,'firimituri',int(mic.sum()/8));A[mic]=w[mic]
        LN[M]=A[M]
        say(sd,{ID[k][:-13]:(int((L0==k).sum()/8),int((LN==k).sum()/8),label(LN==k,np.ones((3,3,3)))[1]) for k in reg})
    np.savez_compressed(W+'out/masa.npz',L=LN);say('gata, schimbat mm3',int((LN!=np.where(LN>0,L0,0)).sum()/8))
