# Ramuri ale arborelui vietii care purtau numele lobulului (a treisprezecea verificare). Spre spatele emisferelor cerebelului semnalul scade, iar ramurile de acolo fusesera trecute la scoarta (lobuli_fisuri.py).
# Pe scanarea la 0,2 mm: semnalul raportat la scoarta din jur (cbl_lumina.py), pornind din miezul ramurii (sub 0,72) pana la jumatatea trecerii spre scoarta (0,82), departe de lichid si legat de arborele vietii. -> out/ramuri_albe.npz (masca la 0,2 mm, originea ca in cbl_lob.npz)
import json,sys,time;t0=time.time();import numpy as np,edt as edt_
from scipy.ndimage import gaussian_filter as gf,label,find_objects
W='/home/user/w/';ID=['']+[s['id'] for s in json.load(open(W+'site/data/atlas.json'))['structuri']];CM=ID.index('corpus-medullare-cerebelli-arbor-vitae');LB=np.array([k.startswith('lobul') and 'cerebelli' in k for k in ID])
z=np.load(W+'out/cbl_lumina.npz');o=z['o'];Yx=-76.;ny=int(round((Yx-o[1])/.2));r=z['r'][:,:ny].astype(np.float32)/160;n=r.shape;OU=np.array([-98.05,-134.05,-72.05]);OA=np.array([-72,-107.5,-69]);a=np.round((o-OU)/.2).astype(int)
J=gf(np.asarray(np.load(W+'ex/u200.npy',mmap_mode='r')[a[2]:a[2]+n[0],a[1]:a[1]+n[1],a[0]:a[0]+n[2]]).astype(np.float32),.7);r=gf(r,.6)
V=np.load(sys.argv[1] if len(sys.argv)>1 else '/tmp/acord_vol.npy',mmap_mode='r');ix=[np.clip(np.round((o[i]+.2*np.arange(n[2-i])-OA[i])/.5).astype(int),0,V.shape[2-i]-1) for i in range(3)];L=np.asarray(V)[np.ix_(ix[2],ix[1],ix[0])]
DT=lambda m:edt_.edt(np.ascontiguousarray(m),parallel=4)
dl=DT(J>57);da=DT(np.pad(LB[L]|(L==CM),1))[1:-1,1:-1,1:-1];lob=LB[L];ca=(r<.78)&(r>0)&(dl>2)&(da>4)&(lob|(L==CM));mz=lob&(r<.73)&(DT(ca)>=1.9)&(dl>3)&(DT(L!=CM)>=2.5) # miezul: cel putin 0,8 mm grosime, dincolo de marginea ramurilor care au numele bun
l,k=label(mz,np.ones((3,3,3)));ar=np.bincount(l.ravel());ar[0]=0;mz=(ar>=40)[l]
l,k=label(ca&((DT(~mz)<=3.2)|(L==CM)),np.ones((3,3,3)));c=np.bincount(l.ravel(),(L==CM).ravel(),k+1);ok=c>=200;ok[0]=False;m=ok[l]&lob # legat de arborele cu nume bun
from scipy.ndimage import binary_propagation as bp # capatul mai subtire al ramurilor din stanga, pana la 3 mm de la partea groasa
f=ca&lob&(r<.76)&(DT(ca)>=1.4);f[...,int(round((-4-o[0])/.2)):]=False;f=bp(m,mask=(m|f)&(DT(~m)<=15),structure=np.ones((3,3,3)));m|=ca&lob&(DT(~f)<=1.5)
g=gf((m|(L==CM)).astype(np.float32),.8)>.5;m=lob&(g|f&m)&(DT(~m)<=1.1)
# pragul se masoara pe loc (a paisprezecea verificare): jumatatea drumului dintre miezul ramurii si scoarta de langa ea, la cel mult 2,4 mm; altfel varfurile prind si scoarta, unde semnalul scade spre margine
from scipy.ndimage import maximum_filter as xf,minimum_filter as nf
s_=gf(J,.3);te=(lob|(L==CM))&(dl>3);hi=xf(np.where(te&lob,s_,0),25);jo=nf(np.where(te,s_,999),17);loc=s_<jo+.5*(hi-jo);buc=lambda x,y,z_:tuple(slice(max(0,int(round((p-o[e])/.2))),max(0,int(round((q-o[e])/.2)))) for e,(p,q) in((2,z_),(1,y),(0,x)));print('peste prag, scos mm3',round((m&~loc).sum()*.008,1));m&=loc
f=np.zeros(m.shape,bool) # trei capete scurte ramase cu numele lobulului
for b in(((-28.,-22.6),(-90.,-86.4),(-28.4,-25.6)),((-29.,-23.6),(-84.4,-81.6),(-33.,-28.)),((-28.,-24.),(-86.,-82.),(-36.4,-33.6))): f[buc(*b)]=True
f&=lob&loc&(hi-jo>.22*hi)&(DT(~(m|(L==CM)))<=22);l,k=label(f|m|(L==CM),np.ones((3,3,3)));f&=l==np.bincount(l[L==CM]).argmax();print('capete scurte mm3',round((f&~m).sum()*.008,1));m|=f;m=(gf((m|(L==CM)).astype(np.float32),.6)>.5)&lob&(DT(~m)<=1.1)
l,k=label(m,np.ones((3,3,3)));ar=np.bincount(l.ravel());ar[0]=0;m&=(ar>=60)[l];fo=find_objects(l)
for j in np.argsort(-ar)[:25]: s=fo[j-1];print(round(ar[j]*.008,1),'mm3',ID[np.bincount(L[s][l[s]==j]).argmax()],[round(float(o[2-e]+.1*(s[e].start+s[e].stop)),1) for e in(2,1,0)],'r',round(float(r[s][l[s]==j].mean()),2),'J',round(float(J[s][l[s]==j].mean())))
M=np.zeros(z['r'].shape,bool);M[:,:ny]=m;print('total mm3',round(m.sum()*.008,1),round(time.time()-t0));np.savez_compressed(sys.argv[2] if len(sys.argv)>2 else W+'out/ramuri_albe.npz',m=M,o=o)
