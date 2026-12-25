# Corecteaza regiunile substantei albe in harta de 0,5 mm: genunchiul si spleniul tin de corpul calos pana la unghiul ventriculului, fasciculele rupte se leaga prin substanta alba dintre bucati,
# resturile mici trec la vecin -> out/alba_cor.npz (L = harta noua a regiunilor, C = locurile schimbate) si out/rep_zu_alba-{s,d}.pkl (formele). Porneste de la etichetele din ATLAS
import sys,os,re,pickle;sys.path.insert(0,'/home/user/w/scripts')
from neted import *
import citire,json,gzip
from citire import S
from scipy.ndimage import find_objects
from skimage.graph import route_through_array
H=.5;ID=['']+[s['id'] for s in S];NR={i:k for k,i in enumerate(ID)};q=json.load(open(citire.D+'irm.json'));X,Y,Z=q['dim'];O=np.array(q['org'],float)
B=np.frombuffer(gzip.decompress(open(citire.D+'etichete.bin','rb').read()),np.uint8);N=X*Y*Z;L0=(B[:N].astype(np.uint16)|B[N:].astype(np.uint16)<<8).reshape(Z,Y,X)
DE=lambda m:edt_.edt(np.ascontiguousarray(~m),parallel=4)*H;KA='-massa-alba-'
def lucru(sd,L):
    n=lambda k:NR[k+KA+sd];x=np.abs(O[0]+H*np.arange(X))[None,None,:];y=(O[1]+H*np.arange(Y))[None,:,None];z=(O[2]+H*np.arange(Z))[:,None,None]
    fm,fj,ta,ca=(n(k) for k in('forceps-minor','forceps-major','tapetum','corpus-callosum'))
    # trunchiul corpului calos: substanta alba dintre tavanul ventriculului lateral si cingulum era trecuta la lobi
    J=int(round(7.5/H));u=np.zeros(L.shape,bool);v=VL
    for _ in range(J): v=np.roll(v,1,0);u|=v
    m=u&np.isin(L,[NR[i] for i in ID if i.endswith(KA+sd) and re.match('substantia-alba-(lobi|bas)|corona|centrum',i)])&(x<17)&(y>-42)&(y<22)&(z>6);say(sd,'tavanul ventriculului spre corpul calos',int(m.sum()*H**3));L[m]=ca
    m=(L==fm)&(x<10)&(y<36)|np.isin(L,(fj,ta))&(x<12)&(y>-52)&(z>-2);say(sd,'spre corpul calos',int(m.sum()*H**3));L[m]=ca
    TOT=[NR[i] for i in ID if i.endswith(KA+sd)];SURSA=[k for k in TOT if re.match('substantia-alba|capsula-ext|corona|centrum|stratum|fasciculus-long',ID[k])]
    # legaturi intre bucatile aceluiasi fascicul
    for nume,raza,lasa in(('fasciculus-uncinatus',2.2,SURSA+[n('forceps-minor')]),('cingulum',1.8,SURSA+[ca]),('forceps-major',2.4,SURSA+[ta]),('tapetum',1.5,SURSA+[fj]),('forceps-minor',2.6,SURSA)):
        k=n(nume)
        for _ in range(8):
            l,c=label(L==k,np.ones((3,3,3)));s=np.bincount(l.ravel());s[0]=0;o=np.argsort(-s)[:c];o=[a for a in o if s[a]*H**3>25]
            if _==0: say(sd,nume,'bucati',[round(s[a]*H**3) for a in np.argsort(-s)[:c]][:8])
            if len(o)<2: break
            a=l==o[0];rest=np.isin(l,o[1:]);P=np.isin(L,lasa+[k]);cost=np.where(P,1.,60.)
            i0=np.array(np.unravel_index(np.where(rest,DE(a),1e9).argmin(),a.shape));i1=np.array(np.unravel_index(np.where(a,((np.indices(a.shape)-i0[:,None,None,None])**2).sum(0),1e12).argmin(),a.shape));lo=np.maximum(np.minimum(i0,i1)-30,0);hi=np.minimum(np.maximum(i0,i1)+30,a.shape);w=tuple(slice(p,r) for p,r in zip(lo,hi))
            T,pr=route_through_array(cost[w],i0-lo,i1-lo,geometric=True);tr=np.zeros(a[w].shape,bool);tr[tuple(np.array(T).T)]=True;say('  leg',nume,len(T)*H,'mm, cost',round(pr*H),(i0[::-1]*H+O).tolist(),(i1[::-1]*H+O).tolist())
            m=(DE(tr)<=raza)&np.isin(L[w],lasa);L[w][m]=k;m=tr&np.isin(L[w],TOT);L[w][m]=k
            if not (label(L==k,np.ones((3,3,3)))[0][tuple(i0)]==label(L==k,np.ones((3,3,3)))[0][tuple(i1)]): say('  nu s-a legat');break
    # firimiturile oricarei regiuni adanci trec la vecin
    mic=np.zeros(L.shape,bool)
    for k in TOT:
        if re.match('substantia-alba-(lobi|ins)',ID[k]): continue
        l,c=label(L==k,np.ones((3,3,3)));s=np.bincount(l.ravel());s[0]=0;mic|=(L==k)&(s[l]<max(40,.02*s.max()))
    ii=DT(~(np.isin(L,TOT)&~mic),return_distances=False,return_indices=True);w=L[tuple(ii)];say(sd,'firimituri',int(mic.sum()));L[mic]=w[mic]
    return L
if __name__=='__main__':
    aq=NR['aqueductus-mesencephali'];L=L0.copy();m=L==aq;ii=DT(m,return_distances=False,return_indices=True);L[m]=L[tuple(ii)][m];Lb=L.copy()
    z_=np.load(W+'out/ventri.npz');V_=z_['L'];VX=[np.round((O[k]+H*np.arange(n_)-z_['o'][k])/.25).astype(int) for k,n_ in((2,Z),(1,Y),(0,X))];ok=[(a>=0)&(a<V_.shape[k]) for k,a in enumerate(VX)];VL=np.zeros(L.shape,bool);VL[np.ix_(*ok)]=np.isin(V_[np.ix_(*[a[b] for a,b in zip(VX,ok)])],(1,2))
    dv=DE(VL);np.savez_compressed(W+'out/dvl.npz',d=np.minimum(dv*20,250).astype(np.uint8));GG=np.array(['']+[s['g'] for s in S]);CXN=np.flatnonzero([g[:2]=='cx' for g in GG]);ALN=np.flatnonzero(['-massa-alba-' in i for i in ID]);g5=np.load(W+'ex/g5.npy')
    f=np.isin(L,CXN)&(dv<6)&(gf(g5.astype(np.float32),.7)<108);say('scoarta falsa pe peretele ventriculilor, mm3',f.sum()*H**3);ii=DT(~np.isin(L,ALN),return_distances=False,return_indices=True);L[f]=L[tuple(ii)][f]
    for sd in 'sd': L=lucru(sd,L)
    # piciorul pedunculului cerebral era trecut la substanta alba a insulei si a lobului temporal; segmentarea il pune in diencefalul ventral
    A5=np.load(W+'out/aseg5.npy');z=(O[2]+H*np.arange(Z))[:,None,None];ax=np.abs(O[0]+H*np.arange(X))[None,None,:]
    for sd,dc in(('s',28),('d',60)):
        G2=[NR['substantia-alba-'+k+KA+sd] for k in('lobi-temporalis','insulae')];GL=np.isin(L,G2);DCm=gf((A5==dc).astype(np.float32),1.2)>.4;m=GL&DCm;jos=z<-3
        l,c=label(GL&~m,np.ones((3,3,3)));t=np.bincount(l.ravel());t[0]=0;m|=(t[l]>0)&(t[l]<800)&(ax<26)&(DE(m)<3);say(sd,'piciorul pedunculului mm3',m.sum()*H**3);L[m&jos]=NR['basis-pedunculi-'+sd];L[m&~jos]=NR['capsula-interna-crus-posterius'+KA+sd]
    C=L!=Lb;say('schimbat mm3',C.sum()*H**3);np.savez_compressed(W+'out/alba_cor.npz',L=np.where(C,L,0).astype(np.uint16));np.save(W+'out/Lw.npy',L)
