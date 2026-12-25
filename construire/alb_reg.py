# Masa de substanta alba impartita in regiuni numite (0,5 mm, MNI) -> out/alb_reg.npz
# Limitele vin din nucleii si scoarta aceluiasi creier (capsule), iar fasciculele mari din densitatea fibrelor HCP1065 (Yeh 2022).
import sys;sys.path.insert(0,'/home/user/w/scripts')
import numpy as np,json,gzip,time,re
from multiprocessing import Pool
from scipy.ndimage import gaussian_filter as gf,distance_transform_edt as edt_,label,binary_closing
R_='/home/user/neuro-atlas/data/';DIM=(305,369,289);O=np.array([-72.,-107.5,-69.]);t0=time.time()
say=lambda *a:print(round(time.time()-t0),*a,flush=True)
REG=['calos','fminor','fmajor','tapet','ci_ant','ci_genu','ci_post','ci_retro','cext','cextr','cr_ant','cr_sup','cr_post','cing','fls','uncin','sagital','semioval','sfr','spa','ste','soc','sins','sbaz']
def linii():
    import mat4
    r=mat4.read('/home/user/data-others/tract/human.tt.gz');b=r['track'].tobytes();cl=r['cluster'].ravel();nn=[l.strip() for l in open('/home/user/data-others/tract/human.txt') if l.strip()];o=0;j=0;D={}
    while o<len(b):
        n=int.from_bytes(b[o:o+4],'little');h=np.frombuffer(b,'<i4',3,o+4);d=np.frombuffer(b,'i1',n-3,o+16).reshape(-1,3);p=np.r_[h[None],h+np.cumsum(d.astype(int),0)]/32.*[-1,-1,1]+[78,76,-50];D.setdefault(nn[int(cl[j])].split('_',1)[1],[]).append(p);o+=n+13;j+=1
    return D
def dens(P,s=1.6):
    H=np.zeros(DIM,np.float32)
    for p in P:
        n=max(2,int(np.linalg.norm(np.diff(p,axis=0),axis=1).sum()/.5));t=np.linspace(0,len(p)-1,n);i=t.astype(int).clip(0,len(p)-2);q=p[i]+(p[i+1]-p[i])*(t-i)[:,None];k=np.round((q-O)/.5).astype(int);ok=((k>=0)&(k<np.array(DIM)[::-1])).all(1);np.add.at(H,tuple(k[ok].T[::-1]),1)
    return gf(H,s/.5)
def emi(sd):
    A=np.load('/tmp/alb_baza.npz');E=A['E'];c=slice(0,150) if sd=='l' else slice(139,289)
    E=E[:,:,c];G=json.load(open('/tmp/alb_g.json'));n=np.array([0]+[i+1 for i in range(len(G))]);g=np.array(['']+[x[0] for x in G]);ids=np.array(['']+[x[1] for x in G])
    S='s' if sd=='l' else 'd';lut=lambda f:np.array([bool(x) and f(gg,x) for gg,x in zip(g,ids)])[np.minimum(E,len(G))]
    own=lambda x:x.endswith('-'+S)
    z,y,x=np.meshgrid(*[O[2-a]+.5*np.arange(DIM[a]) for a in range(3)],indexing='ij');x=x[:,:,c];y=y[:,:,c];z=z[:,:,c];ax=np.abs(x)
    wm=lut(lambda gg,i:i=='substantia-alba-hemispherii-cerebri-'+S);cc=lut(lambda gg,i:i.startswith('corpus-callosum'))&((x<=0) if sd=='l' else (x>0));M=wm|cc
    ed=lambda m:edt_(~m).astype(np.float32)*.5
    N=lambda *k:lut(lambda gg,i:own(i) and i.startswith(k))
    cau=N('nucleus-caudatus');put=N('putamen');pal=N('globus');cla=N('claustrum');tha=lut(lambda gg,i:gg=='th' and own(i));len_=put|pal
    ve=lut(lambda gg,i:gg=='ve');cx=lut(lambda gg,i:gg[:2]=='cx' and own(i));ins=lut(lambda gg,i:gg=='cxi' and own(i));lob={k:lut(lambda gg,i,k=k:gg==k and own(i)) for k in('cxf','cxp','cxt','cxo','cxl')}
    dc,dp,dl,dt,dk,di,dg,dv=[ed(m) for m in(cau,put,len_,tha,cla,ins,cx,ve)];say(sd,'distante')
    T=np.load('/tmp/alb_dens.npz');d={k[2:]:T[k][:,:,c] for k in T.files if k[0]==sd or k[0]=='m'}
    L=np.zeros(E.shape,np.uint8);ix={k:i+1 for i,k in enumerate(REG)}
    zp=z[put].max();yp=y[put].min();ya=y[put].max()
    # fascicule: cea mai densa clasa
    kl=['calos','fminor','fmajor','tapet','cor','cing','fls','uncin','sagital'];W=dict(calos=.9,fminor=1.2,fmajor=1.1,tapet=1.,cor=1.25,cing=1.1,fls=1.,uncin=1.2,sagital=1.)
    D=np.stack([d[k]/np.quantile(d[k][M&(d[k]>.02)],.93)*W[k] for k in kl]);w=D.argmax(0);m=D.max(0);adanc=dg>1.6
    for i,k in enumerate(kl):
        q=M&(w==i)&(m>.13)&adanc
        q&={'sagital':y<-6,'uncin':y>-12,'cing':ax<18,'calos':ax<20}.get(k,True)
        if k=='cor': q&=z>8
        if k=='cor': L[q&(y>2)]=ix['cr_ant'];L[q&(y<=2)&(y>-27)]=ix['cr_sup'];L[q&(y<=-27)]=ix['cr_post']
        elif k=='calos': L[q]=ix['calos']
        else: L[q]=ix[k]
    # centrul semioval: adancimea emisferei deasupra coroanei
    zt=z[cau].max();hi=M&(z>zt+5)&(dg>2.6)&(np.isin(L,[ix[k] for k in('cr_ant','cr_sup','cr_post','calos')])&(ax>14)|(L==0));L[hi]=ix['semioval']
    L[M&(z<=zt+5)&(L==ix['calos'])&(ax>17)&(y<20)&(y>-40)]=ix['cr_sup']
    # corpul calos: partea mediana, pana la unghiul ventriculului
    L[cc]=ix['calos'];
    # capsula interna: intre caudat/talamus si nucleul lentiform
    dm=np.minimum(dc,dt);med=ax<np.maximum(18+1.*(z*0),0)+14
    ci=M&(dm+dl<11.5)&(dl<8)&(dm<9)&(z<zp+1)&(z>-14)&(dk>2)&(ax<33);
    ci&=(ax>8)&~((dc<dt)&(y<-22)) # coada caudatului nu margineste capsula
    L[ci]=np.where((dc<dt)[ci],ix['ci_ant'],ix['ci_post']);
    gn=ci&(np.abs(dc-dt)<2.6)&(y>-9)&(y<7);L[gn]=ix['ci_genu'];L[ci&(dc>=dt)&(y>4)]=ix['ci_genu']
    re=M&(y<yp+3)&(y>yp-9)&(dt<11)&(z<14)&(z>-9)&(ax>19)&(ax<36)&~np.isin(L,[ix['tapet']])&(dg>1.2);L[re]=ix['ci_retro'];L[ci&(y<yp+3)]=ix['ci_retro']
    L[M&(dp+dk<4.8)&(dp<4)&(dk<4)]=ix['cext'];L[M&(dk+di<6.5)&(dk<4.5)&(di<4.5)&(dk<dp)]=ix['cextr'];L[M&(dp+di<7)&(dk>=4)&(L==0)]=ix['cext']
    # restul: substanta alba superficiala, dupa lobul scoartei vecine
    # septul, stalpii fornixului, laminele medulare si restul bazal: o regiune aparte
    exc=M&~cc&(((ax<11)&(dg>4)&(z<22)&(z>-25)&(y<14))|((dp<2.5)&(ed(pal)<2.5)));med_=M&~cc&(ax<9.5)&(z<20)&(z>-25)&(y<14)&(y>-30);L[med_|(exc&~np.isin(L,[ix[k] for k in('cing','calos','ci_ant','ci_genu','ci_post')]))]=ix['sbaz']
    ds=np.stack([ed(lob[k]) for k in('cxf','cxp','cxt','cxo')]+[di]);r=M&(L==0);L[r]=np.array([ix[k] for k in('sfr','spa','ste','soc','sins')])[ds.argmin(0)[r]];say(sd,'reguli')
    # limite netede si fara insule
    for it in range(2):
        b=np.full(E.shape,-1.,np.float32);Q=np.zeros_like(L)
        for i in range(1,len(REG)+1):
            m=L==i
            if not m.any(): continue
            f=gf(m.astype(np.float32),1.1 if REG[i-1] in('cext','cextr','tapet') else 2.4);k=f>b;b[k]=f[k];Q[k]=i
        L=np.where(M,Q,0).astype(np.uint8);L[cc]=ix['calos']
        for i in range(1,len(REG)+1):
            m=L==i;l,n_=label(m)
            if n_<2: continue
            s=np.bincount(l.ravel());s[0]=0;L[m&(s[l]<max(60,(.12 if i<19 else .01)*s.max()))]=0
        g=M&(L==0)
        if g.any(): ii=edt_(~((L>0)&~cc),return_distances=False,return_indices=True);L=np.where(g,L[tuple(ii)],L)
    say(sd,{k:int((L==i+1).sum()/8) for i,k in enumerate(REG)});return L
if __name__=='__main__':
    J=json.load(open(R_+'atlas.json'))['structuri'][:1050];json.dump([[s['g'],s['id']] for s in J],open('/tmp/alb_g.json','w'))
    b=np.frombuffer(gzip.decompress(open(R_+'etichete.bin','rb').read()),np.uint8);n=int(np.prod(DIM));E=(b[:n].astype(np.uint16)|b[n:2*n].astype(np.uint16)<<8).reshape(DIM);np.savez('/tmp/alb_baza.npz',E=E)
    if '-r' not in sys.argv:
        D=linii();say('linii',len(D));q={}
        for sd,S in(('l','L'),('r','R')):
            f=lambda *k:[p for n_,P in D.items() if any(re.fullmatch(a.replace('#',S),n_) for a in k) for p in P]
            q.update({sd+'_cor':f('CorticospinalTract#','CorticobulbarTract#','Corticostriatal.*#_.*','ThalamicRadiation#_.*','Cortico.*Pontine.*#.*','FrontoPontine.*','.*[Pp]ontine.*#.*'),sd+'_cing':f('Cingulum#_(?!Superior).*'),sd+'_fls':f('SuperiorLongitudinalFasciculus#_.*','ArcuateFasciculus#'),sd+'_uncin':f('UncinateFasciculus#'),sd+'_sagital':f('OpticRadiation#','InferiorLongitudinalFasciculus#','InferiorFrontoOccipitalFasciculus#')})
        q.update({'m_calos':D['CorpusCallosum_Body'],'m_fminor':D['CorpusCallosum_ForcepsMinor'],'m_fmajor':D['CorpusCallosum_ForcepsMajor'],'m_tapet':D['CorpusCallosum_Tapetum']});print({k:len(v) for k,v in q.items()})
        with Pool(4) as p: V=p.map(dens,list(q.values()));np.savez('/tmp/alb_dens.npz',**dict(zip(q,V)))
        say('densitati')
    with Pool(2) as p: a,b_=p.map(emi,'lr')
    L=np.zeros(DIM,np.uint8);L[:,:,:150]=a;k=b_>0;L[:,:,139:][k]=b_[k];np.savez_compressed('/home/user/w/out/alb_reg.npz',L=L,S=np.where(np.arange(289)<145,1,2));say('gata')
