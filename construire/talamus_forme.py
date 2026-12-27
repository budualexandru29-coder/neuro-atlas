# Dupa mezencefal_nume.py si neted.py th: aceleasi hotare in formele 3D ale vecinilor talamusului (a paisprezecea verificare).
#   masa  -> out/masa.npz pierde fasia trecuta la talamus, nucleul reticular, tegment si corpul geniculat (formele se refac apoi cu masa_forme.py)
#   zona  -> zona incerta intinsa pana la fibre: out/rep_zzzzzz_ze_zona.pkl
import sys,os,json,pickle;P_=sys.argv[1:];sys.path.insert(0,'/home/user/w/scripts');import numpy as np
W='/home/user/w/';ID=['']+[s['id'] for s in json.load(open(W+'site/data/atlas.json'))['structuri']];Q=np.load(W+'out/mezencefal_nume.npz');OA=np.array([-72,-107.5,-69.])
if 'masa' in P_:
    import re
    f=W+'out/masa.npz';z={k:v for k,v in np.load(f).items()};L=z['L'];t=np.array([bool(re.match('capsula-interna|corona-radiata-superior',i)) for i in ID]);alba=np.array(['massa-alba' in i for i in ID]);c={}
    for g in 'sd':
        o,N,s=Q['o_'+g],Q['N_'+g],Q['z_'+g];n=N.shape;lo=np.ceil((o-OA)/.5).astype(int);hi=np.floor((o+.2*(np.array(n)[::-1]-1)-OA)/.5).astype(int);ix=[np.round((OA[i]+.5*np.arange(lo[i],hi[i]+1)-o[i])/.2).astype(int) for i in range(3)];b=tuple(slice(lo[i],hi[i]+1) for i in(2,1,0));K=np.ix_(ix[2],ix[1],ix[0]);l=L[b];m=t[l]&s[K]&~t[N[K]]
        for k in np.unique(l[m]): c[ID[k]]=round(((l==k)&m).sum()/8)
        l[m]=np.where(alba[N[K]],N[K],0)[m];L[b]=l
    print('scos din masa alba, mm3',c);np.savez_compressed(f,**z)
if 'zona' in P_:
    os.environ['ATLAS']='/home/user/w/ex/atlas7/';sys.argv=['x','proba'];s_=open(W+'scripts/rep_n.py').read();exec(s_[:s_.index('def plasa(')]);exec('def plasa('+s_.split('def plasa(')[1].split('\ndef ')[0].split('\nif ')[0])
    from common import ap,T,Ti;from scipy.ndimage import map_coordinates as mc,gaussian_filter as gf;H=.2;R={};import glob
    def ultima(la,l): # ultima varianta a formei, din fisierele incarcate inaintea acestuia
        r=None
        for f in sorted(glob.glob(W+'out/rep_*.pkl')):
            if os.path.basename(f)<'rep_zzzzzz_ze': r=pickle.load(open(f,'rb')).get((la,l),r)
        return r
    for c,l in(('s','l'),('d','r')):
        F_=lambda la:ultima(la,l);r=F_('Zona incerta');P=np.asarray(r['v'],float);o,n=cutie(P,H,6);U=umple(P,np.asarray(r['f']),o,n,H);V=np.zeros_like(U)
        for la in('Nucleus subthalamicus','Substantia nigra','Nucleus ruber','Thalamus','Nucleus reticularis thalami','Corpus geniculatum mediale','Corpus geniculatum laterale'):
            q=F_(la)
            if q is not None: V|=umple(np.asarray(q['v'],float),np.asarray(q['f']),o,n,H)
        e=lambda m:edt_.edt(np.ascontiguousarray(m),parallel=2)*H;q=F_('Nucleus subthalamicus');ST=umple(np.asarray(q['v'],float),np.asarray(q['f']),o,n,H) # foaia acopera fata de sus a nucleului subtalamic si la y -18,5...-13,5, unde harta avea o crestatura
        dS=e(~ST);Yb=o[2]+np.arange(U.shape[0])*H;yb=ap(T,np.array([[0,-18.5,-5],[0,-13.5,-5.]]))[:,2];FS=gf(((dS>0)&(dS<=1.25)&(np.gradient(dS,axis=1)/H>.35)&((Yb>yb.min())&(Yb<yb.max()))[:,None,None]).astype(np.float32),.4/H)>.5
        ax=[np.arange(k) for k in U.shape];G=np.stack(np.meshgrid(*ax,indexing='ij'),-1).reshape(-1,3)[:,::-1]*H+o;m=(Q['N_'+c]==ID.index('zona-incerta-'+c)).astype(np.float32);M=mc(gf(m,.8),((ap(Ti,G)-Q['o_'+c])/.2)[:,::-1].T,order=1).reshape(U.shape)>.5
        W_=U|M;W_=(e(e(~W_)<=1.2)>1.2)|W_;W_=gf(W_.astype(np.float32),.6/H)>.4;W_&=~V;W_=((e(e(~W_)<=1.6)>1.6)|W_|FS)&~V;W_=(gf(W_.astype(np.float32),.45/H)>.42)&~V;k,_=label(W_,np.ones((3,3,3)));W_=k==np.bincount(k.ravel())[1:].argmax()+1
        q=plasa(W_,o,H,.4,.05,6000);q=q if isinstance(q,dict) else dict(v=np.asarray(q[0],np.float32),f=np.asarray(q[1]),n=np.asarray(q[2],np.float32));R[('Zona incerta',l)]=q;print('zona incerta',c,'mm3',round(U.sum()*H**3),'->',round(W_.sum()*H**3),'fete',len(q['f']))
    pickle.dump(R,open(W+'out/rep_zzzzzz_ze_zona.pkl','wb'))
