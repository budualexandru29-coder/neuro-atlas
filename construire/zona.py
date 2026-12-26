# Zona incerta: foaia era intrerupta de fante de 1-3 mm chiar deasupra nucleului subtalamic; le inchid, fara sa intru in nucleele vecine.  -> out/rep_zzzzz_zona.pkl
import sys,os;os.environ['ATLAS']='/home/user/w/ex/atlas7/'
s_=open('/home/user/w/scripts/rep_n.py').read();exec(s_[:s_.index('def plasa(')]);exec('def plasa('+s_.split('def plasa(')[1].split('\ndef ')[0].split('\nif ')[0])
from citire import S as S_,ia
import pickle,re
ID={s['id']:s for s in S_};H=.2;R={}
def corp(i,o,n): P,F=ia(ID[i])[:2];return umple(np.asarray(P,float),np.asarray(F),o,n,H)
for c in 'sd':
    P=np.asarray(ia(ID['zona-incerta-'+c])[0],float);o,n=cutie(P,H,4);U=corp('zona-incerta-'+c,o,n);V=np.zeros_like(U)
    for i in ID:
        if re.match(r'^(nucleus-subthalamicus|substantia-nigra|nucleus-ruber|thalamus|nucleus-reticularis-thalami)-'+c,i): V|=corp(i,o,n)
    e=lambda m:edt_.edt(m,parallel=2)*H;v0=U.sum()*H**3
    for r in (1.2,1.8,2.4):
        W_=(e(e(~U)<=r)>r)&~(e(~V)<=.15)|U;_,g=label(~W_);print(c,r,'volum',v0.round(1),'->',(W_.sum()*H**3).round(1))
    q=plasa(W_,o,H,.3,.05,6000);R[(ID['zona-incerta-'+c]['la'].replace(')',''),{'s':'l','d':'r'}[c])]=dict(v=np.asarray(q[0],np.float32),f=np.asarray(q[1]),n=np.asarray(q[2],np.float32)) if not isinstance(q,dict) else q;m=R[(ID['zona-incerta-'+c]['la'].replace(')',''),{'s':'l','d':'r'}[c])];print({k:np.shape(x) for k,x in m.items()})
pickle.dump(R,open(W+'out/rep_zzzzz_zona.pkl','wb'));print(list(R))
