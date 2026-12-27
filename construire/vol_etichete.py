# Volumele structurilor mici din fise, numarate pe etichetele de 0,2 mm din care vin sectiunile (a optsprezecea verificare). Forma 3D este netezita si, la structurile subtiri sau mici, iese cu 10-40% sub eticheta;
# fisa trebuie sa dea acelasi volum ca sectiunile. Ruleaza dupa margini.py: python3 vol_etichete.py VOLUM_0,5mm.npy -> out/vol_etichete.json (citit de pack.py)
import sys,json,re,numpy as np;VOL=sys.argv[1];W='/home/user/w/';a_=sys.argv;sys.argv=['x']
s0=open(W+'scripts/acord_sectiuni.py').read();N={'__name__':'ac'};exec(compile(s0[:s0.index('def una(')],'ac','exec'),N);sys.argv=a_;ID=N['ID'];OA=np.array([-72,-107.5,-69.]);H=.2
CARE=r'(nucleus-amygdalae-medialis|corpus-geniculatum-laterale|substantia-alba-basalis-massa-alba|tractus-opticus|pontes-grisei-caudolenticulares)-[sd]$'
def numara(i):
    nr=ID.index(i);V=np.load(VOL,mmap_mode='r')
    import citire;from common import ap,Ti
    s=next(x for x in citire.S if x['id']==i);p=ap(Ti,np.asarray(citire.ia(s)[0],float));lo=np.floor((p.min(0)-4)/H)*H;n=np.ceil((p.max(0)+4-lo)/H).astype(int);t=0
    for a in range(0,n[2],40): # felii, ca sa nu creasca memoria
        ax=[lo[0]+H*np.arange(n[0]),lo[1]+H*np.arange(n[1]),lo[2]+H*np.arange(a,min(a+40,n[2]))];L=N['membrane'](np.asarray(V[np.ix_(*[np.clip(np.round((ax[c]-OA[c])*2).astype(int),0,V.shape[2-c]-1) for c in(2,1,0)])]).copy(),ax);t+=int((L==nr).sum())
    return i,round(t*H**3,1)
if __name__=='__main__':
    from multiprocessing import Pool
    with Pool(4) as p: R=dict(p.imap(numara,[i for i in ID if re.match(CARE,i)]))
    json.dump(R,open(W+'out/vol_etichete.json','w'),indent=0);print(R)
