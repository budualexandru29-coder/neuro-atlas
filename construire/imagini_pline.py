# Masca dupa care se innegreste ce este in afara creierului (L5) are goluri: in unele plane tesutul din profunzime aparea negru, ca lichidul. Se redeseneaza planele in care se intampla asta,
# cu regula ca tesutul care are nume in volumul final nu se innegreste (g5 este si ea mascata, deci tesutul se recunoaste si pe scanarea nemascata, scan_mediat.py). Restul pixelilor raman cum erau.      python3 imagini_pline.py [y30 x-3 ...]   (HARTA2 = volumul de nume final) -> site/data/sectiuni/*.webp
import sys;sys.path.insert(0,'/home/user/w/scripts');AR=sys.argv[1:];sys.argv=['x']
import os,json,io,time;import hd_scrie as hs;from hd_im import *
from PIL import Image
from multiprocessing import Pool
W='/home/user/w/';OUT=os.environ.get('IES',W+'site/data/sectiuni/');S=json.load(open(W+'site/data/atlas.json'))['structuri'];ID=['']+[s['id'] for s in S]
A=np.load(os.environ.get('HARTA2','/tmp/acord_vol.npy'));g5=np.load(X+'g5.npy');u5=np.load(X+'u5.npy');NUM=(A>0)&((g5>50)|(u5>82))&~np.isin(A,[i for i,n in enumerate(ID) if n.startswith(('ventric','aqued'))])
CH=np.isin(np.load(os.environ.get('HARTA','/tmp/tr/L3.npy')),[i for i,n in enumerate(ID) if n.startswith(('chiasma-opt','tractus-opticus'))]);BAZA=np.load(X+'L5.npy');BAZA[CH&(BAZA==0)]=1;L5v=hs.L5;z_,y_,x_=np.nonzero(CH);LC={a:(int(np.ceil(c.min()*.5+o)),int(np.floor(c.max()*.5+o))) for a,c,o in zip('xyz',(x_,y_,z_),O5)}
cod=lambda g:(lambda b:(Image.fromarray(g[::-1]).convert('RGB').save(b,'webp',quality=60,method=4),b.getvalue())[1])(io.BytesIO())
def una(t):
    ax,v=t;p=f'{OUT}{ax}{v}.webp'
    if not os.path.exists(p): return None
    hs.L5=BAZA if LC[ax][0]<=v<=LC[ax][1] else L5v;hs.NUMIT=None;g=hs.imagine(ax,v)[0];la_fel=cod(g)==open(p,'rb').read();hs.NUMIT=NUM;n=hs.imagine(ax,v)[0];d=n.astype(int)-g;m=(hs.G(d,2)>14);a=m.sum()/100
    if a>=.4: open(p if not os.environ.get('PROBA') else f'/tmp/f/pl_{ax}{v}.webp','wb').write(cod(n))
    return ax,v,la_fel,round(float(a),1)
if __name__=='__main__':
    t0=time.time();J=[(a[0],int(a[1:])) for a in AR if len(a)>1 and a[0] in 'xyz'] or [(a,v) for a,(l,h) in dict(x=(-71,71),y=(-107,76),z=(-70,82)).items() for v in range(l,h+1)]
    if os.environ.get('PARTE'): i,n=map(int,os.environ['PARTE'].split('/'));J=J[i::n]
    with Pool(4) as p: R=[r for r in p.imap_unordered(una,J) if r]
    R.sort();print(len(R),'plane;',sum(r[3]>=.4 for r in R),'redesenate;','identice la recalculare',sum(r[2] for r in R),round(time.time()-t0),'s');print([(a+str(v),m) for a,v,_,m in R if m>=.4]);print('diferite',[a+str(v) for a,v,q,_ in R if not q])
