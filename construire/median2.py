# Fata mediana a fiecarei emisfere, luata direct din scanarea la 0,1 mm: se porneste din planul median si se inainteaza lateral pana la primul tesut, ca la un creier sectionat in doua si privit dinspre mijloc.
# Relieful (adancimea) devine suprafata, iar intensitatea citita chiar sub ea devine imaginea aplicata pe ea. -> out/med2_<x>.npz si site/data/median-<x>.webp
import sys;sys.path.insert(0,'/home/user/w/scripts')
from common import *
import numpy as np,json,gzip,edt as edt_,pyfqmr
from PIL import Image
from scipy.ndimage import gaussian_filter as gf,median_filter,label,map_coordinates as mc,distance_transform_edt as dt
H_=W+'hd/';A1=np.load(H_+'A100.npy')[:3,3];U=np.load(H_+'u100.npy',mmap_mode='r');Y=(-76.,46.);ZZ=(-36.,50.);XA,XB=-14.,14.;PL={'L':.1,'R':-.5} # planul de pornire: septul pelucid este putin inclinat
ix=lambda a,k:int(round((a-A1[k])/.1));D=W+'site/data/'
def citeste():
    o=[]
    for k in range(ix(ZZ[0],2),ix(ZZ[1],2),2): s=np.asarray(U[k:k+2,ix(Y[0],1):ix(Y[1],1),ix(XA,0):ix(XB,0)]).astype(np.uint16);o.append((s.reshape(1,2,s.shape[1]//2,2,s.shape[2]//2,2).sum((1,3,5))/8).astype(np.uint8))
    np.save('/tmp/med.npy',np.concatenate(o))
E=lambda m:edt_.edt(np.ascontiguousarray(m),parallel=2)*.2
CUL=np.array([[60,.70,.52,.46],[88,.88,.77,.67],[106,.955,.91,.835],[122,.945,.885,.80],[150,.905,.80,.70],[178,.855,.695,.605],[205,.81,.60,.525],[235,.79,.56,.49]]) # intensitate -> culoare: substanta alba crem, substanta cenusie roz-bruna
if __name__=='__main__':
    if not os.path.exists('/tmp/med.npy') or np.load('/tmp/med.npy',mmap_mode='r').shape[2]!=140: citeste()
    h=sys.argv[1];sg=-1 if h=='L' else 1;xs={'L':'s','R':'d'}[h];V=np.load('/tmp/med.npy');i0=int(round((PL[h]-XA)/.2));v=V[:,:,:i0][:,:,::-1] if h=='L' else V[:,:,i0:];n=v.shape
    t=v>78;q=E(t)>.75;q=(E(~q)<=.95)&t;zz=ZZ[0]+.2*np.arange(n[0]);yy=Y[0]+.2*np.arange(n[1]);b=np.ix_((zz>-4)&(zz<26),(yy>-6)&(yy<30));p=np.zeros(n[:2],bool);p[b]=True;q|=t&p[...,None];c,k=label(q);z=np.bincount(c.ravel());z[0]=0;q=c==z.argmax()
    j=np.where(q.any(2),q.argmax(2),n[2]-1);I_,J_=np.indices(j.shape);a=v[I_,J_,np.maximum(j-1,0)].astype(np.float32);b=v[I_,J_,j].astype(np.float32);d=np.where(j==0,0,(j-np.clip((b-78)/np.maximum(b-a,1),0,1)))*.2;d=np.where(q.any(2),d,n[2]*.2).astype(np.float32) # adancimea, cu precizie sub un voxel
    # eticheta structurii lovite
    from citire import S
    G=np.array(['']+[s['g'] for s in S]);NM=np.array(['']+[s['id'] for s in S]);qj=json.load(open(D+'irm.json'));X_,Y_,Z_=qj['dim'];B=np.frombuffer(gzip.decompress(open(D+'etichete.bin','rb').read()),np.uint8);N=X_*Y_*Z_;L=(B[:N].astype(np.uint16)|B[N:].astype(np.uint16)<<8).reshape(Z_,Y_,X_);oL=np.array(qj['org'])
    alt={'s':'-d','d':'-s'}[xs];inc=np.array([i>0 and s_[:2]!='cx' and s_ not in('me','vn','ar','nc','cbl','ms','bs','bn','cn','ve','ey') and not i_.startswith('plexus') for i,(s_,i_) in enumerate(zip(G,NM))]);alb=np.char.startswith(NM,'substantia-alba-hemi')
    lo=np.floor((np.array([-16,Y[0]-2,ZZ[0]-2])-oL)/.5).astype(int);hi=np.ceil((np.array([16,Y[1]+2,ZZ[1]+2])-oL)/.5).astype(int);lo=np.maximum(lo,0);C=L[lo[2]:hi[2],lo[1]:hi[1],lo[0]:hi[0]];oC=oL+lo*.5
    zi,yi=np.meshgrid(zz,yy,indexing='ij');pt=lambda e:np.stack([PL[h]+sg*(d+e),yi,zi],-1);cit=lambda F,p,o_=1:mc(F,((p-oC)/.5)[...,::-1].reshape(-1,3).T,order=o_,mode='nearest').reshape(p.shape[:-1])
    di=edt_.edt(np.ascontiguousarray(~inc[C]),parallel=2)*.5;de=edt_.edt(np.ascontiguousarray(~((C>0)&~inc[C]&~np.isin(G[C],['ve']))),parallel=2)*.5;f=gf((de-di).astype(np.float32),.7);m=cit(f,pt(.4))-np.clip(cit(di.astype(np.float32),pt(.3))-.35,0,9)*3
    m=np.where(d<LAT_ if (LAT_:=9.) else 0,m,-3.);c,k=label(m>0);z=np.bincount(c.ravel());z[0]=0;m=np.where((c==z.argmax())|(m<=0),m,-.5);gol=label(~(m>0))[0];z=np.bincount(gol.ravel());z[0]=0;mici=(z<900)[gol]&(gol>0)&(d<9);m=np.where(mici,.5,m);mm=m>0;mm=E(E(~(E(mm)>1.5))<=1.45);mm=(mm>0);m=gf((np.minimum(E(mm),2)-np.minimum(E(~mm),2)).astype(np.float32),2.2) # contur curat: fara fire de vase si membrane
    # imaginea la 0,1 mm, citita in primii 0,3 mm de tesut
    k2=2;nz,ny=n[0]*k2,n[1]*k2;ds=gf(median_filter(d,5),1.2);sal=gf((np.abs(d-ds)>.5).astype(np.float32),1)>.3;du=np.where(sal,d,ds);dh=mc(du,np.meshgrid((np.arange(nz)-.5)/2,(np.arange(ny)-.5)/2,indexing='ij'),order=1,mode='nearest');per=np.clip((dh-.15)/.5,0,1) # perete de ventricul: se citeste mai adanc, sub ependim
    z0,y0=ix(ZZ[0],2),ix(Y[0],1);x=ix(PL[h],0)+sg*dh/.1-(ix(XA,0)-5);im=np.zeros((nz,ny),np.float32);ad=im.copy();J=np.arange(ny)
    for k in range(nz):
        s=np.asarray(U[z0+k,y0:y0+ny,ix(XA,0)-5:ix(XB,0)+5]).astype(np.float32)
        for e in(11,14,17): i=np.clip(np.round(x[k]+sg*e).astype(int),0,s.shape[1]-1);ad[k]+=s[J,i]/3
        for e in range(6): y=np.clip(x[k]+sg*((.5+e*.6)*(1-per[k])+(6+e*1.4)*per[k]),0,s.shape[1]-2);i=y.astype(int);w=y-i;im[k]+=(s[J,i]*(1-w)+s[J,i+1]*w)/6
    gri=np.isin(G[ec:=cit(C,pt(.8),0).astype(int)],['th','hy','di','bg','hp','am','ve','bn'])|np.char.startswith(NM[ec],'substantia-alba-basalis');gri=np.kron(gf(gri.astype(np.float32),2.5),np.ones((2,2),np.float32));im=im+np.clip(gri*2-.3,0,1)*np.maximum(ad-im,0) # langa apa imaginea este amestecata: la peretii cenusii se ia tesutul de dedesubt
    im=np.where(per>.5,gf(im,1.6),im);tr=np.kron(sal,np.ones((2,2)))>0;tr|=(im<92);tr=E(~tr)<=.7;tr&=~np.kron(p&(d<.8),np.ones((2,2),bool))|(im<92);ii=dt(tr,return_distances=False,return_indices=True);im=np.where(tr,gf(im[tuple(ii)],2.),im) # treptele de adancime iau culoarea tesutului de langa ele
    im=im+.6*(im-gf(im,2.2));im=im+.25*(im-gf(im,14));rgb=np.stack([np.interp(im,CUL[:,0],CUL[:,c]) for c in(1,2,3)],-1)
    dv=np.kron(ds,np.ones((2,2)));occ=np.clip(gf(np.minimum(dv,6),14)-dv,-3,0)*.10;rgb*=np.clip(1+occ,.6,1)[...,None]*(1-.10*gf(tr.astype(np.float32),2))[...,None]
    mk=np.asarray(Image.fromarray(m).resize((ny,nz),Image.BILINEAR));a=np.clip(mk*2.2+.5,0,1);ax=(a<=0);ii=dt(ax,return_distances=False,return_indices=True);rgb=rgb[tuple(ii)] # culoarea se prelungeste sub margine, fara halou
    Image.fromarray((np.dstack([rgb,a])[::-1]*255).round().astype(np.uint8),'RGBA').save(D+f'median-{xs}.webp',quality=86,method=6);Image.fromarray((np.where(a[...,None]>.5,rgb,.1)[::-1]*255).astype(np.uint8)).save(f'/tmp/medc_{h}.png')
    # relieful, ca retea de 0,4 mm, impartit pe structuri
    e=cit(np.arange(C.size,dtype=np.int64).reshape(C.shape)*0+C,pt(.6),0).astype(int);bun=inc.copy();bun&=~np.char.endswith(NM,alt);ie=dt(~bun[C],return_distances=False,return_indices=True);Cn=C[tuple(ie)];e=cit(Cn,pt(.6),0).astype(int);np.savez(W+f'out/med2_{xs}.npz',d=ds,m=m,e=e,p=PL[h]);print(h,'masca',(m>0).mean().round(3),os.path.getsize(D+f'median-{xs}.webp'))
    g=np.bincount(e[m>0]);print([(NM[i],int(g[i])) for i in np.argsort(-g)[:14]])
