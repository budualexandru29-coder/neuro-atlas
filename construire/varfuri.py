# Varfurile subtiri si marginea de jos ale putamenului (a cincisprezecea verificare): forma netezita le rotunjea, iar tesutul cenusiu ramas afara purta numele fibrelor din jur.
# Se adauga tesutul luminos legat de nucleu, aflat la cel mult 6 mm de forma lui, acum cu nume de substanta alba; pragul se ia pe loc, la jumatatea drumului dintre nucleu si fibre.
#   -> out/varfuri.npz (o_s, C_s, o_d, C_d: harti de 0,2 mm; eticheta noua sau 0) si out/rep_zzzzzz_zg_varfuri.pkl (putamenul si substanta perforata anterioara).      python3 varfuri.py VOLUM_ETICHETE.npy
import sys,os,json,pickle,glob;VOL=sys.argv[1];sys.path.insert(0,'/home/user/w/scripts');import numpy as np;from multiprocessing import Pool
os.environ['ATLAS']='/home/user/w/ex/atlas7/';sys.argv=['x','proba'];W='/home/user/w/';s_=open(W+'scripts/rep_n.py').read();exec(s_[:s_.index('def plasa(')]);exec('def plasa('+s_.split('def plasa(')[1].split('\ndef ')[0].split('\nif ')[0])
from fibre_forme import ultima;from common import ap,T,Ti;from scipy.ndimage import gaussian_filter as gf,label;import scipy.ndimage as ndi;from scipy.spatial import cKDTree
S=json.load(open(W+'site/data/atlas.json'))['structuri'];ID=['']+[s['id'] for s in S];GR=['']+[s['g'] for s in S];OA=np.array([-72,-107.5,-69.]);OU=np.array([-98.05,-134.05,-72.05]);H=.2;REP='rep_zzzzzz_zg_varfuri'
e=lambda m:edt_.edt(np.ascontiguousarray(m),parallel=1)*H
# marginea de jos a putamenului, trasata pe scanare (x, z din lateral spre medial, mm MNI) pe felii frontale: sub ea sunt capsula externa si substanta perforata anterioara, unde numele putamenului cobora cu 3-4 mm
JOS={'s':{-1:'-31.1,-4 -29.75,-7 -28.6,-8.6 -27.4,-8.9 -25.5,-8.5 -24.4,-8.1 -23,-7.25',0:'-31.2,-4 -30,-7.7 -29.1,-8.75 -27.6,-8.9 -26,-8.8 -24.5,-8.5 -23.5,-7.6',1:'-31.2,-4 -30.1,-6.5 -29.2,-8 -27.7,-8.6 -25.5,-8.6 -24.2,-8.3 -22.5,-8.6 -21.7,-8.5',2:'-31.5,-4 -30.5,-6.5 -29.25,-8 -28,-8.5 -26.75,-8.9 -25.75,-8.6 -24.75,-8.4 -23.75,-8.9 -22.25,-9.5 -21,-9.7',3:'-31.6,-4 -30.35,-6.65 -29.6,-7.9 -27.85,-8.6 -26.1,-8.3 -24.6,-8.7 -23.1,-9.15 -22.1,-9.7 -20.1,-10.45 -19.1,-10.45',4:'-31.45,-4 -30.2,-6.4 -29.2,-7.8 -27.95,-8.45 -26.2,-8.6 -24.7,-9.15 -23.2,-9.9 -21.95,-10.35 -21.2,-10.3 -19,-10.5',
 5:'-31.4,-4 -30.5,-5.75 -29.5,-7.25 -29.2,-8.1 -28,-8.6 -26.75,-9.1 -25.5,-9.55 -24.25,-9.8 -23,-9.9 -22.7,-10.55 -21.75,-11.95 -20,-13.1 -19,-14.25 -17,-14.7',6:'-31.1,-4 -29.85,-6.75 -29.1,-7.9 -27.85,-8.9 -26.6,-9.6 -25.1,-9.9 -23.85,-10.25 -23.35,-11.5 -22.6,-12.4 -21.6,-13.1 -20.35,-13.5 -19.35,-14 -18.35,-14.6 -17,-15',7:'-30.6,-4 -29.7,-6.25 -28.95,-7.5 -27.95,-8.75 -26.7,-9.55 -25.2,-9.8 -24.2,-10.9 -22.95,-11.75 -21.2,-12.1 -20.2,-13 -19.2,-13.6 -17,-14.25',8:'-30.5,-4 -29.5,-6 -28.75,-7.25 -27.25,-9 -25.5,-10 -24.25,-11.1 -22.5,-11.9 -21,-12.5 -20,-13.5 -18.75,-13.9 -17,-14.25',
 10:'-30,-4 -29.1,-5.5 -27.85,-7.5 -26.85,-9.4 -25.85,-10.5 -24.35,-11.75 -22.6,-12.75 -20.85,-13.6 -20.1,-13.9 -17,-13.6',12:'-28.8,-4 -28.3,-5.9 -27.2,-7.9 -25.7,-9.4 -23.7,-11.15 -21.7,-12.65 -20.2,-13.3 -18.45,-13 -17,-12.9'},
 'd':{-1:'32.1,-4 31.5,-5.75 30.9,-7.25 30.25,-8.1 29.25,-8.75 28,-8.95 26.75,-8.6 25.25,-8.1 24.25,-7.4 23.6,-6.75',0:'32.45,-4 32.1,-5.5 31.5,-7 30.65,-8.1 29.4,-8.75 27.9,-8.95 26.15,-8.9 24.65,-8.5 23.5,-8.2 23,-7.25',1:'32.4,-4 32.1,-5.5 31.55,-7 30.7,-8.25 29.55,-9 28.05,-9.2 27.05,-9 26.05,-9.1 24.55,-9 23.4,-8.6 22.8,-8',2:'32.45,-4 32,-6.15 31.25,-7.5 30.5,-8.8 29.5,-9.5 28.25,-9.5 27.5,-8.9 27,-8.5 25.5,-9.1 24.25,-9.5 22.75,-9.8 21.25,-9.2 20.75,-7.9',3:'32.45,-4 32,-6.15 31.4,-7.65 30.5,-8.8 29.4,-9.45 28.15,-9.5 27,-9.15 25.9,-9.3 24.15,-9.8 22.65,-10.35 20.9,-10.5 19.4,-9.4',4:'32.55,-4 32.2,-6.15 31.4,-7.5 30.4,-8.65 29.05,-9.2 27.7,-9.4 26.05,-9.5 24.55,-10.3 22.5,-11.1 19.8,-11.7 17,-12',
 5:'32.4,-4 32,-5.75 31.25,-7.25 30.25,-8.5 29,-9.3 27.25,-9.9 25.5,-10.25 24,-10.45 22.75,-11 21.25,-11.8 19.5,-12 17,-12.1',6:'32.35,-4 31.8,-5.75 31,-7.25 29.9,-8.75 28.65,-9.4 26.9,-10.1 25.15,-10.75 23.4,-11 21.65,-11.05 20.4,-11.75 18.9,-12.4 17,-12.75',7:'31.7,-4 31.3,-5.5 30.4,-7.25 29.3,-8.75 27.8,-9.9 26.3,-10.55 24.3,-11.25 21.8,-11.6 19.8,-12.1 18.3,-12.6 17,-13',8:'31.45,-4 31,-5.65 30.25,-7.4 29,-8.9 27.5,-10.15 26,-11 24.25,-11.6 22,-12 19.75,-12.3 18.25,-12.8 17,-13.15',10:'30.3,-4 30,-6.15 29.4,-7.4 28.65,-8.65 27.4,-10.15 25.9,-11.4 24.15,-12.3 21.65,-12.6 18.9,-12.65 17,-12.9',12:'29.3,-4 28.9,-6.15 28.05,-8.15 26.8,-10.15 25.3,-11.5 23.3,-12.5 21.05,-12.9 18.55,-12.95 17,-12.8'}}
def fund(g,o,n): # camp cu semn: >0 deasupra marginii de jos trasate; nan in afara feliilor
    from PIL import Image,ImageDraw
    Y=[];D=[];k=4
    for y,t in JOS[g].items():
        p=[tuple(float(q) for q in w.split(',')) for w in t.split()];sgn=np.sign(p[0][0]);p=[(p[0][0]+sgn*6,20.)]+[(p[0][0],-3.5)]+p+([(p[-1][0]-sgn*12,p[-1][1])] if abs(p[-1][0])<17.5 else [])+[(p[-1][0]-sgn*(12 if abs(p[-1][0])<17.5 else 0),20.)]
        im=Image.new('L',(n[0]*k,n[2]*k));ImageDraw.Draw(im).polygon([((a-o[0])/H*k,(b-o[2])/H*k) for a,b in p],fill=1);m=np.asarray(im.resize((n[0],n[2]),Image.BOX if 0 else Image.NEAREST))>0;Y.append(y);D.append(edt_.edt(np.pad(m,1,mode='edge'))[1:-1,1:-1]*H-edt_.edt(np.pad(~m,1,mode='edge'))[1:-1,1:-1]*H)
    F=np.full(n[::-1],np.nan,np.float32)
    for j in range(n[1]):
        y=o[1]+H*j
        if -4.5<=y<=16: i=int(np.clip(np.searchsorted(Y,y),1,len(Y)-1));w=np.clip((y-Y[i-1])/(Y[i]-Y[i-1]),0,1);F[:,j]=D[i-1]*(1-w)+D[i]*w+.9*max(0,-1.2-y,y-12.4) # la capete corectura se stinge treptat
    return F
CUT={'Putamen':((8,44),(-34,30),(-22,34))}
def parte(t):
    la,g=t;l='lr'['sd'.index(g)];c=np.array(CUT[la],float);o=np.array([c[0,0] if g=='d' else -c[0,1],c[1,0],c[2,0]]);q=np.round((o-OU)/H).astype(int);o=OU+q*H;n=np.round((c[:,1]-c[:,0])/H).astype(int)
    r=ultima(la,l,REP);P=umple(ap(Ti,np.asarray(r['v'],float)),np.asarray(r['f'],np.int64),o,n,H);P=e(~(e(P)>.5))<=.5;z,_=label(P);k=np.bincount(z.ravel());k[0]=0;P=z==k.argmax()
    I=gf(np.asarray(np.load(W+'ex/u200.npy',mmap_mode='r')[q[2]:q[2]+n[2],q[1]:q[1]+n[1],q[0]:q[0]+n[0]]).astype(np.float32),.8)
    V=np.load(VOL,mmap_mode='r');k=lambda c:np.clip(np.round((o[c]+H*np.arange(n[c])-OA[c])/.5).astype(int),0,V.shape[2-c]-1);L=np.asarray(V[np.ix_(k(2),k(1),k(0))]);nr=ID.index({'Putamen':'putamen-','Nucleus caudatus':'nucleus-caudatus-'}[la]+g)
    alba=np.array(['massa-alba' in i or i.startswith('pontes-grisei') for i in ID])[L];N=L==nr;dP=e(~(P|N));A=alba&(dP<=6)
    # praguri locale: media nucleului si a fibrelor din jur
    s=3./H;d=3 # grila de 0,6 mm pentru mediile largi
    sub=lambda m:m[::d,::d,::d].astype(np.float32);mi=lambda m:ndi.zoom(gf(sub(np.where(m,I,0)),s/d)/np.maximum(gf(sub(m),s/d),1e-4),[a/b for a,b in zip(I.shape,sub(I).shape)],order=1)[:I.shape[0],:I.shape[1],:I.shape[2]]
    core=N&(e(P|N)>.6);fib=alba&(dP>2.5)&(dP<9);mn,mf=mi(core),mi(fib);K=(I>mf+.5*(mn-mf))&(mn-mf>12)
    ax=[o[c]+H*np.arange(n[c]) for c in range(3)];x,y,z_=ax[0][None,None],ax[1][None,:,None],ax[2][:,None,None];nu=lambda t:ID.index(t+g);gp=np.isin(L,[nu('globus-pallidus-lateralis-'),nu('globus-pallidus-medialis-')])
    U=K&A
    if la=='Putamen':
        F=fund(g,o,n);jos=(F<-.35*np.clip(z_+7,0,3))&(z_<-4);U&=(dP<=np.where(y>-10,1.8,6.))&(e(~gp)>1.2)&((z_>-6)|(y<-10))&~jos
    B=(N|P)&~jos;U=e(~(e(U|B)>.45))<=.47;U&=K&A&~jos;z,_=label(U|B,np.ones((3,3,3)));U&=z==np.bincount(z[B]).argmax()
    C=np.where(U,nr,0).astype(np.uint16);T_=N&jos
    if la=='Putamen': # sub margine: fasia intunecata este capsula externa, restul tine de vecinul cenusiu cel mai apropiat sau de substanta perforata
        J=jos&(F>-6)&(N|P);sa=nu('substantia-perforata-anterior-');ex=nu('capsula-externa-massa-alba-');inch=(I<mf+.4*(mn-mf))&(I>75)&(F>-1.6);inch=gf(inch.astype(np.float32),.4/H)>.45;v=np.isin(L,[k for k,t in enumerate(GR) if t[:2]=='cx']);d1,ix=ndi.distance_transform_edt(~v,return_indices=True);dl=gf(d1*H-e(L!=sa),.6/H);C=np.where(J,np.where(inch,ex,np.where((np.abs(x)>22)&(dl<0),L[tuple(ix)],sa)),C).astype(np.uint16)
        gros=e(~(e(U|B)>.85))<=.85;P2=(P&~gp|N)&~jos|U&(gros|(y<-14)) # in forma 3D raman varfurile groase; firele puntilor caudolenticulare au forma lor
    else: P2=P|U
    P2=e(~(e(P2)>.55))<=.55;P2=e(e(~P2)<=.8)>.8;z,_=label(P2);k=np.bincount(z.ravel());k[0]=0;P2=z==k.argmax()
    def forma(P2,r):
        m=plasa(P2,o,H,.4,.12,max(len(r['f']),9000));v=ap(T,np.asarray(m['v'],float));Q=np.linalg.inv(np.asarray(T)[:3,:3]);N_=np.asarray(m['n'],float)@Q;N_/=np.maximum(np.linalg.norm(N_,axis=1,keepdims=True),1e-9);t_=np.asarray(m['f'],np.int64)
        if (np.cross(v[t_[:,1]]-v[t_[:,0]],v[t_[:,2]]-v[t_[:,0]])*N_[t_[:,0]]).sum()<0: t_=t_[:,::-1]
        d=dict(v=v.astype(np.float32),f=t_,n=N_.astype(np.float32),vol=round(float(P2.sum()*H**3)));j=cKDTree(np.asarray(r['v'],float)).query(v)[1]
        for k in('ao','dist','lim'): # umbra si distanta pana la granita dintre parti, luate de pe forma veche
            if r.get(k) is not None: d[k]=np.asarray(r[k])[j]
        return d
    print(la,g,'form',round(P.sum()*H**3),'->',round(P2.sum()*H**3),'harta',round(N.sum()*H**3),'adaugat',round(U.sum()*H**3),'scos',round(T_.sum()*H**3),{ID[k]:round(v_*H**3) for k,v_ in zip(*np.unique(C[C>0],return_counts=True))},flush=True);d={(la,l):forma(P2,r)}
    q='Substantia perforata anterior';r=ultima(q,l,REP);A=umple(ap(Ti,np.asarray(r['v'],float)),np.asarray(r['f'],np.int64),o,n,H)&~P2;B=A|(C==nu('substantia-perforata-anterior-'));B=e(e(~B)<=.5)>.5;B&=~P2;B=e(~(e(B)>.35))<=.35;z,_=label(B);k=np.bincount(z.ravel());k[0]=0;B=z==k.argmax();d[q,l]=forma(gf(B.astype(np.float32),.5/H)>.45,r);print(q,g,round(A.sum()*H**3),'->',round(B.sum()*H**3),flush=True)
    return la,g,o,C,P2,d
if __name__=='__main__':
    [ultima(a,l,REP) for a in(*CUT,'Substantia perforata anterior') for l in 'lr'];Z={}
    with Pool(4) as p: R=p.map(parte,[(a,g) for a in CUT for g in 'sd'])
    F={}
    for la,g,o,C,P,m in R: F.update(m);i='p'+g;Z['o_'+i]=o;Z['C_'+i]=C;Z['P_'+i]=P
    np.savez_compressed(W+'out/varfuri.npz',**{k:v for k,v in Z.items() if k[0]!='P'});pickle.dump(F,open(W+'out/'+REP+'.pkl','wb'))
    if os.path.isdir('/tmp/f'): np.savez_compressed('/tmp/f/varfuri_p.npz',**Z)
