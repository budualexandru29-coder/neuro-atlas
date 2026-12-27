# Globul palid (a cincisprezecea verificare): in harta de start segmentul lateral se oprea cu 3-5 mm sub varful lui, iar partea de sus si din spate purta numele capsulei interne.
# Conturul intregului palid (P) si al segmentului medial (Q) sunt trasate pe sectiuni coronale ale scanarii la 0,2 mm, din doi in doi mm: |x|, z in mm MNI. Marginea dinspre capsula este foita luminoasa a palidului,
# marginea dinspre putamen este schimbarea de la tesut luminos striat la tesut intunecat, iar cele doua segmente se despart la lamina medulara mediala (inelul intunecat).
#   python3 palid.py VOLUM_ETICHETE.npy -> out/palid.npz (o_s, C_s, o_d, C_d: harti de 0,2 mm; in palid numele segmentului, in afara lui numele vecinului pentru fostele etichete de palid) si out/rep_zzzzzz_zea_palid.pkl (formele)
import sys,os,json,pickle,glob;VOL=sys.argv[1];sys.path.insert(0,'/home/user/w/scripts');import numpy as np;from multiprocessing import Pool
os.environ['ATLAS']='/home/user/w/ex/atlas7/';sys.argv=['x','proba'];W='/home/user/w/';s_=open(W+'scripts/rep_n.py').read();exec(s_[:s_.index('def plasa(')]);exec('def plasa('+s_.split('def plasa(')[1].split('\ndef ')[0].split('\nif ')[0])
from fibre_forme import ultima;from common import ap,T,Ti;from scipy.ndimage import gaussian_filter as gf,label,distance_transform_edt as edt;from scipy.spatial import cKDTree;from PIL import Image,ImageDraw
S=json.load(open(W+'site/data/atlas.json'))['structuri'];ID=['']+[s['id'] for s in S];OA=np.array([-72,-107.5,-69.]);OU=np.array([-98.05,-134.05,-72.05]);H=.2;REP='rep_zzzzzz_zea_palid'
PT={'s':{9.4:'16.4,.05 14.5,-.4 12.5,-2 12.4,-4.5 14.1,-5.2 15.7,-3.1 16.6,-1.5',8:'17.7,2.45 15.5,1.55 13.6,.2 11.4,-1.2 10.1,-3 10.7,-4.6 12.3,-6 14.1,-4.8 15.9,-3.5 17,-.95 18.1,1.55',6:'19.1,3.9 16.8,3.7 15.2,2.1 13.6,-.2 11.8,-2 9.8,-3.8 10,-4.7 11.8,-6.1 14.1,-6.5 16.1,-5.4 17.6,-3.8 18.1,-1.1 18.9,1.4 19.3,3.2',
4:'19.3,4.95 17.5,5.3 15.5,4.5 13.9,2.5 12.5,0 11.1,-2.3 9.9,-3.9 10.9,-4.8 13.2,-5.8 15.5,-6.3 17.3,-5.5 19.1,-4.9 20.1,-3 20,-.3 19.5,2.5',2:'19.9,5.5 18.2,6.4 16.1,6.1 14.3,4.7 13,2.3 12,-.2 11.3,-2.2 10,-3.6 8.6,-4.3 10,-5.4 11.8,-6.3 14.5,-6.6 17.3,-6.5 19.5,-7.1 20.7,-6.3 21.6,-3.8 22,-1.5 21.5,.95 20.4,2.8',
0:'20.7,5.9 19.3,7.2 17.3,7.4 15.2,6.3 13.7,4.3 12.5,1.8 11.8,-.5 10.9,-2.3 9,-4.8 9.8,-6.9 11.4,-8.5 14.1,-9.4 16.8,-8.8 19.1,-8.1 21.4,-7.8 23,-6.2 23.5,-3.5 23.5,-1.4 22,.9 21.1,3.4',-2:'21.5,6.6 20.2,7.6 18.4,7.3 16.6,6.2 15.2,4.1 14.1,1.9 13,-.6 11.6,-2.9 9,-5.4 9.3,-7.5 10.7,-9.5 12.3,-10.4 15.2,-9.3 18,-8 19.8,-7 22.3,-7 23.7,-6.3 24.3,-3.8 24.3,-.6 23.9,1.6 22.5,2.8 21.6,4.8',
-4:'21.4,6.6 20.2,7.8 18.9,7.4 17.5,5.9 16.4,3.6 15,.9 13.9,-1.4 12.5,-3.9 10.5,-5.8 9.3,-7.1 9.5,-9.4 10.7,-11.1 12,-11.2 14.8,-9.8 17.7,-8.6 20,-7.5 21.8,-7.3 24.3,-7.5 25.8,-6 25.5,-3 25.5,.2 24.5,2.2 22.7,4.3',-6:'21.8,7.3 20.7,8.2 19.3,7.2 18.3,5 17.4,2.8 16.1,.3 15,-2.2 14.1,-4.5 14.3,-6.5 15.2,-8 18.2,-8.2 20.9,-7.7 22.7,-6.9 25,-6.6 26.1,-5.6 26.4,-2.5 25.9,.7 24.8,2.5 23.2,4.6',
-8:'23.2,6.8 22.3,8.1 21.1,7.8 20,6.1 19.1,3.6 18.4,1.3 17.7,-1.2 17.5,-3.7 17.6,-6 18.1,-7.8 20.5,-8 23,-7.5 25,-7.4 26,-6 26.6,-3.5 26.8,-1 26,1.5 25,3.8 23.9,5.6',-10:'23.6,5.7 22.5,7.2 21.4,5.7 20.6,3.2 20.2,.7 19.6,-2 19.1,-4.3 19.1,-6.5 19.8,-7.5 22.3,-7.7 24.3,-7.2 25.9,-7 26.5,-5.2 26.9,-2 26.7,.7 25.9,3.2 24.8,4.6',
-12:'25,5 23.9,6.3 22.5,5 21.7,2.9 21.2,.2 21,-2.5 20.9,-4.6 21.6,-6.6 23.4,-6.3 25,-6.6 26.4,-6.6 26.6,-4.4 27,-1.6 26.7,.6 25.8,2.7',-14:'25.5,3.7 24.5,4.8 23.4,4.1 22.9,2.1 23,-.2 23.2,-2.5 23.2,-4.7 24.1,-6.3 25.7,-6.5 26.6,-5 26.8,-2.5 26.5,.3 26.1,2.1',-16:'26.6,1.5 25.5,3.4 24.5,2.2 24,-.3 24.1,-3.5 24.3,-5.7 25.5,-7.2 27.3,-7.2 27.7,-5.3 27.5,-2.5 27,-.3',
-18:'27.5,.7 26.4,1.4 25.2,-.2 24.8,-2.5 25,-4.7 26.1,-6.3 28,-6.5 28.8,-4.7 28.4,-2.5 28,-.6',-19:'28.1,1.4 27.2,1.7 25.6,-.6 25.6,-3.1 26.7,-4.9 28.1,-4.7 29,-2.2'},
'd':{9.4:'16.9,-.3 16,.3 13,-.6 10.8,-1.5 10.3,-3 11,-4.5 12.5,-5.2 13.6,-4 15.2,-2.4',8:'18.5,3.4 17.4,3.8 15.8,2.2 14.2,.6 11.9,-.7 9.6,-1.9 9,-3.5 10.5,-5.3 12.4,-5.7 14.2,-4.6 16,-3.7 17.1,-1.4 18.3,.6',6:'18.5,4.1 17.1,4.4 15.5,3.2 13.7,1.4 12.1,-.6 10.5,-2.7 8.7,-4.3 9.6,-5.4 12.4,-6.3 14.6,-6 16.9,-5.4 18.5,-3.8 19.3,-1.5 19.3,.7',
4:'20.3,2.5 19,4.3 17.4,5.2 15.8,4.7 14.2,3.4 12.6,1.1 11,-.7 9.6,-2.8 9.2,-3.9 11.5,-5 14.2,-5.5 16.9,-5.7 19,-6 20.3,-4.6 20.8,-2.1 20.5,.2',2:'21,4.8 20.1,6.2 18.3,6.4 16.5,6 15.1,4.8 13.7,3 12.6,.7 11.2,-1.1 9.6,-2.7 8.7,-3.8 9.9,-5.2 11.9,-6.6 14,-7.4 16,-7 17.8,-6 20.1,-6.1 21.7,-5.2 22.4,-2.5 21.9,.3 21.2,3',
0:'21.5,5.2 20.8,6.8 18.7,7.4 16.9,6.5 15.1,4.7 13.7,2.7 12.6,.6 11.2,-1.2 9.9,-3 9.2,-5.3 9.6,-7.5 11.5,-9.1 13.7,-9.8 16.5,-8.9 18.3,-7.5 20.5,-6.9 22.6,-6.9 23.4,-4.8 23.3,-1.6 22.6,1.1 21.7,3.4',-2:'22.6,5.3 21.5,6.9 19.4,7.6 17.8,7.1 16.7,5.3 15.5,3.5 14.2,1.4 13,-.6 11.7,-2.9 9.6,-5.2 9.2,-7.5 9.9,-9.7 11.5,-10.6 14.2,-9.5 16.9,-8.4 19.6,-7 21.9,-7 24,-6.3 24.5,-3.8 24.3,-.6 23.5,2.1 22.8,3.7',
-4:'23.3,5.2 22.1,7.2 20.1,7.9 18.7,7 17.8,5.2 16.7,3.1 15.5,1.1 14.2,-1 13,-3.2 11.5,-5.7 10.3,-7.5 10.1,-9.6 11.5,-10.6 14.2,-9.6 16.9,-8.5 19.6,-7.1 21.7,-6.3 24.2,-6.6 26,-6 26.5,-3 25.5,-.3 24.6,2 23.6,3.6',-6:'24,6.2 22.6,7.3 20.8,7.6 19.9,6.2 19,4.4 17.8,2.3 16.7,-.2 15.8,-2.7 15.3,-4.7 15.5,-6.5 16.5,-7.9 18.3,-8.3 20.5,-7.9 22.1,-6.8 23.7,-6.3 25.8,-6.8 26.4,-4.7 26.2,-1.5 25.5,1.6 24.6,4.1',
-8:'24,5.4 22.6,7.2 20.8,6.5 19.9,4.3 19.4,2 18.5,.2 17.9,-2.1 17.8,-4.8 17.9,-7.3 19.4,-7.5 21.7,-7.5 23.5,-6.9 25.5,-6.4 26.5,-5.3 26.5,-3 26,-.3 25.1,2.5',-10:'24.6,4.6 23.7,6 22.6,5.7 21.5,3.9 20.8,1.6 20.3,-.2 19.6,-2 19.4,-4.3 19.9,-6.8 21.9,-7 24.6,-7 26.5,-6.1 27.3,-4.3 27,-1.5 26.4,1.2 25.5,3.2',
-12:'25.5,3.1 24.6,4.3 23.3,3.1 22.4,1.1 21.9,-1.2 21.8,-3.5 22.1,-5.3 23.7,-6.2 25.5,-6.1 26.9,-5.3 27.3,-3 26.9,-.3 26.4,1.8',-14:'26.2,1.6 25.1,2.3 24.2,.3 23.7,-2 24.2,-4.7 25.5,-6.1 26.9,-7 27.8,-5.2 27.4,-2.9 26.9,-.6',-16:'26.9,.6 25.8,.2 24.9,-1.6 24.6,-3.9 25.3,-5.7 27.1,-6.6 28.3,-6.6 28,-4.4 27.6,-1.6',-18:'27.8,.7 26.7,-.2 26,-2 26.2,-4 27.8,-4.7 29,-4 28.2,-2',-18.6:'28,0 27.3,-.4 27,-1.8 27.4,-3.2 28.4,-3.3 28.6,-2'}}
QM={'s':{1.4:'13,-1.6 14.5,-1.4 16,-2.3 16.8,-3.8 16.6,-5.5 15.5,-7.5 13,-9 9.5,-7 9,-4.6 11.5,-2.2',0:'13.2,.2 15,.2 16.8,-.7 18.1,-2.3 18.5,-4.4 18.1,-6.6 16.8,-9.2 14.1,-10.3 9.1,-8 8.6,-4.6 11.9,-.3',-2:'15.6,2.4 17,.05 18.9,-1.5 19.6,-3.1 19.5,-5.4 18.4,-8.6 15,-10.5 12,-11.5 8,-9 8,-5 13,.5',-4:'16.8,2.2 18.1,1 19.8,-1 21,-2.5 21.6,-4.6 20.9,-6.9 21.1,-8 14,-11.5 10,-12.5 7,-10 7.5,-7 14.5,1.5',
-6:'18,.5 19.8,-.2 21.6,-1.5 22.5,-3.4 22.8,-5.6 22.7,-7.2 20,-9.5 14,-9 12.5,-5 15,0',-8:'19.3,.7 20.9,.3 22.2,-.7 23,-2.8 23.3,-5.3 23.1,-7.8 21,-9 16.5,-9 16,-3 17.5,.5',-10:'20.9,-.6 22.3,-.9 23.1,-2 23.6,-4 23.9,-7.2 22,-9 18.5,-8.5 18,-4 19.5,-.8',-12:'22,-1 23.2,-.7 23.7,-2.5 24,-4.6 24.1,-6.6 23,-8 20,-7.5 20,-3 21,-1',-13.2:'22.4,-2 23,-2 23.4,-3 23.6,-4.6 23.5,-6 22.6,-7 21.4,-6.4 21.6,-3.4'},
'd':{1.4:'13,-1 15,-1.2 16.6,-2.4 17.4,-4.2 17,-6 16,-8 13.5,-9.5 9.5,-7.5 8.8,-4.4 11.4,-1.8',0:'12.4,.2 15.1,.5 16.9,-.05 18.3,-1.9 19,-3.9 18.5,-6 17.8,-7.5 17.6,-9.1 13.5,-11 8,-8.5 8,-4 11,-.8',-2:'14.9,2.5 16.5,2.1 18,.95 19.5,-.9 20.4,-3.1 20.3,-5.6 19.4,-7.2 19.4,-9 12,-12 7.5,-9 8,-5 13,.5',-4:'17.1,2.5 18.3,1.8 19.7,0 21,-1.9 21.8,-4.1 21.8,-6.2 21.5,-7.5 13,-12 8.5,-10 9,-6.5 14,.5',
-6:'18.3,2.3 19.6,2.1 21,.3 22.4,-2 23,-4.3 23.3,-6.5 22,-8.5 16,-9.5 14,-5 16,0',-8:'19,1 20.3,1.3 21.8,0 23.2,-2.3 23.8,-4.6 23.7,-7.1 23,-9 17,-9 16.5,-3 17.5,.5',-10:'20.8,.3 22,.4 23.2,-1.3 24.2,-3.6 24.6,-7 23,-8.5 19,-8 18.5,-3 20,0',-12:'22.1,-.3 23.3,-.3 23.8,-2.1 24.3,-4.4 24.4,-6.4 23,-8 21,-7 21,-1',-13.2:'22.8,-1.8 23.4,-1.8 23.7,-3 24.1,-4.6 24.1,-5.8 23.2,-6.6 22,-5.8 22,-3'}}
e=lambda m:edt_.edt(np.ascontiguousarray(m),parallel=1)*H
def corp(K,x,y,z): # conturul fiecarei sectiuni -> distanta cu semn; intre sectiuni distantele se amesteca liniar, deci forma trece neted de la una la alta
    q=6;Y=sorted(K);D=[]
    for v in Y:
        p=[tuple(float(t) for t in w.split(',')) for w in K[v].split()];im=Image.new('L',(len(x)*q,len(z)*q));f=1 if x[1]>x[0] else -1;ImageDraw.Draw(im).polygon([((f*(a-x[0])/H+.5)*q,((b-z[0])/H+.5)*q) for a,b in p],fill=1);m=np.asarray(im)>0
        d=(edt(m)-edt(~m))[q//2::q,q//2::q]*H/q;D.append(d)
    F=np.empty((len(z),len(y),len(x)),np.float32)
    for j,v in enumerate(y):
        i=int(np.clip(np.searchsorted(Y,v),1,len(Y)-1));w=(v-Y[i-1])/(Y[i]-Y[i-1]);k=np.clip(w,0,1);F[:,j]=D[i-1]*(1-k)+D[i]*k-1.6*max(0,Y[0]-v,v-Y[-1]) # la capete se inchide rotunjit
    return gf(F,(1.,2.,1.))
def forma(M,o,r):
    m=plasa(M,o,H,.4,.12,max(len(r['f']),9000));v=ap(T,np.asarray(m['v'],float));Q=np.linalg.inv(np.asarray(T)[:3,:3]);N_=np.asarray(m['n'],float)@Q;N_/=np.maximum(np.linalg.norm(N_,axis=1,keepdims=True),1e-9);t_=np.asarray(m['f'],np.int64)
    if (np.cross(v[t_[:,1]]-v[t_[:,0]],v[t_[:,2]]-v[t_[:,0]])*N_[t_[:,0]]).sum()<0: t_=t_[:,::-1]
    d=dict(v=v.astype(np.float32),f=t_,n=N_.astype(np.float32),vol=round(float(M.sum()*H**3)));j=cKDTree(np.asarray(r['v'],float)).query(v)[1]
    for k in('ao','dist','lim'):
        if r.get(k) is not None: d[k]=np.asarray(r[k])[j]
    return d
def parte(g):
    l='lr'['sd'.index(g)];lo=np.array([6. if g=='d' else -31.,-21.,-14.]);q=np.round((lo-OU)/H).astype(int);o=OU+q*H;n=(125,170,120);y=o[1]+H*np.arange(n[1]);z=o[2]+H*np.arange(n[2]);x=o[0]+H*np.arange(n[0])
    V=np.load(VOL,mmap_mode='r');k=lambda c:np.clip(np.round((o[c]+H*np.arange(n[c])-OA[c])/.5).astype(int),0,V.shape[2-c]-1);L=np.asarray(V[np.ix_(k(2),k(1),k(0))]);nu=lambda t:ID.index(t+'-'+g)
    P=corp(PT[g],np.abs(x),y,z)>0;Q=(corp(QM[g],np.abs(x),y,z)>0)&P;GL,GM,PU=nu('globus-pallidus-lateralis'),nu('globus-pallidus-medialis'),nu('putamen');alba=np.array([('massa-alba' in i) or i.startswith('pontes-grisei') for i in ID])[L];alba|=np.isin(L,[nu('nuclei-cholinergici-prosencephali-basalis')])
    pu=L==PU;vechi=np.isin(L,[GL,GM]);lib=alba|vechi
    # fasia de fibre ramasa intre palid si putamen (sub 1,2 mm) tine de palid
    fas=lib&~P&(e(~P)<=1.2)&(e(~pu)<=1.2);fas=fas&(e(~P)+e(~pu)<=1.5);P|=fas;G=P&lib
    G=gf(G.astype(np.float32),.9)>.5;G&=lib;G=e(~(e(G)>.4))<=.45;G&=lib;j,c=label(G);w=np.bincount(j.ravel());w[0]=0;G=j==w.argmax()
    # sub z = -5,5 raman doar partile mai groase de 2 mm: foitele de la baza segmentului lateral sunt fibre
    G&=(z[:,None,None]>=-5.5)|(e(~(e(G)>1.))<=1.);j,c=label(G);w=np.bincount(j.ravel());w[0]=0;G=j==w.argmax()
    M=G&Q;M=(gf(M.astype(np.float32),1.2)/np.maximum(gf(G.astype(np.float32),1.2),1e-3)>.5)&G;j,c=label(M);w=np.bincount(j.ravel());w[0]=0;M=j==w.argmax();C=np.where(M,GM,np.where(G,GL,0)).astype(np.uint16)
    ok=(L>0)&~vechi&~pu;v=L[tuple(edt(~ok,return_distances=False,return_indices=True))];r=vechi&~G;C[r]=v[r]
    # hotarul palidului trece cu 0,6 mm peste marginea etichetelor vechi, ca in taieturile de 0,2 mm sa nu ramana un chenar cu numele vechi
    b=(C==0)&(e(~r)<=.6);C[b]=v[b]
    u=lambda m:round(m.sum()*H**3);print(g,'palid vechi',u(L==GL),u(L==GM),'nou',u(G&~M),u(M),'de la',{ID[a]:round(c_*H**3) for a,c_ in zip(*np.unique(L[G&~vechi],return_counts=True)) if c_>250},'catre',{ID[a]:round(c_*H**3) for a,c_ in zip(*np.unique(C[r],return_counts=True)) if c_>250},flush=True)
    d={} # forma 3D: crestaturile lasate de fasciile putamenului se umplu, crestele subtiri se rotunjesc
    for la,m in(('Globus pallidus lateralis',G&~M),('Globus pallidus medialis',M)): m=e(e(~m)<=.9)>.9;m=e(~(e(m)>.6))<=.6;m=gf(m.astype(np.float32),2.2)>.47;j,c=label(m);w=np.bincount(j.ravel());w[0]=0;d[la,l]=forma(j==w.argmax(),o,ultima(la,l,REP))
    return g,o,C,d
if __name__=='__main__':
    [ultima(a,l,REP) for a in('Globus pallidus lateralis','Globus pallidus medialis') for l in 'lr'];Z={};F={}
    with Pool(2) as p:
        for g,o,C,d in p.imap(parte,'sd'): Z['o_'+g]=o;Z['C_'+g]=C;F.update(d)
    np.savez_compressed(W+'out/palid.npz',**Z);pickle.dump(F,open(W+'out/'+REP+'.pkl','wb'))
