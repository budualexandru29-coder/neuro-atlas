# Campurile lui Forel (a cincisprezecea verificare): substanta alba dintre talamus, zona incerta, nucleul subtalamic si nucleul rosu purta numele mezencefalului sau al substantei albe bazale, despartite de un plan drept (y = -15,5).
# Hotarul diencefal | mezencefal este planul dintre comisura posterioara si marginea din spate a corpilor mamilari; deasupra lui, tesutul inchis la culoare tine de campurile lui Forel (Campi perizonales), iar cenusiul luminos
# de langa ventriculul III de hipotalamusul posterior (sub z = -2,6) sau de talamus. In fata campurile se opresc la varful dintre zona incerta si tractul mamilotalamic. Nucleii vecini nu se ating.
#   python3 forel.py VOLUM_0,5mm.npy -> out/forel.npz (o_, C_ la 0,2 mm, P = etichetele care pot fi inlocuite) si out/rep_zzzzzz_zeba_forel.pkl (formele, structuri noi); numerele noi: 1247 (stanga), 1248 (dreapta)
import sys,json;VOL=sys.argv[1] if len(sys.argv)>1 else '';import numpy as np;from scipy.ndimage import gaussian_filter as gf,distance_transform_edt as edt,label,binary_fill_holes
W='/home/user/w/';ID=['']+[s['id'] for s in json.load(open(W+'site/data/atlas.json'))['structuri']];NR=dict(s=1247,d=1248);H=.2;OA=np.array([-72,-107.5,-69.]);OU=np.array([-98.05,-134.05,-72.05])
def plan(y): return -(y+26)*12/13 # comisura posterioara (y -26, z 0) - marginea din spate a corpilor mamilari (y -13, z -12)
if __name__=='__main__':
    V=np.load(VOL,mmap_mode='r');U=np.load(W+'ex/u200.npy',mmap_mode='r');s0=open(W+'scripts/acord_sectiuni.py').read();N={'__name__':'ac'};sys.argv=['x'];exec(compile(s0[:s0.index('def una(')],'ac','exec'),N);N['FOR_'].clear();R={};REZ=[]
    from fibre_forme import ultima,umple,cutie,plasa;import fibre_forme as FF,pickle;from common import ap,T,Ti
    for g in 'sd':
        lo=np.array([-22. if g=='s' else 0.,-30.,-16.]);a=np.round((lo-OU)/H).astype(int);o=OU+a*H;n=(110,125,95);ax=[o[k]+H*np.arange(n[k]) for k in range(3)];L=N['membrane'](np.asarray(V[np.ix_(*[np.round((ax[k]-OA[k])*2).astype(int) for k in(2,1,0)])]).copy(),ax)
        r=gf(np.asarray(U[a[2]:a[2]+n[2],a[1]:a[1]+n[1],a[0]:a[0]+n[0]]).astype(np.float32),1.5);X,Y,Z=np.abs(ax[0])[None,None],ax[1][None,:,None],ax[2][:,None,None];nu=lambda t:ID.index(t+'-'+g)
        ME,BA,HY,TH=ID.index('mesencephalon'),nu('substantia-alba-basalis-massa-alba'),nu('hypothalamus-regio-mammillaris'),nu('thalamus');lib=np.isin(L,[ME,BA])&(Z>plan(Y))&(Z<1.5)
        lib&=(Y< -7.2-.75*(X-4.5))|(L==ME) # linia varfului dintre zona incerta si tractul mamilotalamic
        cen=lib&(r>150)&(X<5.5);cen=gf(cen.astype(np.float32),1.5)>.5;cen&=lib;F=lib&~cen;j,c=label(F);w=np.bincount(j.ravel());w[0]=0;F=j==w.argmax();rest=lib&~cen&~F
        C=np.zeros(L.shape,np.uint16);C[F]=NR[g];C[cen]=np.where(np.broadcast_to(Z,L.shape)<-2.6,HY,TH)[cen];u=lambda m:round(m.sum()*H**3,1);print(g,'campuri',u(F),'din',{ID[t]:u((L==t)&F) for t in(ME,BA)},'cenusiu',u(cen),'hipotalamus',u(cen&(Z<-2.6)),'rest',u(rest),'bazala ramasa',u(L==BA)-u((L==BA)&F))
        R['o_'+g]=o;R['C_'+g]=C
        # forma 3D: campurile fara nucleii vecini, rotunjite
        l='lr'['sd'.index(g)];E=C==NR[g];A=ap(T,np.array([[x,y,z] for x in ax[0][[0,-1]] for y in ax[1][[0,-1]] for z in ax[2][[0,-1]]]));h=.2;b0,nb=cutie(np.stack([A.min(0),A.max(0)]),h,2);zz,yy,xx=np.meshgrid(*[b0[k]+h*np.arange(nb[k]) for k in(2,1,0)],indexing='ij');M=ap(Ti,np.stack([xx,yy,zz],-1).reshape(-1,3));q=[np.round((M[:,k]-o[k])/H).astype(int) for k in range(3)];ok=np.all([(q[k]>=0)&(q[k]<n[k]) for k in range(3)],0);B=np.zeros(len(M),bool);B[ok]=E[q[2][ok],q[1][ok],q[0][ok]];B=gf(B.reshape(xx.shape).astype(np.float32),1.8)>.5
        NU=np.zeros(B.shape,bool)
        for a_ in ('Thalamus','Nucleus reticularis thalami','Zona incerta','Nucleus subthalamicus','Substantia nigra','Nucleus ruber','Globus pallidus medialis','Area tegmentalis ventralis','Capsula interna, crus posterius (massa alba','Hypothalamus','Columna fornicis'):
            for l_ in (l,'m','','0'):
                p=ultima(a_,l_,'rep_zzzzzz_zeba')
                if p is not None: break
            if p is None: print('lipsa',a_);continue
            v,f=p['inch'] if p.get('inch') is not None else (p['v'],p['f']);u_=umple(np.asarray(v,float),np.asarray(f),b0,nb,h);NU|=u_
        # foaia dintre nucleul rosu si talamus este subtire: golurile din ea se inchid cu o foaie de 1 mm asezata la inaltimea marginii golului, iar degetele de sub z = -8 mm, mai inguste de 2 mm, se scot
        d_=lambda m:edt(m)*h;B&=~NU;B&=d_(~(d_(B)>.45))<=.47;j,c=label(B);w=np.bincount(j.ravel());w[0]=0;B=j==w.argmax();yv=np.arange(nb[1])[None,:,None];pr=B.any(1);gol=binary_fill_holes(pr)&~pr
        sus=np.where(pr,nb[1]-1-B[:,::-1].argmax(1),0).astype(float);run=np.where(pr,np.minimum((np.cumprod(np.take_along_axis(B,np.clip(sus[:,None]-np.arange(12)[None,:,None],0,None).astype(int),1),1)).sum(1),12),0);me=sus-run/2.+.5;im=pr&(run<10)
        gm=lambda m:gf(m.astype(float),4);ni=gm(np.where(im,me,0))/np.maximum(gm(im),1e-6);G_=np.abs(yv-ni[:,None])<=2.6;gl=edt(~gol)*h<=.6;B|=G_&gl[:,None];print('   goluri inchise',round(gol.sum()*h*h,1),'mm2')
        jos=ap(Ti,np.stack([xx,yy,zz],-1).reshape(-1,3))[:,2].reshape(B.shape)<-8;B&=~jos|(d_(~(d_(B)>1.))<=1.02)
        B=gf(B.astype(np.float32),1.5)>.5;j,c=label(B);w=np.bincount(j.ravel());w[0]=0;B=j==w.argmax();p=plasa(B,b0,h,.35,.05,6000);print('   forma',round(B.sum()*h**3),'fete',len(p['f']))
        REZ.append(dict(src='E',key='CPZ',side=l,ro='Câmpurile lui Forel (substanța albă subtalamică)',la='Campi perizonales',g='di',c='#cdb98f',fid='S',vol=u(F),nota='Fibrele dintre talamus, zona incerta, nucleul subtalamic și nucleul roșu: fasciculul lenticular (H2), fasciculul talamic (H1) și câmpul prerubral (H). Pe aici ajung la talamus ieșirile globului palid și ale cerebelului.',ao=None,v=np.asarray(p['v'],np.float32),f=np.asarray(p['f']),n=np.asarray(p['n'],np.float32)))
    R['P']=np.array([ID.index('mesencephalon'),*(ID.index('substantia-alba-basalis-massa-alba-'+g) for g in 'sd')]);np.savez_compressed(W+'out/forel.npz',**R);pickle.dump(dict(noi=REZ),open(W+'out/rep_zzzzzz_zeba_forel.pkl','wb'))
