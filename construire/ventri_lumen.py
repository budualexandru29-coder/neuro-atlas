# Ventriculii laterali adusi la lumenul vazut pe scanare: suprafata lor intra 1-1,5 mm in corpul calos, in nucleul caudat si in marginea fornixului. Din forma de pana acum se scoate tesutul plin legat de
# peretii din afara, se pastreaza plexul coroid si se adauga lichidul din colturile ascutite. Coarnele occipital si temporal lipite (unde peretii se ating) raman cum au fost trasate.
# python3 ventri_lumen.py -> out/rep_zzzzzz_z_ventri.pkl si out/ventri_lumen.npz (mastile pe grila etichetelor)
import sys;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','proba']
from common import *
sys.argv=['x','niciuna'];import rep_zzzz_forme as RF
from rep_zzzz_forme import umple,plasa,scan,cutie,E
from scipy.ndimage import gaussian_filter as gf,label,binary_fill_holes
from scipy.ndimage import zoom
h=.25;PR=98;R={};MA={};CUR={**pickle.load(open(W+'out/rep_zw_nuclei.pkl','rb')),**pickle.load(open(W+'out/rep_zzzz_forme.pkl','rb'))}
PX=pickle.load(open(W+'out/rep_zv_plex.pkl','rb'));PX.update({k:v for k,v in pickle.load(open(W+'out/rep_zzz_forme.pkl','rb')).items() if k[0].startswith('Plexus chor')});inch=lambda M,r:E(E(~M,h)<=r,h)>r
mare=lambda M:(lambda l:l==np.argmax(np.r_[0,np.bincount(l.ravel())[1:]]))(label(M,np.ones((3,3,3)))[0])
for s_,sd,sg in(('s','l',-1),('d','r',1)):
    m=CUR[('Ventriculus lateralis',sd)];P=ap(Ti,np.asarray(m['v'],float));o,n=cutie(P.min(0)-4,P.max(0)+4,h);V=umple(P,m['f'],o,n,h);g=scan(o,n,h);g1=gf(g,.35/h);x,y,z=[(o[c]+h*np.arange(n[c])).reshape([-1 if c==2-a else 1 for a in range(3)]) for c in range(3)]
    dv=E(~V,h);di=E(V,h);T_=g1>=PR
    m=PX[('Plexus choroideus ventriculi lateralis',sd)];px=umple(ap(Ti,np.asarray(m['v'],float)),m['f'],o,n,h);px=E(~px,h)<=.35 # plexul coroid sta in ventricul
    S2=E(T_,h)>.85;S2=E(~S2,h)<=.9;S_=E(T_,h)>.5;S_=np.where(y<-32,S2,E(~S_,h)<=.55);S_&=T_&~px # tesut plin, fara plex
    af=S_&(dv>.4);l,_=label(S_&(di<2.6));u=np.unique(l[af]);te=np.isin(l,u[u>0])&V # tesutul legat de peretele din afara
    zona=((z>-3)|(y<-38))&(z>-14)&(y>(-60 if s_=='d' else -66));te&=zona
    # stratul scos este neted: ce ramane trebuie sa fie lumen, plex sau o crapatura
    N=V&~te;L_=(g1<PR);ad=L_&(dv>0)&(dv<=3.5)&(np.abs(x)>1.5)&zona;far=L_&(dv>3.5);l,c=label(ad);b=np.zeros(c+1,bool);d=E(~far,h)<=h*1.5;b[np.unique(l[ad&d])]=True;b[np.unique(l[ad&(E(~N,h)<=h*1.5)])]|=False
    at=np.zeros(c+1,bool);at[np.unique(l[ad&(E(~(N&L_),h)<=h*1.5)])]=True;ok=at&~b;ok[0]=False;AD=ok[l]|(ad&(dv<=.3));s=np.bincount(l.ravel());print(s_,'lichid adaugat: bucati',[(round(s[k]*h**3,1),[round(float(q),1) for q in (np.array([a.mean() for a in np.nonzero(l==k)])[::-1]*h+o)]) for k in np.argsort(-s*ok)[:8] if ok[k]])
    N|=AD;N=mare(binary_fill_holes(E(E(~N,h)<=.45,h)>.45)&~(te&(di<1.2)&(g1>105)))
    N|=inch(N|px&V,1.4)&V&(E(~te|px,h)<=.5) # buclele plexului
    # sub marginea libera a fornixului lichidul tine de fisura coroidiana
    zf=(z>9)&(y<-4)&(y>-37)&(np.abs(x)<17);ts=np.zeros(N.shape[1:],bool);sus=ts.copy();gr=np.zeros(N.shape[1:],np.int16)
    for i in range(len(N)-1,-1,-1):
        t=te[i]&~N[i];gr=np.where(t&sus,gr+1,gr);ts|=gr>=3;f=N[i]&ts&np.broadcast_to(zf,N.shape)[i]&~px[i];N[i]&=~f;sus|=N[i]
    # peretele dinspre septul pelucid: septul are sub 1 mm, iar forma veche trecea pe alocuri prin el; aici ventriculul este chiar lichidul legat de restul cavitatii din partea lui
    zs=(np.abs(x)<2.4)&(y>2.5)&(y<25)&(z>-1)&(z<19);l,_=label(L_&(np.abs(x)<6)&(y>2.5)&(y<25)&(z>-1)&(z<19));u=np.unique(l[N&(sg*x>2.4)&(l>0)]);v0=N&zs;N=np.where(zs&((sg*x>-1.2)),np.isin(l,u)|(N&px&(sg*x>.3)),N&~zs);print(s_,'langa sept: scos',round((v0&~N).sum()*h**3,1),'adaugat',round((N&zs&~v0).sum()*h**3,1))
    N=mare(gf(N.astype(np.float32),1.2)>.45)
    print(s_,'mm3 inainte',round(V.sum()*h**3),'scos',round((V&~N).sum()*h**3),'adaugat',round((N&~V).sum()*h**3),'acum',round(N.sum()*h**3))
    q=plasa(N,o,h,.7,46000);q['fid']='S';R[('Ventriculus lateralis',sd)]=q;print('  plasa',len(q['v']),round(q['vol']));MA[s_]=np.packbits(N);MA['o'+s_]=o;MA['n'+s_]=np.array(N.shape);np.save(f'/tmp/f/vl_{s_}.npy',N)
pickle.dump(R,open(W+'out/rep_zzzzzz_z_ventri.pkl','wb'));np.savez_compressed(W+'out/ventri_lumen.npz',**MA)
