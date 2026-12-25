# Relieful trunchiului: suprafata de baza (rep_b/rep_x) primeste reperele anatomice, asezate dupa masuratori pe scanarea ex vivo la 0,2 mm si dupa pozitia nucleilor din atlas -> ex/rel2.npz
# Pe scanare santurile sunt inchise de pia si de fixare (fisura mediana se vede ca un sept luminos), de aceea aici sunt redeschise pe traseul lor; proeminentele stau deasupra nucleilor sau fasciculelor care le produc.
import sys,time;import numpy as np
from scipy.ndimage import gaussian_filter as gf,map_coordinates as mc
from scipy.interpolate import PchipInterpolator
Z=np.load('/home/user/w/ex/rel_in.npz');sd=Z['sd'].astype(np.float32);o=Z['o'];H=.2;t0=time.time()
# groapa ramasa sub obex se umple (inchidere cu raza de 3 mm, doar pe linia mediana)
import edt as edt_
b_=tuple(slice(int(round((a-o[c])/H)),int(round((e-o[c])/H))) for c,a,e in((2,-68,-52),(1,-56,-38),(0,-8,8)));q=np.pad(sd[b_]>0,18,mode='edge');q=edt_.edt(~q)<=15;q=(edt_.edt(q)-15.5)[18:-18,18:-18,18:-18]*H
zq=np.arange(b_[0].start,b_[0].stop)*H+o[2];xq=np.arange(b_[2].start,b_[2].stop)*H+o[0];yq=np.arange(b_[1].start,b_[1].stop)*H+o[1];r1=lambda v,a,e:np.clip((v-a)/(e-a),0,1);wq=(r1(zq,-54.6,-56.2))[:,None,None]*r1(yq,-42,-44)[None,:,None]*r1(np.abs(xq),3.6,2.2)[None,None,:]
sd[b_]=np.maximum(sd[b_],sd[b_]*(1-wq)+np.maximum(q,sd[b_])*wq)
D=gf(np.clip(sd,-6,6),2.6);zz,yy,xx=[(np.arange(n)*H+o[c]).astype(np.float32) for n,c in zip(D.shape,(2,1,0))]
D=.5*(D+gf(np.clip(sd,-6,6),1.5))
DL=gf(np.clip(sd,-6,6),(12,7,7));wj=(np.clip((-59.5-zz)/4,0,1)**2*(3-2*np.clip((-59.5-zz)/4,0,1)))[:,None,None]*np.clip((-38-yy)/4,0,1)[None,:,None];D=D*(1-wj)+(DL+.25)*wj # fata posterioara a bulbului inchis: baza neteda, fara gropile ramase la capat
smin=lambda a,b,k:np.minimum(a,b)-np.maximum(k-np.abs(a-b),0)**2/(4*k)
smax=lambda a,b,k:-smin(-a,-b,k)
val=lambda F,p,**k:mc(F,((np.asarray(p)-o)/H).T[::-1],order=1,mode='nearest')
# capatul de jos: ultima sectiune buna, continuata pe directia bulbului
kz=np.arange(int((-66.5-o[2])/H),int((-59-o[2])/H));cy=np.array([yy[(D[k]>0).any(1)].mean() for k in kz]);b_,a_=np.polyfit(zz[kz],cy,1);k0=int((-65.5-o[2])/H)
dep=lambda F,s:np.stack([mc(F[k],np.meshgrid(np.arange(D.shape[1])+s*b_*(zz[k]-zz[k0])/H,np.arange(D.shape[2]),indexing='ij'),order=1,mode='nearest') for k in range(len(F))])
ku=int((-54-o[2])/H);Q_=dep(D[:ku],1);Q_[:k0]=Q_[k0];Q_=dep(gf(Q_,(11,0,0),mode='nearest'),-1);wk=np.clip((-59.5-zz[:ku])/4,0,1);wk=(wk*wk*(3-2*wk))[:,None,None];D[:ku]=D[:ku]*(1-wk)+Q_*wk
BASE=D.copy();G_=[gf(BASE,1.5,order=[int(a==c) for a in range(3)]) for c in(2,1,0)] # d/dx,d/dy,d/dz spre interior
def pro(p,n=25): # proiecteaza pe suprafata de baza; intoarce punct si normala spre exterior
    p=np.atleast_2d(np.asarray(p,float)).copy()
    for _ in range(n):
        g=np.stack([val(G,p) for G in G_],1);g/=np.maximum(np.linalg.norm(g,axis=1,keepdims=True),1e-6);p-=g*np.clip(val(BASE,p),-1,1)[:,None]*.7
    return p,-g
def curba(P,V,pas=.15): # P: puncte (x,y,z); V: coloane (raza, inaltime)
    P=np.atleast_2d(np.asarray(P,float));V=np.broadcast_to(np.atleast_2d(np.asarray(V,float)),(len(P),2))
    if len(P)==1: return P,V
    t=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))];u=np.linspace(0,t[-1],max(int(t[-1]/pas),3));return PchipInterpolator(t,P)(u),PchipInterpolator(t,V)(u)
def tub(C,R): # R-distanta fata de linia C, doar in jur
    lo=np.maximum(((C-R.max()*1.9-.6-o)/H).min(0).astype(int),0);hi=((C+R.max()*1.9+.6-o)/H).max(0).astype(int)+2;s=tuple(slice(a,b) for a,b in zip(lo[::-1],hi[::-1]));F=np.full(D[s].shape,-9.,np.float32);Zc,Yc,Xc=zz[s[0]],yy[s[1]],xx[s[2]]
    for c,r in zip(C,R):
        q=[slice(max(np.searchsorted(a,v-r*1.9-.5),0),np.searchsorted(a,v+r*1.9+.5)) for a,v in((Zc,c[2]),(Yc,c[1]),(Xc,c[0]))]
        d=r-np.sqrt((Zc[q[0]][:,None,None]-c[2])**2+(Yc[q[1]][None,:,None]-c[1])**2+(Xc[q[2]][None,None,:]-c[0])**2);F[tuple(q)]=np.maximum(F[tuple(q)],d)
    return s,F
URME={} # traseele proiectate, folosite la impartirea in regiuni si la controlul desenului
def forma(nume,P,V,k,semn,ambele=True):
    if semn<0: V=np.atleast_2d(np.asarray(V,float))*[1.7,1.] # buze largi, rotunjite
    for m in((1,-1) if ambele else (1,)):
        C,W=curba(np.atleast_2d(np.asarray(P,float))*[m,1,1],V);p,n=pro(C);r,h=W[:,0],W[:,1];URME[nume+('' if not ambele else 's' if m<0 else 'd')]=p
        s,F=tub(p-n*(r-h)[:,None] if semn>0 else p+n*(r-h)[:,None],r)
        D[s]=smax(D[s],F,k) if semn>0 else smin(D[s],-F,k)
relief=lambda n,P,V,k=.8,a=True:forma(n,P,V,k,1,a)
sant=lambda n,P,V,k=.8,a=True:forma(n,P,V,k,-1,a)
if __name__=='__main__':
    # --- proeminente
    relief('piramida',[(2.9,-30.5,-47.6),(3.3,-31,-51),(3.2,-32.5,-55),(2.7,-34,-59),(2.2,-35.5,-62)],[(2.7,.2),(2.9,1.),(2.8,1.05),(2.4,.6),(2,.0)],1.)
    relief('oliva',[(8.,-35.7,-47.2),(8.6,-36.9,-50),(8.8,-37.8,-53.5),(8.4,-38.4,-57),(7.7,-39,-60)],[(1.6,.1),(2.6,1.2),(2.9,1.6),(2.6,1.2),(1.6,.1)],.8)
    relief('restiform',[(11,-42.5,-47),(10,-44.5,-51),(8.6,-46,-55)],[(1.6,.1),(2.,.35),(1.6,0)])
    relief('cuneat',[(5,-47,-53.5),(4.4,-48.8,-56.3),(3.9,-49.5,-59.5),(3.5,-49.5,-65),(3.3,-48.5,-70)],[(1.3,0),(1.7,.6),(1.6,.5),(1.4,.3),(1.4,.3)])
    relief('gracil',[(1.5,-47.6,-55.3),(1.45,-49.6,-58.),(1.3,-50.2,-61),(1.2,-50,-65),(1.1,-49,-70)],[(.8,0),(1.3,.65),(1.2,.5),(1.05,.3),(1,.3)])
    relief('obex',[(0,-47.2,-55.6),(0,-48.6,-57.6),(0,-49.6,-60.5)],[(.9,.1),(1.6,1.),(1.4,.3)],.8,False)
    relief('trigeminal',[(7.3,-46,-57),(6.7,-46.5,-61),(6,-46,-69)],[(1.3,0),(1.7,.3),(1.5,.2)])
    relief('eminenta',[(1.5,-37,-24),(1.7,-40,-30),(1.9,-41.3,-36),(1.7,-42.5,-42),(1.4,-44,-46)],[(1.,0),(1.4,.3),(1.5,.3),(1.4,.25),(1,.05)],.5)
    relief('facial',[(2.0,-40.8,-35.2),(2.1,-41.2,-37.9),(2.1,-41.9,-40.6)],[(1.5,.1),(2.,1.15),(1.5,.1)],.8)
    relief('hipoglos',[(1.2,-44.3,-46.5),(1.1,-45,-49.5),(.8,-46.2,-53.5)],[(.8,0),(.95,.4),(.6,0)],.4)
    relief('vag',[(2.8,-45,-48.6),(2.1,-46,-51.5),(1.3,-47,-54.6)],[(.55,0),(.8,.3),(.55,0)],.4)
    relief('vestibular',[(6.2,-42.5,-35.5),(6,-43.8,-40),(5.4,-44.7,-45.5)],[(1.8,0),(2.4,.45),(1.6,0)],.7)
    relief('col_sup',[(5.1,-33.6,-5.4),(5.9,-33.2,-5.2)],[(3.6,1.),(3.4,1.)],1.)
    relief('col_inf',[(4.9,-37.6,-11.9),(5.6,-37.3,-11.8)],[(3.,1.25),(2.9,1.25)],.9)
    relief('brat_inf',[(8.2,-35,-11),(11,-32,-9),(14,-28.5,-6.5)],[(1.3,.3),(1.3,.6),(1.2,.2)],.6)
    relief('strie1',[(.5,-42.3,-42.2),(4,-44,-42),(8,-45.3,-42.6)],[(.4,.2),(.5,.38),(.45,.25)],.25)
    relief('strie2',[(.5,-42.8,-43.6),(4,-44.4,-43.4),(8.4,-45.4,-44.2)],[(.4,.2),(.5,.38),(.45,.25)],.25)
    relief('strie3',[(.5,-43.4,-44.9),(4,-44.7,-44.9),(8,-45.6,-45.6)],[(.4,.15),(.45,.3),(.4,.2)],.25)
    # --- santuri
    sant('preolivar',[(6.6,-33.4,-47.6),(6.5,-33.8,-50),(6.7,-34.4,-53),(6.6,-35.2,-56),(6.1,-36.4,-60),(5,-38,-66),(4.6,-38,-70)],[(.5,.5),(.5,.85),(.5,.9),(.5,.85),(.45,.55),(.4,.35),(.35,.35)])
    sant('postolivar',[(8.6,-38.6,-46.5),(9,-40.4,-50),(9.1,-41.4,-54),(8.6,-41.4,-58),(7.9,-41,-61)],[(.5,.5),(.55,.8),(.55,.75),(.5,.5),(.4,0)])
    sant('bazilar',[(0,-14.5,-22),(0,-13.5,-30),(0,-16,-38),(0,-21,-45)],[(1.6,.3),(1.9,.75),(1.9,.75),(1.3,.5)],.9,False)
    sant('median_fosa',[(0,-34.5,-20),(0,-38,-27),(0,-40.7,-36),(0,-43,-43),(0,-45,-49),(0,-46.6,-53.5)],[(.35,.3),(.4,.5),(.4,.55),(.4,.55),(.4,.55),(.35,.3)],.7,False)
    sant('limitans',[(2.8,-37,-23.5),(3.3,-40,-30),(4,-41.6,-36),(3.8,-43,-41),(3.2,-44.5,-46),(2.6,-45.6,-49.5),(1.5,-46.8,-54)],[(.35,.2),(.45,.4),(.55,.6),(.4,.35),(.5,.5),(.45,.45),(.3,.1)],.7)
    sant('median_post',[(0,-48.6,-56.3),(0,-49.6,-58.6),(0,-50,-61.5),(0,-50,-65),(0,-49,-70.5)],[(.35,-.8),(.4,-.1),(.4,.6),(.4,.7),(.4,.7)],.7,False)
    sant('intermediar',[(2.9,-49,-56.3),(2.7,-50,-60),(2.4,-50,-65),(2.2,-49,-70.5)],[(.3,.1),(.4,.5),(.35,.4),(.35,.4)],.7)
    sant('posterolateral',[(6.3,-47.5,-55.5),(5.6,-48.3,-60),(5,-48,-65),(4.6,-47,-70.5)],[(.35,.1),(.4,.5),(.4,.45),(.4,.45)],.7)
    sant('cruce_v',[(0,-31,-1.5),(0,-34,-7),(0,-37,-12.5),(0,-37.5,-15)],[(1.,.3),(1.1,.7),(1.,.7),(.7,.2)],.6,False)
    sant('cruce_o',[(0,-35.5,-8.6),(5,-36,-8.6),(9,-33.5,-7.7)],[(.8,.6),(.8,.7),(.7,.2)],.6)
    sant('mezencefal_lat',[(14.5,-24.5,-8),(13.6,-26,-12),(12.6,-27,-17),(12,-28.5,-21)],[(.5,.3),(.55,.6),(.55,.6),(.4,.2)],.4)
    # fisura mediana anterioara: o pana ingusta pana la rafeu, intrerupta la decusatie
    X,Y,Zg=xx[None,None,:],yy[None,:,None],zz[:,None,None];a=np.array([pro([[0,-28,z]])[0][0,1] if z>-47 else pro([[0,-34 if z>-60 else -36,z]])[0][0,1] for z in np.arange(-70.5,-45.9,.5)]);ys=np.interp(zz,np.arange(-70.5,-45.9,.5),a)[:,None,None]
    ad=np.interp(zz,[-71,-66,-63.5,-62.5,-59.5,-58.5,-56,-49,-47.7,-47.1],[2.2,2.2,1.6,.35,.35,1.6,2.4,2.4,1.9,0])[:,None,None];fund=ys-ad;w=.10+.22*np.clip((Y-fund)/np.maximum(ad,.3),0,1.6)**1.6;pana=np.minimum(w-np.abs(X),Y-fund);m=(zz<-47)[:,None,None]&(Y>ys-3.5)&(Y<ys+1.2)&(np.abs(X)<2.5);D=np.where(m,smin(D,-pana,.3),D)
    for i,z in enumerate((-59.6,-60.5,-61.4,-62.3)): # fasciculele care se incruciseaza
        e=1 if i%2 else -1;relief(f'decusatie{i}',[(-1.7*e,-36,z+.8),(0,-36,z),(1.5*e,-36.3,z-.8)],[(.4,.02),(.45,.22),(.4,.02)],.2,False)
    # --- fibrele de la suprafata: benzi fine in directia fasciculelor (transversal pe punte, longitudinal pe piramide, picioare si cordoane)
    r=np.random.default_rng(3);zg=lambda s,a:(lambda q:q/q.std()*a)(gf(r.standard_normal(D.shape).astype(np.float32),s));e1=zg((9,14,14),1.);e2=zg((14,9,5),1.);band=np.abs(D)<1.6
    s1=lambda t:np.clip(t,0,1)**2*(3-2*np.clip(t,0,1))
    ant=s1((Y+36)/6)*s1((-20.5-Zg)/3)*s1((Zg+46.5)/2.5);hz=1-.42*np.clip(np.abs(X)/19,0,1)**2;ph=(Zg+36+.012*X*X)/hz;D+=np.where(band,.032*ant*np.clip(.55+.5*e1,0,1.4)*np.sin(2*np.pi*(ph/1.15+.9*e1)),0)
    lon=s1((-46.8-Zg)/1.5)*s1((Y+36.5)/2);D+=np.where(band,.03*lon*np.clip(.5+.5*e2,0,1.3)*np.sin(2*np.pi*(X/.95+.6*e2)),0)
    pic=s1((Zg+21.5)/2)*s1((Y+27)/4);D+=np.where(band,.035*pic*np.clip(.5+.5*e2,0,1.3)*np.sin(2*np.pi*((X*.8+np.sign(X)*(Y+18)*.5)/1.2+.6*e2)),0)
    dors=s1((-56.5-Zg)/2)*s1((-45-Y)/2);D+=np.where(band,.025*dors*np.clip(.5+.5*e2,0,1.3)*np.sin(2*np.pi*(X/.8+.3*e2)),0)
    D=gf(D,.9);D=np.minimum(D,(zz+70.2)[:,None,None])
    np.savez('/home/user/w/ex/rel2.npz',D=D.astype(np.float16),o=o,**{'u_'+k:v for k,v in URME.items()});print('gata',round(time.time()-t0))
    sys.path.insert(0,'/tmp');from rnd2 import fata;from PIL import Image
    f=np.clip(.5+D/.8,0,1);I=[fata(f,a,s,l) for a,s,l in((1,1,(-.4,.3,.8)),(1,-1,(-.4,.3,.8)),(2,1,(.4,.3,.8)))];O_=Image.new('L',(sum(i.width for i in I),I[0].height));x=0
    for i in I: O_.paste(i,(x,0));x+=i.width
    O_.resize((O_.width*3,O_.height*3),3).save('/tmp/z.png')
