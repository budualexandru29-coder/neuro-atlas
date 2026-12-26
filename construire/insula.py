# Insula, girusul temporal transvers (Heschl) si peretele ventriculului: ariile scoartei din jurul santului lateral, refacute dupa santurile citite pe scanarea la 0,2 mm.
# Santurile sunt drumuri pe suprafata pial, trase pe fundul santului printre punctele citite pe felii coronale (|x|, y, z). ex/vechi/lab_<h>.npz -> ex/lab_<h>.npz, ex/perete_<h>.npy
import sys,pickle;import numpy as np,scipy.sparse as sp
from scipy.sparse.csgraph import dijkstra,connected_components
from scipy.spatial import cKDTree
X='/home/user/w/ex/';W='/home/user/w/'
Q=dict(
L=dict(FS=[(26.5,24,11.5),(29.7,18,11),(32.8,12,10.4),(33.7,6,10.6),(35.3,0,15.4),(38,-6,16),(34.6,-12,18),(40,-18,21),(35,-24,20),(31.5,-28,17)],
 FI=[(31.5,-28,17),(38,-24,2.5),(41,-18,-4.5),(42.7,-12,-10.6),(42.5,-6,-15.5),(41,0,-22.5),(33.5,6,-15.5)],FA=[(33.5,6,-15.5),(25,12,-20),(28.5,18,-17),(30,24,-8),(26.5,24,11.5)],
 CS=[(39,-14,13),(38.5,-12,9),(38,-6,0),(37.5,0,-6),(38,6,-13.5)],TTS=[(61,-13,3),(47,-18,-1.5),(45.5,-24,-1.5),(42.5,-28,5.5),(31.5,-28,17)],FTS=[(61,-9,3),(55,-7.5,4),(50,-9,4),(46,-11.5,1),(42.7,-12,-10.6)],LAT=[(61,-9,3),(61,-13,3)],sH=[(50,-15,7),(54,-12,5),(44,-20,11),(40,-24,13.5),(47,-18,10),(57,-12,4.5)],sI=[(43,12,-5),(45,6,-6),(45.5,0,3),(43,-6,-4),(44,-12,3),(38,24,0),(42,18,-4),(38,-18,8),(35,-24,14)],sL=[(43,-6,-4),(43,-12,2),(40,-18,9),(43,0,-11)],sS=[(45.5,0,3),(43,12,-5),(38,24,0),(42,18,-4),(41,-6,6)]),
R=dict(FS=[(32,24,10.5),(31.7,18,10.6),(33.6,12,11.7),(35,6,11.5),(37.3,0,17),(37.5,-6,14.5),(37.5,-12,21),(36,-18,20.5),(33,-24,19.5)],
 FI=[(33,-24,19.5),(36,-24,9),(40,-18,-4),(40.5,-12,-8.5),(41.5,-6,-12.5),(40.5,0,-17),(39,6,-21.5),(33,9,-19)],FA=[(33,9,-19),(24,12,-21),(25,18,-16),(28,24,-5.5),(32,24,10.5)],
 CS=[(37.5,-6,14.5),(40,-4,6),(38,0,-3.5),(38.5,6,-12.5),(35,9,-17)],TTS=[(64,-4,6),(62,-6,1.5),(54,-12,.5),(48,-18,6.5),(45.5,-24,10),(33,-24,19.5)],FTS=[(63,2,3),(56.5,0,-4),(51,-6,-2.5),(49,-12,-.5),(40.5,-12,-8.5)],LAT=[(63,2,3),(64,-4,6)],sH=[(52,-6,6),(50,-2,3),(46,-12,9.5),(43,-18,12),(56,-3,4),(40,-24,14)],sI=[(44,12,-6),(45,8,-6),(45,0,3),(44,-6,-2),(43,-12,3),(42,18,-4),(37,24,-3),(40,8,0),(35,-18,8)],sL=[(44,-6,1),(43,-12,3),(43,0,-7),(35,-18,8)],sS=[(45,1,4),(44,12,-6),(42,18,-4),(37,24,-3),(40,8,0)]))
def adj(n,f): e=np.r_[f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]];e=np.unique(np.sort(e,1),axis=0);return e
def fa(h):
    P=np.load(X+f'pial_{h}.npz');v=P['v'].astype(float);f=P['f'].astype(np.int64);n=P['n'].astype(float);z=np.load(X+f'vechi/lab_{h}.npz',allow_pickle=True);lab=z['lab'].copy();nm=[str(a) for a in z['names']];ix={a:i for i,a in enumerate(nm)};sg=-1 if h=='L' else 1;q=Q[h];N=len(v)
    e=adj(N,f);d=v[e[:,1]]-v[e[:,0]];L=np.maximum(np.linalg.norm(d,axis=1),1e-3);k=((n[e[:,1]]-n[e[:,0]])*d).sum(1)/L**2;A=sp.csr_matrix((np.ones(2*len(e)),(np.r_[e[:,0],e[:,1]],np.r_[e[:,1],e[:,0]])),(N,N));dg=np.asarray(A.sum(1)).ravel()
    c=np.bincount(e.ravel(),np.repeat(k,2),N)/np.maximum(dg,1)
    for _ in range(4): c=.4*c+.6*(A@c)/dg
    cm=(c[e[:,0]]+c[e[:,1]])/2;w=L*np.exp(np.clip(9*cm,-2.2,2.2));G=sp.csr_matrix((np.r_[w,w],(np.r_[e[:,0],e[:,1]],np.r_[e[:,1],e[:,0]])),(N,N));GL=sp.csr_matrix((np.r_[L,L],(np.r_[e[:,0],e[:,1]],np.r_[e[:,1],e[:,0]])),(N,N));t=cKDTree(v)
    def pr(p): p=np.array([p[0]*sg,p[1],p[2]]);j=t.query_ball_point(p,2.6) or [t.query(p)[1]];j=np.array(j);return int(j[(np.linalg.norm(v[j]-p,axis=1)*.6+c[j]*9).argmin()]) # cel mai adanc punct de langa cel citit
    M={}
    def pt(p):
        if p not in M: M[p]=pr(p)
        return M[p]
    def drum(L_,G=G):
        o=[]
        for a,b in zip(L_[:-1],L_[1:]):
            D,Pq=dijkstra(G,indices=pt(a),return_predecessors=True,limit=400);x=pt(b);r=[x]
            while Pq[r[-1]]>=0: r.append(Pq[r[-1]])
            assert r[-1]==pt(a),(h,a,b,D[x]);o+=r[::-1]
        return np.unique(o)
    C={k_:drum(q[k_],GL if k_=='LAT' else G) for k_ in('FS','FI','FA','CS','TTS','FTS','LAT')}
    from scipy.sparse.csgraph import maximum_flow
    aa=v[:,0]*sg;zona=(aa>18)&(aa<74)&(v[:,1]>-44)&(v[:,1]<38)&(v[:,2]>-32)&(v[:,2]<36)
    def sem(P_,dr): return np.unique(np.concatenate([[a for a in t.query_ball_point([p[0]*sg,p[1],p[2]],2.5) if (n[a]*[sg,1,1]*dr).sum()>.45] for p in P_]).astype(int))
    def umplut(bar,inn,out,lim=zona): # taietura minima: suprafata are punti mici intre malurile lipite, pe acolo nu trebuie sa treaca
        m=lim.copy();m[bar]=False;i=np.flatnonzero(m);p=np.full(N,-1);p[i]=np.arange(len(i));k_=m[e[:,0]]&m[e[:,1]];a_,b_=p[e[k_,0]],p[e[k_,1]];S_,T_=len(i),len(i)+1;inn=p[inn];inn=inn[inn>=0];out=p[np.flatnonzero(out&m)];o=np.r_[np.full(len(a_),4),np.full(len(b_),4)]
        F=sp.csr_matrix((np.r_[o,np.full(len(inn),4000),np.full(len(out),4000)].astype(np.int32),(np.r_[a_,b_,np.full(len(inn),S_),out],np.r_[b_,a_,inn,np.full(len(out),T_)])),(len(i)+2,)*2);r=maximum_flow(F,S_,T_);rez=F-r.flow;rez.data=np.where(rez.data>0,1,0);rez.eliminate_zeros();from scipy.sparse.csgraph import breadth_first_order as bf;x=bf(rez,S_,return_predecessors=False);x=x[x<len(i)];R=np.zeros(N,bool);R[i[x]]=True;print('  taietura',r.flow_value,'varfuri',len(x));return R
    gd=lambda s,lim: dijkstra(GL,indices=s,min_only=True,limit=lim)
    bz=np.concatenate([C['FS'],C['FI'],C['FA']]);nl=lambda *a: np.isin(lab,[ix[b] for b in a])
    ext=nl('Medial_wall','G_orbital','G_temp_sup-Plan_polar','S_temporal_sup')|(aa>49)|nl('G_temp_sup-Lateral')|nl('G_front_inf-Opercular','G_front_inf-Triangul','G_front_inf-Orbital')
    I=umplut(bz,sem(q['sI'],(1,0,0)),ext);H=umplut(np.concatenate([C['TTS'],C['FTS'],C['LAT'],C['FI'],C['FS']]),sem(q['sH'],(0,0,1)),I|nl('G_front_inf-Opercular','S_circular_insula_sup')|(nl('G_temp_sup-Plan_polar','G_temp_sup-Plan_tempo','G_temp_sup-Lateral')&(n[:,2]>0)&(aa>(57 if h=='L' else 60)))|(nl('G_and_S_subcentral')&(aa>50))|(nl('G_temp_sup-Plan_polar'))|nl('Medial_wall')|(nl('S_temporal_sup')&(v[:,2]<-8)));B=umplut(np.concatenate([bz,C['CS']]),sem(q['sL'],(1,0,0)),np.isin(np.arange(N),sem(q['sS'],(1,0,0))),I)
    ar=np.zeros(N);x_=np.linalg.norm(np.cross(v[f[:,1]]-v[f[:,0]],v[f[:,2]]-v[f[:,0]]),axis=1)/6;ar=np.bincount(f.ravel(),np.repeat(x_,3),N)
    print(h,'insula mm2',round(ar[I].sum()),'partea lunga',round(ar[B].sum()),'Heschl',round(ar[H].sum()),'centru',(v[H]*ar[H,None]).sum(0)/ar[H].sum())
    np.savez(f'/tmp/dr_{h}.npz',**C,I=I,H=H,B=B)
    if ar[I].sum()>4000 or ar[H].sum()>2500 or ar[B].sum()>2000: print('SCURGERE');return
    dS,dI,dA=[np.minimum(gd(C[a],30.),30.) for a in('FS','FI','FA')];dC=np.minimum(gd(C['CS'],10.),10.);dT=np.minimum(gd(C['TTS'],20.),20.);dl=np.stack([dS,dI,dA]);nr=np.array([ix['S_circular_insula_sup'],ix['S_circular_insula_inf'],ix['S_circular_insula_ant']])
    circ=dl.min(0);kc=nr[dl.argmin(0)];kc=np.where((kc==nr[2])&(v[:,2]>6),nr[0],kc);ins=np.array([ix[a] for a in('S_circular_insula_sup','S_circular_insula_inf','S_circular_insula_ant','G_insular_short','G_Ins_lg_and_S_cent_ins')]);MW=ix['Medial_wall'];l=lab.copy()
    # 1. ce poarta azi un nume de insula in afara ei, si vechiul Heschl, se elibereaza si trece la vecini (operculele, planul polar), mai putin fundul santului
    lib=np.isin(l,ins)|np.isin(l,[ix['G_temp_sup-G_T_transv'],ix['S_temporal_transverse']]);tl=(v[:,0]*sg>30)
    l[I]=np.where(B[I]|(dC[I]<1.6),ix['G_Ins_lg_and_S_cent_ins'],ix['G_insular_short']);l[H]=ix['G_temp_sup-G_T_transv']
    lib&=~I&~H;T=(dT<4.5)&~H&~I&tl&(v[:,1]>(-30 if h=='L' else -27.5))&(v[:,2]<np.where(v[:,1]<-20,17.,13.5))&(n[:,2]>-.5);H&=v[:,1]>-31.5;l[(l==ix['G_temp_sup-G_T_transv'])&~H]=ix['Lat_Fis-post'];l[T&(lib|np.isin(lab,[ix['Lat_Fis-post'],ix['G_temp_sup-Plan_tempo'],ix['S_temporal_sup']])&(dT<3.))]=ix['S_temporal_transverse'];l[H&(dT<2.2)]=ix['S_temporal_transverse'];lib&=l==lab
    # partea temporala din fata girusului Heschl = planul polar; partea de sus = operculele
    jos=np.minimum(gd(np.flatnonzero(np.isin(lab,[ix['G_temp_sup-Lateral'],ix['G_temp_sup-Plan_polar'],ix['G_temp_sup-Plan_tempo']])),60.),60.)
    sus_l=[ix[a] for a in('G_front_inf-Opercular','G_front_inf-Triangul','G_front_inf-Orbital','G_and_S_subcentral','G_orbital','G_pariet_inf-Supramar','Lat_Fis-ant-Horizont','Lat_Fis-ant-Vertical') if a in ix];m=np.ones(N,bool);m[bz]=False;m[C['TTS']]=False;Z=GL.multiply(sp.diags(m.astype(float))@GL).tocsr() if 0 else GL
    # distanta pe suprafata fara a trece peste fundul santului circular
    i=np.flatnonzero(m);Gm=GL[i][:,i];pz=np.full(N,-1);pz[i]=np.arange(len(i));cand=sus_l+[ix['G_temp_sup-Plan_polar'],ix['Lat_Fis-post'],ix['G_temp_sup-Lateral'],ix['G_temp_sup-Plan_tempo']];ti=np.flatnonzero(np.isin(lab,cand)&m&~lib&~I&~H)
    _,_,so=dijkstra(Gm,indices=pz[ti],min_only=True,return_predecessors=True,limit=60.);so=np.asarray(so);u=np.flatnonzero(lib&m);sx=so[pz[u]];ok=sx>=0;nou=np.where(ok,lab[i[np.maximum(sx,0)]],MW);dmw=np.minimum(gd(np.flatnonzero(lab==MW),12.),12.)
    fr=(v[u,1]>(-6 if h=='L' else 4))|(nou==ix['G_temp_sup-Lateral']);lt=np.isin(nou,[ix['G_temp_sup-Lateral'],ix['G_temp_sup-Plan_tempo']]);nou=np.where(lt&(v[u,1]>-12),ix['G_temp_sup-Plan_polar'],nou);l[u]=nou;r=np.flatnonzero(lib&~m);l[r]=kc[r]
    # 2. santul circular: fundul, pana la 2 mm spre insula si 3,5 mm spre opercule
    cz=((circ<2.)&I)|((circ<3.5)&~I&~H&(lib|np.isin(lab,cand+[ix['G_and_S_subcentral']])))|((circ<2.5)&H);cz[bz]=True;cz&=~((lab==MW)&(circ>1.));l[cz]=kc[cz]
    # 3. peretele ventriculului lateral nu este scoarta
    TV=pickle.load(open(W+'out/tras_nc.pkl','rb'));vv=TV['ventriculus-lateralis-'+('s' if h=='L' else 'd')]['v'];dv,jv=cKDTree(vv).query(v,distance_upper_bound=8.);jv=np.minimum(jv,len(vv)-1);fata=((vv[jv]-v)*n).sum(1)/np.maximum(dv,.01);pe=(dv<1.7)|(dv<3.6)&(fata>.55);
    for _ in range(3): s=(A@pe.astype(float))/dg;pe=np.where(s>.5,True,np.where(s<.25,False,pe))
    pe&=~np.isin(l,ins)&~H;j=np.flatnonzero(~pe&(l!=MW));_,cc=connected_components(A[j][:,j],directed=False);sz=np.bincount(cc);mic=np.zeros(N,bool);mic[j]=(sz[cc]<sz.max())&(sz[cc]<400);mic&=np.minimum(dv,8.)<7.9;print('perete',round(ar[pe&(lab!=MW)].sum()),'mm2; rupte langa el',round(ar[mic].sum()),{nm[a]:round(ar[pe&(lab==a)].sum()) for a in np.unique(lab[pe]) if a!=MW});pe|=mic;l[pe]=MW
    for r in range(4): # insule mici
        ee=A.tocoo();k_=l[ee.row]==l[ee.col];_,cc=connected_components(sp.csr_matrix((np.ones(k_.sum()),(ee.row[k_],ee.col[k_])),A.shape),directed=False);sz=np.bincount(cc);mx=np.zeros(len(nm));np.maximum.at(mx,l,sz[cc]);bad=(sz[cc]<np.maximum(30,.08*mx[l]))&(l!=lab)
        if not bad.any(): break
        for x in np.unique(cc[bad]): s=np.flatnonzero(cc==x);y=A[s].indices;y=y[cc[y]!=x];l[s]=np.bincount(l[y]).argmax() if len(y) else l[s]
    print('schimbate',round(ar[l!=lab].sum()),'mm2',{nm[a]:(round(ar[lab==a].sum()),round(ar[l==a].sum())) for a in np.unique(np.r_[lab[l!=lab],l[l!=lab]]) if abs(ar[lab==a].sum()-ar[l==a].sum())>25});np.save(X+f'perete_{h}.npy',pe);np.savez(X+f'lab_{h}.npz',lab=l,lab0=z['lab0'],v=z['v'],names=z['names'])
if __name__=='__main__': [fa(h) for h in (sys.argv[1:] or 'LR')]
