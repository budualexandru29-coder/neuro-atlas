# Lamele dintre malurile santurilor inchise, in harta substantei albe: folosit de masa_retus.py si etichete_fin.py. R si K vin din pliuri.py.
import numpy as np
from scipy.ndimage import distance_transform_edt as edt,label,find_objects,binary_dilation as dil
def lama(cand,W='/home/user/w/'):
    """cand: voxeli cu nume de substanta alba pe care masca scanarii nu ii are drept substanta alba. O lama este subtire; petecele groase raman substanta alba daca sunt mai inchise decat
    panglica de scoarta din jur (miezul alb al varfului unui gir, stratul de sub cornul temporal)."""
    z=np.load(W+'out/pliuri_rk.npz');R,K=z['R'],z['K'];miez=edt(cand,sampling=.5)>=1.1;gros=cand&(edt(~miez,sampling=.5)<=1.1);l,n=label(gros);r=cand.copy();s=0
    for k,o in enumerate(find_objects(l),1):
        q=l[o]==k
        if np.median(R[o][q])<.72*50 and np.median(K[o][q])<2: r[o]&=~q;s+=q.sum()
    b=r&(R<27)&(K>-20)&(K<6);l,n=label(b);H=z['H'];c=np.bincount(l.ravel()) # stratul alb subtire dintre scoarta si cornul temporal sau hipocamp
    for k,o in enumerate(find_objects(l),1):
        if c[k]<40: continue
        o=tuple(slice(max(a.start-1,0),a.stop+1) for a in o);q=l[o]==k
        if (q&H[o]).any(): q=dil(q)&cand[o]&(R[o]<32);r[o]&=~q;s+=q.sum()
    print('substanta alba pastrata',s/8,'mm3');return r
