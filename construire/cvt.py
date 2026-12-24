import sys;sys.path.insert(0,'/home/user/w/scripts')
import sys
import fbx,pickle
n=sys.argv[1]; s=fbx.scene(f'/home/user/LluisV/z-anatomy/Resources/Models/FBX/{n}.fbx')
pickle.dump(s,open(f'/home/user/w/out/{n}.pkl','wb'))
m=[r for r in s if r['v'] is not None and len(r['v'])]; print(n,len(s),len(m),sum(len(r['f']) for r in m),min(r['v'].min(0).tolist() for r in m),max(r['v'].max(0).tolist() for r in m))
