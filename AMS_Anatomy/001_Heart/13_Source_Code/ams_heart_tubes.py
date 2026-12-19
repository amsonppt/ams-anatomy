import numpy as np, pickle, sys
def tube_mesh(P, r, nseg=16):
    P=np.asarray(P,float); n=len(P)
    T=np.gradient(P,axis=0); T/=np.linalg.norm(T,axis=1,keepdims=True)
    a=np.array([0,0,1.0]) if abs(T[0,2])<0.9 else np.array([1.0,0,0])
    N=np.cross(T[0],a); N/=np.linalg.norm(N); Ns=[N]
    for i in range(1,n):  # parallel transport
        N=N-N.dot(T[i])*T[i]; N/=np.linalg.norm(N); Ns.append(N)
    Ns=np.array(Ns); B=np.cross(T,Ns)
    ang=np.linspace(0,2*np.pi,nseg,endpoint=False)
    V=(P[:,None,:]+r[:,None,None]*(np.cos(ang)[None,:,None]*Ns[:,None,:]+np.sin(ang)[None,:,None]*B[:,None,:])).reshape(-1,3)
    F=[]
    for i in range(n-1):
        for j in range(nseg):
            a0=i*nseg+j; a1=i*nseg+(j+1)%nseg
            F.append((a0,a1,a1+nseg,a0+nseg))
    c0=len(V); c1=c0+1
    V=np.vstack([V,P[0]-T[0]*r[0]*0.3,P[-1]+T[-1]*r[-1]*0.3])
    for j in range(nseg):
        F.append((c0,(j+1)%nseg,j,j)); k=(n-1)*nseg
        F.append((c1,k+j,k+(j+1)%nseg,k+(j+1)%nseg))
    return V,F
if __name__=='__main__':
    d=pickle.load(open(sys.argv[1],'rb'))
    for kind in ('artery','vein'):
        Vs=[];Fs=[];o=0
        for k,v in d['paths'].items():
            if v['kind']!=kind: continue
            V,F=tube_mesh(v['pts'],v['r'])
            Vs.append(V); Fs+= [tuple(x+o for x in f[:3]) + ((f[3]+o,) if f[3]!=f[2] else ()) for f in F]; o+=len(V)
        V=np.vstack(Vs)
        tri=[]
        for f in Fs:
            tri.append(f[:3]);
            if len(f)==4: tri.append((f[0],f[2],f[3]))
        np.savez(sys.argv[2]+'_'+kind+'.npz',v=V.astype(np.float32),f=np.array(tri,np.int32))
