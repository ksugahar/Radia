"""Independent check of the order-selectable map: 3-D Lorentz tracking in Cartesian coordinates.
Synthetic field of point charges (exactly curl- and divergence-free), varying along s, off the midplane.
case bend: charges mirrored in y, curved planar orbit. case axis: charges with C2 symmetry about a
straight axis: Bs, normal and skew harmonics."""
import sys, json
import numpy as np
from radia.beam import LieMap
case,steps=sys.argv[1],int(sys.argv[2]); rng=np.random.default_rng(5)
L=.6; p0=1.0   # global: X,Y(up),Z(forward)
if case=="bend":
    q=[];C=[]
    for z in np.linspace(-.05,.65,5):
        for x,w in ((-.2,1.),(.0,1.3),(.22,.8)):
            for s in (1,-1): C.append([x+.02*rng.standard_normal(),s*.16,z]); C[-1][0]=C[-1][0] if s==1 else C[-2][0]; q.append(-s*w*.006)
else:
    q=[];C=[]
    for z in np.linspace(.05,.55,4):
        for _ in range(2):
            a=rng.uniform(0,2*np.pi); w=.012*rng.uniform(-1,1); r=rng.uniform(.16,.22)
            for s in (1,-1): C.append([s*r*np.cos(a),s*r*np.sin(a),z]); q.append(w)
C=np.array(C);q=np.array(q)
def B(P):
    d=P[...,None,:]-C; return ((q/ (d*d).sum(-1)**1.5)[...,None]*d).sum(-2)
# design orbit: r,t with dt/ds = t x B / p0
def f(P,T): return T, np.cross(T,B(P))/p0
def step(P,T,h):
    a,A=f(P,T);b,D=f(P+h/2*a,T+h/2*A);c,E=f(P+h/2*b,T+h/2*D);e,G=f(P+h*c,T+h*E)
    return P+h/6*(a+2*b+2*c+e),T+h/6*(A+2*D+2*E+G)
sub=max(1,int(np.ceil(1200/steps))); P=np.zeros(3);T=np.array([0,0,1.]); O=[(P,T)]
for k in range(2*steps):
    for _ in range(sub): P,T=step(P,T,L/(2*steps*sub))
    O.append((P,T))
up=np.array([0,1.,0]); K=8
def mul(a,b):
    r=np.zeros((K,K))
    for i,j in zip(*np.nonzero(a)): r[i:,j:]+=a[i,j]*b[:K-i,:K-j]
    r[np.add.outer(range(K),range(K))>=K]=0; return r
def powser(a,e):
    c=a[0,0]; u=a/c; u[0,0]=0; r=np.zeros((K,K)); r[0,0]=1; t=r.copy(); w=1.
    for k in range(1,K): t=mul(t,u); w*=(e-k+1)/k; r+=w*t
    return r*c**e
def taylor(P,T):
    X=np.cross(up,T); out=np.zeros((3,K,K))
    for ck,qk in zip(C,q):
        d=P-ck; lin=[]
        for ax,(ex,ey) in ((X,(1,0)),(up,(0,1)),(T,(0,0))):
            m=np.zeros((K,K)); m[0,0]=d@ax
            m[1,0]+=ex; m[0,1]+=ey; lin.append(m)
        r=powser(sum(mul(m,m) for m in lin),-1.5)
        for i in range(3): out[i]+=qk*mul(lin[i],r)
    return out
def Ay(P,T,x,y):  # potential of the gauge A_x=0, full field
    g,w=np.polynomial.legendre.leggauss(24); X=np.cross(up,T); xs=x*(g+1)/2
    return (B(P+xs[:,None]*X+y*up)@T)@w*x/2
def track(z):
    x,px,y,py,_,d=z; P,T=O[0]; X=np.cross(up,T); m=1+d
    ky=py-Ay(P,T,x,y)/p0; u=(px*X+ky*up+np.sqrt(m*m-px*px-ky*ky)*T)/m; r=P+x*X+y*up
    Pe,Te=O[-1]; s=0; h=L/3000
    def g(r,u): return u,np.cross(u,B(r))/(p0*m)
    def st(r,u,h):
        a,A=g(r,u);b,D=g(r+h/2*a,u+h/2*A);c,E=g(r+h/2*b,u+h/2*D);e,G=g(r+h*c,u+h*E)
        return r+h/6*(a+2*b+2*c+e),u+h/6*(A+2*D+2*E+G)
    while (Pe-r)@Te>1.5*h: r,u=st(r,u,h); s+=h
    for _ in range(8): k=((Pe-r)@Te)/(u@Te); r,u=st(r,u,k); s+=k
    X=np.cross(up,Te); w=r-Pe; x,y=w@X,w@up; return np.array([x,m*(u@X),y,m*(u@up)+Ay(Pe,Te,x,y)/p0,s-L,d])
base=np.array([.05,.03,.04,-.02,0,.03]); amp=[1,.5,.25]; S=[a*base for a in amp]
F=np.array([taylor(P,T) for P,T in O]); hs=F[:,1,0,0]/p0
t0=taylor(*O[steps]); X=np.cross(up,O[steps][1]); pt=.01*X-.013*up+O[steps][0]; bb=B(pt)
print("Taylor check",[float(abs(sum(t0[i,a,b]*.01**a*(-.013)**b for a in range(8) for b in range(8))-bb@v)) for i,v in enumerate((X,up,O[steps][1]))])
print("curvature min max",min(hs),max(hs),"orbit off-field max",max(float(np.hypot(*(B(P)@np.array([np.cross(up,T),up]).T*[1,0]))) for P,T in O))
ref=[track(s) for s in S]; z0=track(np.zeros(6)); print("zero orbit defect",np.abs(z0).max())
E={}
for o in (2,4,6):
    m=LieMap(F[:,:,:o+1,:o+1],L,p0,order=o)
    E[o]={n:[float(np.abs((a-b)[:5]).max()) for a,b in zip(f(np.array(S)),ref)]
          for n,f in (("poly",m.Evaluate),("track",lambda z,m=m:m.Track(z,midpoint_steps=16)))}
for o,e in E.items():
    for n in e: print("order",o,n,["%.2e"%x for x in e[n]],"slopes",np.log2(np.array(e[n][:-1])/e[n][1:]).round(2))
json.dump(E,open(f"verify3d-{case}{steps}.json","w"),indent=1)

for order, methods in E.items():
    for name, errors in methods.items():
        if len(errors) != len(S):
            raise RuntimeError(f"Order {order} {name} returned {len(errors)} states")
        slope = np.log2(errors[-2] / errors[-1])
        if abs(slope - (order + 1)) > 0.5:
            raise RuntimeError(f"Order {order} {name} convergence slope {slope:.3f}")
if set(E) != {2, 4, 6}:
    raise RuntimeError(f"Unexpected map orders: {sorted(E)}")
