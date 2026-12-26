"""Independent check of the order-selectable map: 3-D Lorentz tracking in Cartesian coordinates.
Synthetic field of point charges (exactly curl- and divergence-free), varying along s, off the midplane.
case bend: charges mirrored in y, curved planar orbit. case axis: charges with C2 symmetry about a
straight axis: Bs, normal and skew harmonics."""
import sys, subprocess, json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
exe,case,steps=sys.argv[1],sys.argv[2],int(sys.argv[3]); rng=np.random.default_rng(5)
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
lines=[f"{steps} {L!r} {1/p0!r} {len(S)}"]; fmt=lambda a:" ".join(repr(float(v)) for v in np.ravel(a))
hs=[]
for P,T in O:
    t=taylor(P,T); hs.append(t[1,0,0]/p0); lines+= [repr(float(hs[-1]))]+[fmt(m) for m in t]
lines+=[fmt(s) for s in S]; 
t0=taylor(*O[steps]); X=np.cross(up,O[steps][1]); pt=.01*X-.013*up+O[steps][0]; bb=B(pt)
print("Taylor check",[float(abs(sum(t0[i,a,b]*.01**a*(-.013)**b for a in range(8) for b in range(8))-bb@v)) for i,v in enumerate((X,up,O[steps][1]))])
print("curvature min max",min(hs),max(hs),"orbit off-field max",max(float(np.hypot(*(B(P)@np.array([np.cross(up,T),up]).T*[1,0]))) for P,T in O))
ref=[track(s) for s in S]; z0=track(np.zeros(6)); print("zero orbit defect",np.abs(z0).max())
with TemporaryDirectory(dir=Path.cwd()) as tmp:
    deck = Path(tmp) / "field.txt"
    deck.write_text("\n".join(lines), encoding="ascii")
    out = subprocess.run([exe, str(deck)], capture_output=True, text=True, check=True)
print(out.stderr, end="")
E={}
for l in out.stdout.splitlines():
    v=l.split(); o,k=int(v[0]),int(v[1]); a=np.array(v[2:],float); E.setdefault(o,{"poly":[],"track":[]}); E[o]["poly"].append(float(np.abs(a[:5]-ref[k][:5]).max())); E[o]["track"].append(float(np.abs(a[6:11]-ref[k][:5]).max()))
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
