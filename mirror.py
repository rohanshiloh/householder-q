"""hh.q in NumPy, line for line: the figures quoted in the article. Needs no q."""
import numpy as np, json
np.seterr(all='ignore')
def house(x):
    a,t=x[0],x[1:]
    if not t.any(): return np.r_[1.,t],0.,a
    m=abs(x).max(); n=m*np.sqrt(((x/m)**2).sum()); b=n if a<0 else -n
    return np.r_[1.,t/(a-b)],(b-a)/b,b
def qr(C):
    C=np.array(C,float); V,T,R=[],[],[]
    n=len(C)
    for k in range(n):
        v,t,b=house(C[0]); D=C[1:]; D=D-np.outer(t*(D@v),v)
        R.append(np.r_[np.zeros(k),b,D[:,0]]); V.append(v);T.append(t); C=D[:,1:]
    return V,T,np.array(R)
def hit(y,k,v,t): u=y[k:]; return np.r_[y[:k],u-v*t*(v@u)]
def qty(f,y):
    for k,(v,t) in enumerate(zip(f[0],f[1])): y=hit(y,k,v,t)
    return y
def bsub(R,b):
    n=len(b);x=np.zeros(n)
    for i in range(n)[::-1]: x[i]=(b[i]-R[i]@x)/R[i,i]
    return x
def fit(C,y):
    f=qr(C);n=len(C);d=qty(f,y);e=d[n:];rss=e@e
    Ri=np.array([bsub(f[2],r) for r in np.eye(n)])
    return bsub(f[2],d[:n]),np.sqrt(rss/(len(y)-n)*(Ri**2).sum(0)),rss
def fold(R,C): return qr(np.hstack([R.T,C]))[2]
def coef(R): n=len(R)-1; return bsub(R[:n,:n],R[:n,n])
u=lambda a,n:(a*np.arange(1,n+1))%1.
def sim(n,k):
    s=1+4*u(2**.5,n);p=.2*u(3**.5,n)
    return np.array([np.ones(n),s,np.sqrt(p),.2+.5*s+k*np.sqrt(p)+6*(u(5**.5,n)-.5)])
def near(e,n): m=100+u(2**.5,n); return np.array([np.ones(n),m,m+e*u(3**.5,n)])
def normal(C,y):
    try: L=np.linalg.cholesky(C@C.T)
    except np.linalg.LinAlgError: return None
    return np.linalg.solve(L.T,np.linalg.solve(L,C@y))
if __name__=="__main__":
    print('house',house(np.array([2.,-1,2])))
    A=[[12,6,-4],[-51,167,24],[4,-68,-41]]; print(qr(A)[2], qr(A)[1])
    x=np.array([1.,1e-9]); print('wrong sign a-b:',x[0]-np.sqrt(x@x),'right:',x[0]+np.sqrt(x@x))
    X=sim(10000,12.); print('fit',fit(X[:3],X[3])); print('normal',normal(X[:3],X[3]))
    sw=[]
    for p in range(0,11):
        C=near(10.**-p,1000); y=np.array([1.,2,3])@C
        n=normal(C,y); h=fit(C,y)[0]; r=lambda b:None if b is None else float(abs(b[1:]-[2,3]).max())
        sw.append((p,float(np.linalg.cond(C)),r(h),r(n))); print(sw[-1], float(abs(h@C-y).max()))
    S=np.zeros((4,4))
    for k in range(100): S=fold(S,X[:,100*k:100*k+100])
    print('stream diff',abs(coef(S)-fit(X[:3],X[3])[0]).max(),S, S[-1,-1]**2)
    P=[fold(np.zeros((4,4)),X[:,1250*k:1250*k+1250]) for k in range(8)]
    M=P[0]
    for q in P[1:]: M=fold(M,q.T)
    print('merge diff',abs(coef(M)-coef(S)).max())
    Y=np.hstack([sim(5000,12.),sim(5000,20.)]); Sa=np.zeros((4,4));Sb=Sa; a=[];b=[]
    for k in range(100):
        B=Y[:,100*k:100*k+100]; Sa=fold(Sa,B); Sb=fold(.9**.5*Sb,B); a.append(coef(Sa)[2]); b.append(coef(Sb)[2])
    print('forget',a[49],a[99],b[49],b[59],b[69],b[99])
    json.dump(dict(sw=sw,a=a,b=b),open('res.json','w'))
