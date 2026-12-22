# Build a guide for an n x n search from solutions of other sizes (even boards of this family only).
# usage: guide.py n out.bin weight:m:solutions_mxm.txt [...]      e.g. guide.py 10 g.bin 0.8:8:s8.txt 0.2:6:s6.txt
import sys
import numpy as np
from start_family import start
sgn=lambda x:(x>0)-(x<0)
def spread(p,k,m):          # progress level 0..p of a small-board tile -> level 0..k on the big board
    R=np.zeros((m+2,k+1))
    for i in range(p+1):
        for j in range(k+1):R[i,j]=max(0,min((i+1)/(p+1),(j+1)/(k+1))-max(i/(p+1),j/(k+1)))*(p+1)
    return R
def table(n,file,N,most=1000):
    S=sorted(set(open(file).read().split()));S=[S[i*len(S)//most] for i in range(most)] if len(S)>most else S
    m,M=n//2,N//2;A=sum(start(m),[]);B=sum(start(M),[]);L=8*m**3-2*m*m;D=8*M**3-2*M*M
    if not S or any(len(s)!=L for s in S):sys.exit(f'{file}: not {n}x{n} solutions')
    dl={'U':-n,'D':n,'L':-1,'R':1};H=np.zeros((L+1,n*n,m+2,m+2),np.float32);idx=np.arange(n*n)
    for s in S:             # H[time, start cell, vertical steps done, horizontal steps done]
        z=A.index(0);org=list(range(n*n));pr=np.zeros((n*n,2),int);H[0,idx,0,0]+=1
        for d,q in enumerate(s):
            y=z+dl[q];o=org[y];org[z]=o;org[y]=-1;z=y;pr[o][0 if q in 'UD' else 1]+=1;H[d+1,idx,pr[:,0],pr[:,1]]+=1
    H/=len(S)
    def cells(i):           # small-board rows/columns matching big-board row/column i
        q,o=divmod(i,M);u=min(max((o+.5)*m/M-.5,0),m-1);f=int(min(u,m-2));return [(q*m+f,1-u+f),(q*m+f+1,u-f)]
    out=np.zeros((D+1,N*N,N*N),np.float32);T=np.arange(D+1)*L/D;f=np.minimum(T.astype(int),L-1);g=(T-f)[:,None,None]
    for i0,t in enumerate(B):
        if not t:continue
        r,c=divmod(i0,N);gr,gc=divmod(t-1,N);kr,kc=abs(gr-r),abs(gc-c);h=0;tot=0
        for x,p in cells(r):
            for y,q in cells(c):
                t2=A[x*n+y]
                if p*q<1e-9 or not t2 or (r%M==c%M and x%m!=y%m):continue
                a,b=divmod(t2-1,n);tot+=p*q
                h=h+p*q*np.einsum('dij,ik,jl->dkl',H[:,x*n+y],spread(abs(a-x),kr,m),spread(abs(b-y),kc,m))
        h=h/tot;h=h[f]*(1-g)+h[f+1]*g
        for i in range(kr+1):
            for j in range(kc+1):out[:,t,(r+sgn(gr-r)*i)*N+c+sgn(gc-c)*j]+=h[:,i,j]
    out[:,0,:]=1/(N*N);return out
if __name__=='__main__':
    if len(sys.argv)<4:sys.exit('usage: guide.py n out.bin weight:m:solutions.txt [...]')
    N=int(sys.argv[1]);mix=0;W=0
    for a in sys.argv[3:]:w,n,p=a.split(':',2);mix=mix+float(w)*table(int(n),p,N);W+=float(w)
    np.log(mix/W*.97+.0005).astype(np.float32).tofile(sys.argv[2])
