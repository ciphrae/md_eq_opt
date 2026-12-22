# Replay solutions move by move. usage: verify.py n solutions.txt [start.txt]
import sys
from start_family import start,goal_distance
n=int(sys.argv[1]);S=start(n//2) if len(sys.argv)<4 else None
if S is None:
    x=list(map(int,open(sys.argv[3]).read().split()));S=[x[i*n:i*n+n] for i in range(n)]
dl={'U':(-1,0),'D':(1,0),'L':(0,-1),'R':(0,1)};goal=[(i+1)%(n*n) for i in range(n*n)];md=goal_distance(S)
def ok(s):
    a=sum(S,[]);r,c=divmod(a.index(0),n)
    for m in s:
        y,x=r+dl[m][0],c+dl[m][1]
        if not(0<=y<n and 0<=x<n):return False
        a[r*n+c],a[y*n+x]=a[y*n+x],0;r,c=y,x
    return a==goal and len(s)==md
L=open(sys.argv[2]).read().split();good=sum(map(ok,L))
print(f'{len(L)} solutions, {len(set(L))} distinct, {good} valid at md={md}');sys.exit(good!=len(L) or not L)
