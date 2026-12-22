# usage: python3 start_family.py k   -> start position of the 2k x 2k puzzle, and its md
import sys
def start(k):
    n=2*k
    S=[[((r+k)%n)*n+(c+k)%n+1 for c in range(n)] for r in range(n)]   # swap opposite quadrants
    S[k-1][k-1]=0                                                      # blank just up-left of the centre
    for i in range(k-1):
        S[i][i],S[n-1][i]=S[n-1][i],S[i][i]                # diagonal of top-left <-> bottom row
        S[i+1][i],S[i+1][n-1]=S[i+1][n-1],S[i+1][i]        # sub-diagonal of top-left <-> last column
    return S
def goal_distance(S):
    n=len(S)
    return sum(abs((t-1)//n-r)+abs((t-1)%n-c) for r,R in enumerate(S) for c,t in enumerate(R) if t)
if __name__=='__main__':
    k=int(sys.argv[1]);n=2*k;S=start(k)
    for r in S:print(' '.join(f'{x:3}' for x in r))
    print('md',goal_distance(S),'formula',8*k**3-2*k*k,file=sys.stderr)
