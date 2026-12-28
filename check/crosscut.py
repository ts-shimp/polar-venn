"""Crosscut-symmetry test for monotone simple symmetric n-Venn diagrams given as crossing sequences.
Usage: python3 check/crosscut.py n file

Theorem 1 of Mamakani and Ruskey (arXiv:1207.6452): crosscut symmetric iff the sector can be written
as rho, alpha, delta, alpha^(r+). After finding a crosscut, the crossings strictly between it and its
next rotated copy must be alpha^(r+), (3 2 5 4 ... n-2 n-3), alpha up to swaps of commuting crossings;
the level counts then determine alpha, so the test is a direct comparison. Both reflections are tried."""
import re,sys
def crosscuts(n,s):
    """index lists (in the repeated sector) of crosscuts running through levels n-1, ..., 1"""
    L=len(s);a=list(range(n));h=[[] for _ in range(n)]
    for i in range(2*n*L):
        j=s[i%L];x,y=a[j-1],a[j];h[x].append((i,j,1));h[y].append((i,j,-1));a[j-1],a[j]=y,x
    out=[]
    for c in h:
        for t in range(len(c)-n+2):
            w=c[t:t+n-1]
            if w[0][0]<L and [e[1] for e in w]==list(range(n-1,0,-1)) and all(e[2]==-1 for e in w):out.append([e[0] for e in w])
    return out
def proj(w,i):return [x for x in w if x in(i,i+1)]
def same(u,v,n):return all(proj(u,i)==proj(v,i) for i in range(1,n))
def fits(n,s,cc):
    L=len(s);at={s[i%L]:i for i in cc};X=[]
    for i in range(min(cc),max(cc)+L+1):
        j=s[i%L]
        if at[j]<i<at[j]+L:X.append(j)
    cnt=[X.count(i) for i in range(n+1)];a=[0]*(n+1)
    for i in range(2,n-1):a[i]=cnt[i]-1-a[i-1]
    if cnt[1] or cnt[n-1] or min(a)<0 or a[n-2]:return False
    seen=[0]*(n+1);P=[];S=[]
    for j in X:
        k=seen[j];seen[j]+=1
        if k<a[j-1]:P.append(j)
        elif k>a[j-1]:S.append(j)
    M=[x for i in range(2,n-2,2) for x in(i+1,i)]
    return same(X,P+M+S,n) and same(P,[x+1 for x in reversed(S)],n)
def test(n,s):
    c=0;sym=False
    for w in(s,s[::-1]):
        cc=crosscuts(n,w);c+=len(cc);sym|=any(fits(n,w,x) for x in cc)
    return c,sym
if __name__=='__main__':
    n=int(sys.argv[1]);L=(2**n-2)//n;R=[]
    for l in open(sys.argv[2]):
        s=list(map(int,re.findall(r'\d+',l)))
        if s and min(s)==0:s=[x+1 for x in s]  # accept 0-based levels
        if len(s)==L:R.append(test(n,s))
    print(sys.argv[2],'diagrams',len(R),'with a crosscut',sum(c>0 for c,_ in R),'crosscut symmetric',sum(y for _,y in R))
