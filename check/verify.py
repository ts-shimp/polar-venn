"""Independent check: python3 check/verify.py n file  (each line: one sector as a crossing sequence; integer j swaps the j-th and (j+1)-th curves, counted from outside)"""
import sys
def check(n,s):
    N=1<<n;r={}
    r['crossing count (2^n-2)/n per sector']=len(s)*n==N-2 and all(1<=j<n for j in s)
    a=list(range(n))
    for j in s:a[j-1],a[j]=a[j],a[j-1]
    p=a[:];x=0;l=0
    while True:
        x=p[x];l+=1
        if x==0 or l>n:break
    r['sector permutation is a single n-cycle']=l==n
    if l!=n:return r
    # expand the full turn; build regions, adjacencies and crossing faces
    a=list(range(n));cur=[frozenset(a[:k]) for k in range(n+1)];first=cur[:]
    seen={};up=set();dn=set();faces=[]
    regs=[]
    for _ in range(n):
        for j in s:
            L=cur[j];a[j-1],a[j]=a[j],a[j-1];R=frozenset(a[:j])
            faces.append((cur[j-1],L,R,cur[j+1]));cur[j]=R;regs.append(R)
            for X in(L,R):dn.add((X,cur[j-1]));up.add((X,cur[j+1]))
    r['curves close after one turn']=a==list(range(n)) and cur==first
    r['all 2^n regions exactly once']=len(regs)==N-2 and len(set(regs))==N-2
    r['simple: every crossing on two curves']=all(len(f[3]-f[0])==2 and f[1]!=f[2] for f in faces)
    U={x for x,_ in up};D={x for x,_ in dn}
    r['monotone']=len(U)==len(D)==N-2 and all(len(y)==len(x)+1 and x<y for x,y in up) and all(len(y)==len(x)-1 and y<x for x,y in dn)
    r['every pair of curves crosses']=len({f[3]-f[0] for f in faces})==n*(n-1)//2
    # relabel curves so that the rotation is i -> i+1
    lab={};x=0
    for i in range(n):lab[x]=i;x=p[x]
    E=frozenset(range(n))
    # oriented faces (outer, left, right, inner); a half-turn about an equatorial axis swaps both pairs
    F={tuple(frozenset(lab[c] for c in S) for S in f) for f in faces}
    rot=lambda S:frozenset((c+1)%n for c in S)
    r['rotation is an automorphism']={tuple(map(rot,f)) for f in F}==F
    g=lambda S:E-frozenset((-c)%n for c in S)
    r['polar symmetric (oriented automorphism)']={(g(f[3]),g(f[2]),g(f[1]),g(f[0])) for f in F}==F
    return r
if __name__=='__main__':
    n=int(sys.argv[1])
    for k,l in enumerate(open(sys.argv[2])):
        r=check(n,list(map(int,l.split())));print(f'#{k+1}',"PASS" if all(r.values()) else "FAIL");
        if k==0 or not all(r.values()):
            for a,b in r.items():print('  ',a,b)
