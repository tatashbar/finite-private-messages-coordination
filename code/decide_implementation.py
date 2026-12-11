"""Exact verification implementation of the support algorithms.

Uses a small Fraction simplex for reproducibility, not an implementation of
a worst-case polynomial-time LP routine. The proof's polynomial bound uses
a standard polynomial-time rational LP oracle.
"""
from collections import defaultdict
from fractions import Fraction as F


class LP:
    def __init__(self,A,b):
        if not A:
            raise ValueError("Need at least one equality")
        m=len(A); n=len(A[0]); self.n=n
        self.rows=[]
        for i,(row,v) in enumerate(zip(A,b)):
            sign=1 if v>=0 else -1
            self.rows.append([F(sign*x) for x in row]+
                             [F(int(i==j)) for j in range(m)]+[F(abs(v))])
        self.bas=list(range(n,n+m))
        val=self.maximize([0]*n+[-1]*m,full=True)
        if val!=0: raise ValueError("infeasible")
        i=0
        while i<len(self.rows):
            if self.bas[i]<n: i+=1; continue
            j=next((j for j in range(n) if self.rows[i][j]),None)
            if j is None:
                self.rows.pop(i); self.bas.pop(i)
            else:
                self.piv(i,j); i+=1
        self.rows=[r[:n]+[r[-1]] for r in self.rows]

    def piv(self,i,j):
        base=[x/self.rows[i][j] for x in self.rows[i]]
        self.rows[i]=base
        for k,r in enumerate(self.rows):
            if k!=i and r[j]:
                self.rows[k]=[x-r[j]*y for x,y in zip(r,base)]
        self.bas[i]=j

    def maximize(self,c,full=False):
        n=len(c)
        while True:
            red=[c[j]-sum(c[k]*r[j] for k,r in zip(self.bas,self.rows)) for j in range(n)]
            j=next((j for j,x in enumerate(red) if x>0),None)
            if j is None:
                x=[F(0)]*n
                for k,r in zip(self.bas,self.rows): x[k]=r[-1]
                val=sum(v*w for v,w in zip(c,x))
                return val if full else (val,x)
            opts=[(r[-1]/r[j],k,i) for i,(k,r) in enumerate(zip(self.bas,self.rows)) if r[j]>0]
            if not opts: raise ArithmeticError("unbounded objective")
            self.piv(min(opts)[2],j)

    def maximal(self,names):
        support=set(); accum=[F(0)]*self.n
        for j,name in enumerate(names):
            if name is None or j in support: continue
            c=[0]*self.n; c[j]=1
            val,x=self.maximize(c)
            if val>0:
                support.update(k for k,v in enumerate(x) if v>0)
                accum=[u+v for u,v in zip(accum,x)]
        # All names correspond to genuine coordinates, including fixed priors.
        return {names[j] for j in support if names[j] is not None}


def model(n,prior,gain,layers):
    prof=[(theta,A) for theta in prior for A in range(1<<n)]
    places=[(theta,A,S) for theta,A in prof for S in range(1<<n) if S&A==S]
    rays={}
    for l in range(layers):
        for i in range(n):
            ei=[((l,t,A,S),(l,t,A,S|(1<<i)),F(gain(t,i,S))) for t,A,S in places
                if A&(1<<i) and not S&(1<<i)]
            def add(items,bonus):
                key=('ray',l,i,len(rays))
                total=sum(w for e,w in items)
                rays[key]=(i,bonus,[(a,b,w/total) for (a,b,c),w in items])
            for e in ei:
                if e[2]>=0: add([(e,F(1))],e[2]>0)
            for e in ei:
                if e[2]<=0: continue
                for f in ei:
                    if f[2]<0: add([(e,-f[2]),(f,e[2])],False)
    return prof,places,rays


def support_lp(n,prior,gain,prof,places,rays,allowed,inputs,permitted_profiles=None):
    maps=[]
    def row(terms,b):
        d=defaultdict(F)
        for key,val in terms: d[key]+=val
        maps.append((d,b))
    layers=len(inputs)
    loc=defaultdict(list)
    for r in allowed:
        for u,v,w in rays[r][2]:
            loc[u].append((r,-w));loc[v].append((r,w))
    for l,fixed in enumerate(inputs):
        for theta,mu in prior.items():
            row([(('nu',l,theta,A),1) for t,A in prof if t==theta],mu)
        if fixed is not None:
            for theta,A in prof: row([(('nu',l,theta,A),1)],fixed.get((theta,A),0))
        if permitted_profiles is not None:
            for theta,A in prof:
                if ('nu',l,theta,A) not in permitted_profiles:
                    row([(('nu',l,theta,A),1)],0)
        for i in range(n):
            row([(('nu',l,t,A),gain(t,i,A)) for t,A in prof if not A&(1<<i)]
                +[(('slack',l,i),1)],0)
        for t,A,S in places:
            zz=list(loc[l,t,A,S]);key=('nu',l,t,A)
            if S==0: zz.append((key,1))
            if S==A: zz.append((key,-1))
            row(zz,0)
    names=[('nu',l,t,A) for l in range(layers) for t,A in prof]+sorted(allowed)
    names += [('slack',l,i) for l in range(layers) for i in range(n)]
    A=[[d[k] for k in names] for d,_ in maps]
    b=[v for _,v in maps]
    return LP(A,b).maximal([None if key[0]=='slack' else key for key in names])


def closure(allowed,maxsup,rays,strict_layer,reverse):
    marks=set()
    for x in maxsup:
        if x[0]=='nu':
            _,l,t,A=x; marks.add((l,t,A,A if reverse else 0))
    seen=set()
    while True:
        fire=set()
        for r in allowed:
            p=[a if not reverse else b for a,b,w in rays[r][2] if w>0]
            if all(x in marks for x in p): fire.add(r)
        sponsors={rays[r][0] for r in fire if r[1]==strict_layer and rays[r][1]}
        fire={r for r in fire if rays[r][0] in sponsors}
        fresh=fire-seen
        if not fresh: return seen
        for r in fresh:
            marks.update(b if not reverse else a for a,b,w in rays[r][2] if w>0)
        seen |= fresh


def prune(n,prior,gain,inputs,strict_layer):
    prof,places,rays=model(n,prior,gain,len(inputs))
    allowed=set(rays)
    while True:
        try:
            got=support_lp(n,prior,gain,prof,places,rays,allowed,inputs)
        except ValueError:
            return None
        support={k for k in got if k[0]=='ray'}
        forward=closure(support,got,rays,strict_layer,False)
        reverse=closure(support,got,rays,strict_layer,True)
        keep=forward & reverse
        if keep==support: return got
        assert keep < allowed
        allowed=keep


def tests(n,prior,gain,uniform_targets):
    top=prune(n,prior,gain,[None],0)
    assert top is not None # full revelation is an exact finite witness.
    prof,places,rays=model(n,prior,gain,1)
    allowed={x for x in top if x[0]=='ray'}
    for name,v,expected in uniform_targets:
        exact=prune(n,prior,gain,[v],0) is not None
        bounded=prune(n,prior,gain,[v,None],1) is not None
        try:
            support_lp(n,prior,gain,prof,places,rays,allowed,[v],top)
            unbounded=True
        except ValueError:
            unbounded=False
        ans=(exact,bounded,unbounded)
        assert ans==expected,(name,ans,expected)
        print(name, '\t',*['yes' if x else 'no' for x in ans])


if __name__=='__main__':
    print('target\t exact finite\t bounded approximation\t unrestricted approximation')
    P={'G':F(1,4),'B':F(1,2),'C':F(1,4)}
    cold=lambda m:m.bit_count()
    for critical in [True,False]:
        def gain(t,i,A):
            if t=='G': return 1
            if t=='C': return -1
            return 2*cold(A)-1 if critical else 0
        exact_G={('G',3):P['G'],('B',0):P['B'],('C',0):P['C']}
        intended={('G',0):P['G'],('B',3):P['B'],('C',0):P['C']}
        tests(2,P,gain,[('critical all B' if critical else 'zero B gain',intended,
                         (False,not critical,True)),
                        ('state revelation',exact_G,
                         (True,True,True))] if critical else
                        [('zero B gain',intended,(False,True,True))])
    P2={'L':F(1,4),'R':F(1,4),'B':F(1,2)}
    def sequential_seed(t,i,A):
        if t=='B': return 1 if A else -3
        return 1 if (i==0 and t=='L') or (i==1 and t=='R') or A else -1
    tests(2,P2,sequential_seed,[('distinct seed states: all adopt',{(t,3):p for t,p in P2.items()},(False,False,True))])
    P0={'B':F(1)}
    def no_seed(t,i,A): return A.bit_count()
    tests(2,P0,no_seed,[('no dominant seed: all adopt',{('B',3):F(1)},(False,False,False)),
                         ('no dominant seed: all low',{('B',0):F(1)},(True,True,True))])
