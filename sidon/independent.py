"""Independent full-subset verification, no author imports or DP states."""
from collections import Counter
from itertools import combinations, product

def sums_unique(A):
    S = {u+v for u in A for v in A if u<=v}
    return len(S)==len(A)*(len(A)+1)//2

def subtuples(A):
    for r in range(len(A)+1):
        yield from combinations(A,r)

def new_counts(B,S):
    return Counter(v-u for v in S for u in B+S if u<v)

B=(1,2)
shapes=[S for S in combinations(range(3,13),3) if S[1]<=9 and 3 not in S]
guarded={S:new_counts(B,S) for S in shapes if 1 not in new_counts(B,S)}
assert (len(shapes),len(guarded))==(65,30)
assert not any(sums_unique(B+S) for S in subtuples(range(3,13))
               if len(S)>=3 and S[1]<=9)
def signature(c):
    return ((c[2]+c[3])%2,(c[3]+c[4])%2)
def fee(c): return c[2]+2*c[3]+2*c[4]+c[5]
def quota_ok(s,q):
    return len(s)>=len(q) and all(x<=y for x,y in zip(s,q))
table=[]
for rs in product(range(2),repeat=2):
    costs=[fee(c) for c in guarded.values() if signature(c)==rs]
    budgets=[fee(Counter(t)) for t in subtuples((2,3,4,5)) if signature(Counter(t))==rs]
    table.append((rs,len(costs),min(costs),max(budgets)))
    assert min(costs)-max(budgets)==1
print("joint branches independently via explicit subsets",table)
for pool,ex in [((2,3),[(4,8,12),(7,9,12)]),((3,4),[(4,9,12),(6,8,12)])]:
    a,b=map(guarded.get,ex)
    assert all(v==2 for v in (a+b).values())
    assert all(sum(z[k] for k in pool)%2==0 for z in (a,b,Counter((a+b).keys())))
assert sums_unique((1,2,6,8)) and fee(new_counts(B,(6,8)))==4
assert all(sums_unique(B+S) for S in ((4,9),(5,10,12)))
print("overlap, two half-mixtures and the separate deadlines checked")
# For the optional exact interface, compare directly against the additive law.
# Q is a list of ordered deadlines. Requiring at least j points at or before
# the j-th deadline models the integral, monotone unit-step quota subclass.
cases=0
accepted=0
for X in range(0,10):
    for U in range(X+1):
        for B in subtuples(range(1,U+1)):
            if not sums_unique(B):continue
            E = {v-u for u in B for v in B if u<v}
            D = sorted(set(range(1,X))-E)
            tails=list(subtuples(range(U+1,X+1)))
            feasible=[S for S in tails if sums_unique(B+S)]
            by_syndrome=set()
            for S in tails:
                c=new_counts(B,S)
                if set(c)&E:continue
                total=sum(c.values())
                syndrome=sum(c[d]%2 for d in D)
                assert total==len(B)*len(S)+len(S)*(len(S)-1)//2
                assert total>=syndrome
                assert (total==syndrome)==sums_unique(B+S)
                if total==syndrome: by_syndrome.add(S)
            for Q in tails:
                exact=any(quota_ok(S,Q) for S in feasible)
                cert=any(quota_ok(S,Q) and len(S)==len(Q) for S in by_syndrome)
                assert exact==cert
                cases+=1
                accepted+=int(exact)
print("X<=9, all Sidon fixed prefixes and strictly increasing deadline lists:",cases, "feasible",accepted,"infeasible",cases-accepted)
