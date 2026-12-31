"""Sample network edits and corner extensions on the published layouts."""
import sys, json, random, math
from fractions import Fraction
from pathlib import Path
from collections import defaultdict
import numpy as np

def verify(n, tiles):
    if not 1 <= n <= 40000 or not tiles:
        return False
    if math.gcd(*(s for x,y,s in tiles)) != 1 or sum(s*s for x,y,s in tiles) != n*n:
        return False
    for i,(x,y,s) in enumerate(tiles):
        if not (s > 0 and 0 <= x <= n-s and 0 <= y <= n-s):
            return False
        for a,b,c in tiles[:i]:
            if x < a+c and a < x+s and y < b+c and b < y+s:
                return False
    return True


def graph(T):
    sides = defaultdict(list)
    for i,(x,y,s) in enumerate(T):
        sides[y].append((x,x+s,2*i))
        sides[y+s].append((x,x+s,2*i+1))
    ids = [0]*(2*len(T))
    heights = []
    for y in sorted(sides):
        end = -1
        for l,r,i in sorted(sides[y]):
            if l > end:
                heights.append(y)
            ids[i] = len(heights)-1
            end = max(end,r)
    return np.array(heights), list(zip(ids[::2],ids[1::2]))


def place(n, drops, limit=500):
    # Reconstruct from prescribed vertical spans, without assuming planarity.
    groups = defaultdict(list)
    for a,b,hint in drops:
        groups[a].append((hint,b-a))
    for g in groups.values():
        g.sort()
    out = []
    def rec(sky):
        nonlocal limit
        limit -= 1
        if limit < 0:
            return False
        y,x,w = min((y,x,w) for x,y,w in sky)
        if y == n:
            return len(out) == len(drops)
        g = groups[y]
        seen = set()
        for i,(hint,s) in enumerate(g):
            if s in seen or s > w:
                continue
            seen.add(s)
            new = []
            for u,v,t in sky:
                if u == x:
                    parts = [(x,y+s,s)] + ([(x+s,y,w-s)] if w>s else [])
                else:
                    parts = [(u,v,t)]
                for l,h,d in parts:
                    if new and new[-1][1] == h:
                        p,_,q = new.pop()
                        new.append((p,h,q+d))
                    else:
                        new.append((l,h,d))
            g.pop(i)
            out.append((x,y,s))
            if rec(new):
                return True
            out.pop()
            g.insert(i,(hint,s))
            if limit < 0:
                break
        return False
    if rec([(0,0,n)]):
        return out


def spans(P, edges, mods, hints):
    # Conductance q: q copies in parallel; 1/q: q copies in series.
    f = [Fraction(float(p)).limit_denominator(40000) for p in P]
    n = 1
    for x in f:
        n = math.lcm(n,x.denominator)
        if n > 40000:
            return None
    for i,q in mods.items():
        if q < 0:
            a,b = edges[i]
            n = math.lcm(n, ((f[b]-f[a])/(-q)).denominator)
    if n > 40000:
        return None
    vals = [int(v*n) for v in f]
    S = []
    for i,(u,v) in enumerate(edges):
        a,b = sorted((vals[u],vals[v]))
        q = mods.get(i,1)
        if not q or a == b:
            continue
        if q > 0:
            S.extend([(a,b,hints[i])]*q)
        else:
            s = (b-a)//(-q)
            S.extend((k,k+s,hints[i]) for k in range(a,b,s))
    if sum((b-a)**2 for a,b,_ in S) != n*n:
        return None
    return n,S


def candidates(T, n, rng, stat):
    if rng.getrandbits(1):
        T = [(y,x,s) for x,y,s in T]
    if rng.getrandbits(1):
        T = [(n-x-s,y,s) for x,y,s in T]
    heights,E = graph(T)
    k = len(heights)
    m = len(E)
    eye = np.eye(k)
    # New chords between endpoints of touching or nearby squares.
    left = defaultdict(set)
    for (x,y,s),(a,b) in zip(T,E):
        for t in (x,x+s):
            left[t].update((a,b))
    extra = sorted({(a,b) for t,g in left.items() if t not in (0,n) for a in g for b in g if a<b} - set(E))
    # Deleting an edge can merge two adjacent faces. Also try chords crossing
    # the former boundary. These still have to pass the exact placement test.
    if rng.randrange(3)==0:
        adjacent={(min(a,b),max(a,b)) for x,y,s in T for a in left[x]
                  for b in left[x+s] if heights[a]!=heights[b]} - set(E) - set(extra)
        add=rng.sample(sorted(adjacent),min(24,len(adjacent)))
        extra.extend(add);stat['cross_face_chords']+=len(add)
    E.extend(extra)
    A = np.array([eye[b]-eye[a] for a,b in E])[:,1:-1]
    H = np.linalg.inv(A[:m].T @ A[:m])
    G = A @ H
    R = G @ A.T
    p = heights/n
    d = np.array([(heights[b]-heights[a])/n for a,b in E])
    hints = [x for x,y,s in T] + [n]*len(extra)
    # Each edit has signed inverse change in conductance t=1/delta.
    # t=0 represents contraction (infinite conductance). A rank-two
    # update preserves unit conductance iff d.T adj(R+diag(t)) d = 0.
    choices = [(0,-1.), (0,0.), (-2,-2.), (2,1.)]
    for q in rng.sample(range(3,8),2):
        choices.extend([(-q,-q/(q-1)),(q,1/(q-1))])
    neg = [(i,q,t) for q,t in choices if t<0 for i in range(m)]
    pos = [(i,q,t) for q,t in choices if t>=0 for i in range(m)] + [(i,1,1.) for i in range(m,len(E))]
    ii,qq,tt = zip(*neg)
    jj,rr,uu = zip(*pos)
    I = np.array(ii)[:,None]
    J = np.array(jj)[None,:]
    X = R[I,I] + np.array(tt)[:,None]
    Z = R[J,J] + np.array(uu)[None,:]
    Y = R[I,J]
    det = X*Z-Y*Y
    e = d[I]**2*Z + d[J]**2*X - 2*d[I]*d[J]*Y
    stat['trials'] += len(neg)*(len(pos)-len(choices)//2)
    for l,r in zip(*np.nonzero((abs(e)<1e-12)&(abs(det)>1e-10)&(I!=J))):
        i,q,t = neg[l]
        j,v,u = pos[r]
        U = p.copy()
        U[1:-1] -= (G[i]*(Z[0,r]*d[i]-Y[l,r]*d[j]) + G[j]*(X[l,0]*d[j]-Y[l,r]*d[i]))/det[l,r]
        es = E[:m] + ([E[j]] if j>=m else [])
        got = spans(U,es,{i:q,min(j,m):v},hints)
        if got and got[0] > 1 and (got[0] != n or len(got[1]) < m):
            yield got


def grow(n, tiles):
    # Reflect each corner to (0,0); replace its s-square by an n-square
    # and add two (n-s)-squares in the newly exposed opposite corners.
    for fx in (False, True):
        for fy in (False, True):
            a=[(n-x-s if fx else x,n-y-s if fy else y,s) for x,y,s in tiles]
            s=next(s for x,y,s in a if x==y==0)
            d=n-s
            if d>0 and n+d<=40000:
                yield n+d,[(x+d,y+d,t) for x,y,t in a if x or y]+[(0,0,n),(n,0,d),(0,n,d)]


if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv)>1 else 833
    count = int(sys.argv[2]) if len(sys.argv)>2 else 20
    T = [tuple(t) for t in json.loads(Path(__file__).with_name('layouts.json').read_bytes())[str(n)]]
    if not verify(n,T):raise ValueError(n)
    rng = random.Random(n)
    stat = dict(trials=0, cross_face_chords=0)
    seen = set()
    def show(k,tiles):
        if not tiles or not verify(k,tiles):return
        key = (k, tuple(sorted(tiles)))
        if key in seen:return
        seen.add(key)
        print(json.dumps(dict(side=k, count=len(tiles), tiles=tiles)))
    for k,tiles in grow(n,T):show(k,tiles)
    for _ in range(count):
        for k,spans_ in candidates(T,n,rng,stat):show(k,place(k,spans_))
    print('Verified layouts:',len(seen),'edit pairs:',stat['trials'],file=sys.stderr)
