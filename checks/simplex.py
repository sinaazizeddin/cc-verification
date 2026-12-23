"""Rational tetrahedra and homogeneous polynomials. Python 3.9+, standard library."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product, permutations, combinations
from math import lcm

def require(test, *where):
    if not test:
        raise ArithmeticError(where)

# Inequalities are integer rows (a,b,c,d) representing a*x+b*y+c*z <= d.
def det(u, v, w):
    a,b,c = u
    d,e,f = v
    g,h,i = w
    return a*(e*i-f*h) - b*(d*i-f*g) + c*(d*h-e*g)

@lru_cache(None)
def intersection(rows):
    x,y,z,d = zip(*rows)
    k = det(x,y,z)
    if k:
        return (Q(det(d,y,z),k), Q(det(x,d,z),k), Q(det(x,y,d),k))

def slack(row, p):
    a,b,c,d = row
    return d-a*p[0]-b*p[1]-c*p[2]

def volume(tet):
    rows = [tuple(x-y for x,y in zip(p,tet[0])) for p in tet[1:]]
    return abs(det(*rows))/6

def triangulate(rows):
    # Cone from the first vertex to the nonincident facets. Each such facet
    # is itself a fan from its first vertex to its nonincident edges.
    points = set()
    for triple in combinations(rows,3):
        v = intersection(triple)
        if v is not None and all(slack(r,v)>=0 for r in rows):
            points.add(v)
    if len(points)<4:
        return
    faces = {frozenset(p for p in points if slack(r,p)==0) for r in rows}
    if frozenset(points) in faces:
        return
    faces = [f for f in faces if len(f)>=3]
    first = min(points)
    cells = set()
    for f in faces:
        if first in f:
            continue
        second = min(f)
        for g in faces:
            e = f & g
            if len(e)==2 and second not in e:
                cells.add(tuple(sorted((first,second,*e))))
    for tet in sorted(cells):
        require(volume(tet)>0, "flat tetrahedron", tet)
        yield tet

def knots(sign, original):
    if sign=='+':
        return (0,Q(1,2),Q(5,6),1)
    return (0,Q(1,2),Q(12,13),1) if original else (0,Q(12,13),1)

def partition(signs, original=False):
    breaks = [knots(s,original) for s in signs]
    total = 0
    for parts in product(*(range(len(b)-1) for b in breaks)):
        bounds = [b[i:i+2] for b,i in zip(breaks,parts)]
        if any(bounds[i][0]>=bounds[j][1] for i,j in combinations(range(3),2)):
            continue  # no full-dimensional cell with sorted distances
        rows = [(1,-1,0,0), (0,1,-1,0), (-1,-1,1,0)]
        for i,(left,right) in enumerate(bounds):
            for r,sign in [(left,-1),(right,1)]:
                coeff = [0,0,0]
                coeff[i] = sign*r.denominator
                rows.append((*coeff,sign*r.numerator))
        cuts = [(1,1,0,1)]
        if signs=='+++' and parts[0]==0:
            cuts.append((23,50,-50,0))
            if parts[2]!=0:
                cuts.append((1,0,1,1))
                if parts[1]==0:
                    cuts.append((0,1,1,1))
        for sides in product((1,-1),repeat=len(cuts)):
            inequalities = rows + [tuple(s*x for x in h) for s,h in zip(sides,cuts)]
            for tet in triangulate(inequalities):
                total += volume(tet)
                yield tet,parts,sides[0]==1
    require(total==Q(1,12), "domain volume",signs,total)

def subdivide(tet):
    # Use all 4! orders of the four vertices.
    children = []
    for order in permutations(tet):
        child = tuple(tuple(sum(coords)/k for coords in zip(*order[:k])) for k in range(1,5))
        children.append(child)
    require(len(children)==24 and all(volume(c)*24==volume(tet) for c in children),
            "subdivision volume",tet)
    return children

# A polynomial stores ordinary monomial coefficients, with one common
# positive denominator. Elevating degree multiplies by (t0+t1+t2+t3)^k.
ZERO = (0,0,0,0)
UNIT = tuple(tuple(int(i==j) for j in range(4)) for i in range(4))

def times(a,b):
    if len(a)>len(b):
        a,b = b,a
    out = {}
    for (i,j,k,l),x in a.items():
        if x:
            for (p,q,r,s),y in b.items():
                key = (i+p,j+q,k+r,l+s)
                out[key] = out.get(key,0)+x*y
    return out

@lru_cache(None)
def power(n):
    if n==0:
        return {ZERO:1}
    return times(power(n-1),dict.fromkeys(UNIT,1))

def scale(a,h):
    return {i:h*x for i,x in a.items()} if h else {}

class Form:
    def __init__(self,data,degree,den):
        require(den>0 and degree>=0,"invalid degree or denominator")
        self.data,self.degree,self.den = data,degree,den

    def lift(self,d):
        require(d>=self.degree,"degree exceeds bound",self.degree,d)
        if self.degree==d:
            return self.data
        return times(self.data,power(d-self.degree))

    def __neg__(self):
        return Form(scale(self.data,-1),self.degree,self.den)

    def __add__(self,other):
        b = constant(other)
        d = max(self.degree,b.degree)
        q = lcm(self.den,b.den)
        out = scale(self.lift(d),q//self.den)
        for i,x in b.lift(d).items():
            out[i] = out.get(i,0)+x*(q//b.den)
        return Form(out,d,q)

    def __sub__(self,other):
        return self+(-other)

    def __rsub__(self,other):
        return (-self)+other

    def __mul__(self,other):
        if isinstance(other,Form):
            return Form(times(self.data,other.data),self.degree+other.degree,self.den*other.den)
        return Form(scale(self.data,other.numerator),self.degree,self.den*other.denominator)

    def __truediv__(self,q):
        return self*Q(1,q)

    def __pow__(self,r):
        require(isinstance(r,int) and r>=0)
        if r==0:
            return constant(1)
        if r==1:
            return self
        return self*(self**(r-1))

    __radd__=__add__
    __rmul__=__mul__

def constant(c):
    if isinstance(c,Form):
        return c
    return Form({ZERO:c.numerator},0,c.denominator)

def linear(values):
    q = lcm(*(x.denominator for x in values))
    return Form({m:(x.numerator*(q//x.denominator)) for m,x in zip(UNIT,values) if x},1,q)
