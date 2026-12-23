"""Optional symbolic audit against the four conditional membership states.
Install SymPy to run this file. The primary positivity verifier has no dependencies.
"""
from functools import lru_cache
from itertools import product
from math import prod
from types import SimpleNamespace
from sympy.polys.rings import ring
from sympy.polys.domains import QQ as q
from simplex import require, constant, linear, partition, knots
import verify_local as proof

R,X,Y,Z = ring("x,y,z",q)
xyz = (X,Y,Z)
h = q(1,2)
K = q(5,7)
gamma = q(32,21)

@lru_cache(None)
def monomial(key):
    a,b,c,d = key
    return (1-X-Y-Z)**a * X**b * Y**c * Z**d

def expand(form):
    return sum((monomial(i)*q(v,form.den) for i,v in form.data.items() if v),R.zero)

def direct_edge(x,sign,part,old):
    neg = sign=='-'
    short = sign=='+' and part==0
    y = 1-x
    if neg:
        cut = 13*x-12 if part==(2 if old else 1) else R.zero
        b = y*(3*((3*x+7)/10)**2-(cut/4)**2)
        p0,p1 = 3*y/10,R.one
        mu = q(1976,6909)*(x*x if not old else 2*x-1 if part else R.zero)
        alpha,beta,rho = -K*R.one,R.zero,R.zero
        d = y
    else:
        z = x if part<2 else q(5,6)*R.one
        b = z*(q(4,3)+8*(z-h)/7+8*(z-h)**2/25)+72*(x-z)/25
        a = h-z if short else z-h
        rho = 3*a/2
        if short:
            p0,p1 = 1-4*x*x*(13-12*x)/7,R.one
            mu = (q(1250,3933) if old else q(7,22))*16*a**4
            alpha = 1-p0+a*a+4*K*x*x*a
            beta = a*(q(3,4)+4*x) if old else 6*x*a
        else:
            p0,p1 = R.zero,(13+2*(5-6*z)**2)/21
            mu,beta,alpha = R.zero,R.zero,1-3*a+6*K*a*a
        d = x*(x-h)**2
    return SimpleNamespace(x=x,y=y,neg=neg,short=short,b=b,der=b.diff(x),t=int(neg or short),
                           p=[p0,p1],m=y*p1+x*p0,d=d,mu=mu,alpha=alpha,beta=beta,rho=rho)

def direct_pair(e):
    cost = e.m if e.neg else 1-e.m
    move = e.d/2 + 2*int(e.neg)*e.mu*e.y*e.der
    var = (e.alpha**2+e.beta**2)*e.y*e.x+gamma*(e.rho-e.rho**2)*(e.t*e.x+(1-e.t)*e.y)
    return (2*e.b-2*cost-move-q(4,3)*var)/2

def direct(edges,yT):
    # Rebuild from the four probabilities, cost and released budget separately.
    D = prod((e.x for e in edges if e.short),start=R.one)
    value = R.zero
    lower,upper = [],[]
    for k,e in enumerate(edges):
        f,g = [a for j,a in enumerate(edges) if j!=k]
        mixed = f.short and not g.short and not g.neg
        if f.neg or g.neg:
            j00,j01,j10,j11 = [f.p[a]*g.p[b] for a,b in product([0,1],repeat=2)]
            minimum = R.zero
        elif f.short and g.short:
            j00,j01,j10,j11 = g.p[0],f.p[0],g.p[0],R.one
            minimum = g.rho
        elif not f.short:
            j00,j01,j10,j11 = R.zero,R.zero,R.zero,g.p[1]
            minimum = f.rho
        else:
            j00,j01,j10,j11 = R.zero,R.zero,R.zero,g.p[1]
            minimum = f.rho
        prob = (1-f.y-g.y+yT, g.y-yT, f.y-yT, yT)
        joint = sum(a*b for a,b in zip(prob,[j00,j01,j10,j11]))
        def margin(j):
            cost = j if e.neg else f.m+g.m-2*j
            return e.b*(f.m+g.m-j)-cost
        def var(minrho):
            return ((f.alpha*g.alpha+f.beta*g.beta)*(yT-f.y*g.y)
                     +gamma*(minrho-f.rho*g.rho)*(yT-f.t*g.y-g.t*f.y+f.t*g.t))
        value += D*(margin(joint)-q(4,3)*var(minimum))
        if mixed:
            joint2 = joint+prob[1]*(f.p[0]+g.p[1]-1)
            (lower if e.neg else upper).append(D*(margin(joint2)-margin(joint)))
            lower.append(D*q(4,3)*(var(minimum)-var(g.rho)))
        if e.neg:
            value -= D*e.mu*yT*(f.der+g.der)
        elif e.short:
            raw = (D.exquo(e.x))*e.mu*(f.x-g.x)*(f.der-g.der)/2
            value += raw
            lower.append(D*e.mu*3*e.x-raw)
    return [value,*lower,*upper]

def audit(old):
    # The four symbolic barycentric coordinates are 1-X-Y-Z, X, Y, Z.
    coords = [linear([0,int(j==0),int(j==1),int(j==2)]) for j in range(3)]
    for s in '+-':
        for p in range(len(knots(s,old))-1):
            a = proof.edge(coords[0],s,p,old)
            e = direct_edge(X,s,p,old)
            for u,v in [(a.marginal,e.m),(a.derivative,e.der),(a.mu,e.mu),
                        (a.rho,e.rho),(a.alpha,e.alpha),(a.beta,e.beta),
                        (proof.pair(a),direct_pair(e))]:
                require(expand(u)==v,"edge identity",s,p)
    count = regions = 0
    for signs in map(''.join,product('+-',repeat=3)):
        for branch,left in sorted({(p,left) for _,p,left in partition(signs,old)}):
            edges = [direct_edge(x,s,p,old) for x,s,p in zip(xyz,signs,branch)]
            coded = [proof.edge(x,s,p,old) for x,s,p in zip(coords,signs,branch)]
            for hi in [False,True]:
                mass = 1-Z if hi else (1-X-Y if left else R.zero)
                mass2 = 1-coords[2] if hi else (1-coords[0]-coords[1] if left else constant(0))
                val,lo,up = proof.polynomials(coded,mass2)
                ref = direct(edges,mass)
                require(len(ref)==1+len(lo)+len(up))
                for i,(v,w) in enumerate(zip([val]+lo+up,ref)):
                    require(expand(v)==w,"triangle identity",signs,branch,left,hi,i)
                    count += 1
                regions += 1
    print("PASS.", "Submitted" if old else "Simplified", regions,
          "branch/endpoint cases,",count,"exact ordinary polynomial identities plus all edge identities.")

def limits():
    # X is s, Y is the slope r. Evaluate both k=0 and k=1. The expression
    # is affine in k. The branches of H are selected BEFORE weighting.
    def low_order(p,d):
        return sum((c * X**i * Y**j * Z**k
                    for (i,j,k),c in p.items() if i<=d),R.zero)
    for k in (0,1):
        for signs,branches,repl,order,target in [
                ('+++',(0,1,1),(X,R.one/2,R.one/2+X*Y),2,
                 X**2*(q(46,525)-q(8,21)*Y+q(228,175)*k*Y**2)),
                ('++-',(0,2,1),(X,1-X,R.one),1,
                 X*(q(4433,4725)-q(2327,800)*k))]:
            edges=[direct_edge(x,sg,p,False) for x,sg,p in zip(xyz,signs,branches)]
            edges[0].mu=k*(1-2*X)**4
            # The shortest edge uses the derivative quotient. In +++ it
            # is (228/175)r^2 s + O(s^2), below 3s for 0<=r<=1. In ++-
            # it is negative. In every mixed pair, the long edge has
            # smaller rho and larger s_e near the indicated limit.
            parts=direct(edges,1-Z)
            require(len(parts)==(6 if signs=='+++' else 4))
            cleared=(parts[0]+sum(parts[2:])).compose(list(zip(xyz,repl)))
            require(low_order(cleared,order)==target,signs,k,"boundary expansion")
        # All three edges are negative. Here k is the multiplier c.
        edges=[direct_edge(x,'-',1,False) for x in xyz]
        for e in edges:
            e.mu=k*e.x**2
        expr=direct(edges,1-Z)[0].compose([(x,1-X) for x in xyz])/3
        require(low_order(expr,1)==X*(q(47,8)*k-1-q(4,3)*K**2),"---",k)
    require(q(46,525)*q(50,23)**2==q(228,175)*q(1250,3933))
    require(q(6,19)<q(1250,3933)<q(7,22)<q(4433,4725)/q(2327,800)<q(1,3))
    print("PASS. Exact boundary expansions for +++, ++- and ---.")

if __name__=="__main__":
    limits()
    audit(False)
    audit(True)
