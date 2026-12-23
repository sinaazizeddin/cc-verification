"""Reproduce the full local-inequality calculation with exact arithmetic."""
from argparse import ArgumentParser
from dataclasses import dataclass
from itertools import product
from math import lcm, prod
from simplex import Q, Form, constant, linear, scale, power, require, knots, partition, subdivide

K = Q(5,7)
GAMMA = Q(32,21)
C = Q(8,47)*(1+Q(4,3)*K*K)
DEGREE = 11

@dataclass
class Edge:
    x: Form
    y: Form
    negative: bool
    short: bool
    b: Form
    derivative: Form
    mu: Form
    alpha: Form
    beta: Form
    rho: Form
    t: int
    s: Form       # p(1)-p(0)
    marginal: Form

def edge(x,sign,part,original):
    y = 1-x
    neg = sign=='-'
    short = sign=='+' and part==0
    if neg:
        r = 13*x-12 if part==len(knots('-',original))-2 else constant(0)
        b = y*(3*(1-Q(3,10)*y)**2-r*r/16)
        derivative = -3*(1-Q(3,10)*y)*(1-Q(9,10)*y)+r*(1-39*y)/16
        mu = C*x*x
        if original:
            mu = C*(2*x-1) if part else constant(0)
        alpha,beta,rho = constant(-K),constant(0),constant(0)
        t = 1
        s = 1-Q(3,10)*y
    else:
        z = x if part<2 else constant(Q(5,6))
        a = Q(1,2)-z if short else z-Q(1,2)
        b = z*(Q(4,3)+Q(8,7)*(z-Q(1,2))+Q(8,25)*a*a)
        if part==2:
            b += Q(72,25)*(x-z)
        derivative = Q(4,3)+Q(8,7)*(2*z-Q(1,2))+Q(8,25)*(z-Q(1,2))*(3*z-Q(1,2))
        rho = Q(3,2)*a
        t = int(short)
        if short:
            s = 4*x*x*(13-12*x)/7
            mu = Q(7,22)*(1-2*x)**4
            alpha = a*a+4*x*x*(1+(1+2*K)*a)
            beta = 6*x*a
            if original:
                mu = 16*Q(1250,3933)*a**4
                alpha = s+a*a+4*K*x*x*a
                beta = a*(Q(3,4)+4*x)
        else:
            s = (13+2*(5-6*z)**2)/21
            mu,beta = constant(0),constant(0)
            alpha = 1-3*a*(1-2*K*a)
    marginal = 1-x*s if t else y*s
    return Edge(x,y,neg,short,b,derivative,mu,alpha,beta,rho,t,s,marginal)

def pair(e):
    v = (e.alpha**2+e.beta**2)*e.x*e.y+GAMMA*e.rho*(1-e.rho)*(e.x if e.t else e.y)
    if e.negative:
        return e.b-e.marginal-e.y/4-e.mu*e.y*e.derivative-Q(2,3)*v
    return e.b-(1-e.marginal)-e.x*(e.x-Q(1,2))**2/4-Q(2,3)*v

def polynomials(edges,Y):
    """The cleared expression equals base + sum min(0,L) + sum max(0,U).
    Entries in the last two lists are differences between alternatives.
    The edges are in nondecreasing distance order.
    """
    base = constant(0)
    low,high = [],[]
    factor = prod((e.x for e in edges if e.short),start=constant(1))
    for k,e in enumerate(edges):
        f,g = [edges[j] for j in range(3) if j!=k]
        weight = 2-3*int(e.negative)-e.b
        V = (f.alpha*g.alpha+f.beta*g.beta)*(Y-f.y*g.y)
        if f.negative or g.negative:
            joint = f.marginal*g.marginal+f.s*g.s*(Y-f.y*g.y)
        elif f.short and g.short:
            both_out = f.x+g.x-1+Y
            joint = 1-f.x*f.s-g.x*g.s+f.s*both_out
            V += GAMMA*g.rho*(1-f.rho)*both_out
        elif not f.short:  # both long
            joint = g.s*Y
            V += GAMMA*f.rho*(1-g.rho)*Y
        else:  # short f and long g
            joint = g.s*Y
            change = factor*weight*(g.s-f.s)*(g.y-Y)
            (low if e.negative else high).append(change)
            # In -4V/3 the coefficient of min(rho_f,rho_g) is nonnegative.
            V += GAMMA*f.rho*(1-g.rho)*(Y-g.y)
            low.append(factor*Q(4,3)*GAMMA*(g.rho-f.rho)*(g.y-Y))
        base += factor*((e.b-1+int(e.negative))*(f.marginal+g.marginal)
                        + weight*joint - Q(4,3)*V)
        if e.negative:
            base -= factor*e.mu*Y*(f.derivative+g.derivative)
        elif e.short:
            rest = prod((g0.x for j,g0 in enumerate(edges) if j!=k and g0.short),
                        start=constant(1))
            raw = rest*e.mu*(f.x-g.x)*(f.derivative-g.derivative)/2
            base += raw
            low.append(factor*e.mu*3*e.x-raw)
    return base,low,high

def passes(base,low,high):
    # For some choice at every maximum, every choice at the minima
    # must have nonnegative coefficients. Minimize each coefficient
    # separately over the latter choices. They enter additively.
    q = lcm(*(p.den for p in [base]+low+high))
    def coeff(p):
        return scale(p.lift(DEGREE),q//p.den)
    lower = coeff(base)
    for p in low:
        for i,v in coeff(p).items():
            if v<0:
                lower[i] = lower.get(i,0)+v
    options = [coeff(p) for p in high]
    for bits in product((0,1),repeat=len(options)):
        test = lower.copy()
        for bit,a in zip(bits,options):
            if bit:
                for i,v in a.items():
                    test[i] = test.get(i,0)+v
        if all(v>=0 for v in test.values()):
            return True
    return False

def verify_tet(tet,signs,parts,left,upper,original,counts,depth=0):
    xs = [linear(v) for v in zip(*tet)]
    Y = 1-xs[2] if upper else (1-xs[0]-xs[1] if left else constant(0))
    edges = [edge(x,s,p,original) for x,s,p in zip(xs,signs,parts)]
    if passes(*polynomials(edges,Y)):
        counts[depth] += 1
        return
    require(depth<2,"unresolved",signs,tet,parts,upper)
    for small in subdivide(tet):
        verify_tet(small,signs,parts,left,upper,original,counts,depth+1)

def verify_pairs(original):
    count = 0
    for sign in '+-':
        breaks = knots(sign,original)
        for part,(l,r) in enumerate(zip(breaks,breaks[1:])):
            # Only t0,t1 are used, so retain the terms with t2=t3=0.
            p = pair(edge(linear([l,r,0,0]),sign,part,original))
            values = [Q(p.data.get(i,0),p.den*k) for i,k in power(p.degree).items()
                      if i[2:]==(0,0)]
            require(len(values)==p.degree+1 and min(values)>=0,"pair",sign,part,values)
            count += 1
            print(f"{sign} [{l},{r}] degree {p.degree}, least normalized coefficient {min(values)}")
    return count

def run(original=False):
    print("Parameter set:", "submitted" if original else "simplified")
    require(0<C<Q(1,3) and 0<Q(7,22)<Q(1,3) and 0<Q(1250,3933)<Q(1,3))
    pairs = verify_pairs(original)
    print("Signs      cells    roots    accepted by depth 0,1,2      leaves")
    totals = [0]*6
    for signs in map(''.join,product('+-',repeat=3)):
        counts = [0,0,0]
        cells = 0
        for tet,parts,left in partition(signs,original):
            cells += 1
            for upper in (False,True):
                verify_tet(tet,signs,parts,left,upper,original,counts)
        require(cells>0 and sum(n*24**(2-i) for i,n in enumerate(counts))==2*cells*24**2,
                "incomplete subdivision",signs)
        row = [cells,2*cells,*counts,sum(counts)]
        totals = [a+b for a,b in zip(totals,row)]
        print(f"{signs:<6} {cells:9} {2*cells:8} {counts[0]:10} {counts[1]:6} {counts[2]:6} {sum(counts):10}")
    print("Total ",*totals)
    print("PASS.",pairs,"pair intervals and",totals[5],"ordinary leaves. Exact rational arithmetic.")

if __name__=="__main__":
    cli = ArgumentParser()
    cli.add_argument("--original",action="store_true",help="use the parameters in the submitted text")
    run(cli.parse_args().original)
