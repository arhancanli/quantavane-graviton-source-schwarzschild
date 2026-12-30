#!/usr/bin/env python3
"""Checks for the paper "The renormalised source of gravitons on the Schwarzschild metric and the loss of mass at second order".
Python standard library only. Parts 1 to 4 use exact rational arithmetic, part 5 floating-point numbers. M = 1.
No part is used in a proof.
 1  Formulas (2.8), (2.9): the metric perturbation built from a master function solves all ten linearised vacuum equations,
    at r = 3, at the horizon r = 2 (ingoing coordinates) and at r = 1.9, for l = 2, 3 and both parities.
 2  Identity (3.2), the covariance of the Einstein tensor density at second order, for arbitrary perturbations and vector fields.
 3  Lemma 9: the flux in the second order Einstein tensor, integrated over the sphere, is the flux of a scalar field on the line,
    with the constant (l+2)!/(64 pi (l-2)!), for static bilinear products, l = 2, 3, both parities, r = 3 and r = 2.
 4  The wave operator on covectors at the horizon, formula (7.3), and the two perturbations of formula (7.1).
 5  The rate lambda_2 as a sum over transmission probabilities, compared with the number of D. N. Page (1976, 2013).
Every part contains a control: a wrong formula that must be recognised."""
import cmath, math, sys
from fractions import Fraction as Q
from itertools import product

DEG, SMAX = 5, (1, 0)                      # truncation in the coordinates (v, r, x); highest powers of (s1, s2)
N4 = range(4)

class P:                                   # truncated polynomials in v, r - r0, x - x0, s1, s2 with rational coefficients
    __slots__ = ('c',)
    def __init__(s, c=None): s.c = c or {}
    def __add__(a, b):
        if not isinstance(b, P): b = con(b)
        d = dict(a.c)
        for k, z in b.c.items():
            z = d.get(k, 0) + z
            if z: d[k] = z
            else: d.pop(k, None)
        return P(d)
    __radd__ = __add__
    def __neg__(a): return P({k: -z for k, z in a.c.items()})
    def __sub__(a, b): return a + (-b)
    def __rsub__(a, b): return con(b) + (-a)
    def __mul__(a, b):
        if not isinstance(b, P): return P({k: z*b for k, z in a.c.items()}) if b else P()
        d = {}; A, B = SMAX
        for (i, j, k, e, g), z in a.c.items():
            for (l, m, n, o, q), w in b.c.items():
                if e+o <= A and g+q <= B and i+j+k+l+m+n <= DEG:
                    t = (i+l, j+m, k+n, e+o, g+q); d[t] = d.get(t, 0) + z*w
        return P({k: z for k, z in d.items() if z})
    __rmul__ = __mul__
    def d(a, i):                           # derivative with respect to v, r, x; nothing depends on phi (i = 3)
        r = {}
        for k, z in a.c.items():
            if i < 3 and k[i]:
                t = list(k); t[i] -= 1; r[tuple(t)] = z*k[i]
        return P(r)
    def at(a, e=0, g=0): return a.c.get((0, 0, 0, e, g), Q(0))
    def part(a, e, g=0): return P({k[:3]+(0, 0): z for k, z in a.c.items() if k[3:] == (e, g)})

def con(q): return P({(0,)*5: Q(q)}) if q else P()
def var(i, x0=0): return P({tuple(int(j == i) for j in range(5)): Q(1)}) + x0
def inv(a):
    a0 = a.at(); n = a*(-1/a0) + 1; s = t = con(1)
    for _ in range(DEG + sum(SMAX) + 1): t = t*n; s = s + t
    return s*(1/a0)
def root(a):                               # square root of a, a = 1 at order s^0
    u = a - 1; s = t = con(1); b = Q(1)
    for k in range(1, sum(SMAX) + 1): t = t*u; b = b*(Q(1, 2)-k+1)/k; s = s + t*b
    return s
def summ(l):
    s = P()
    for z in l: s = s + z
    return s
def mat(): return [[P() for _ in N4] for _ in N4]

def background(r0, x0):                    # Schwarzschild metric, ingoing coordinates (v, r, x = cos theta, phi)
    r = var(1, r0); ri = inv(r); x = var(2, x0); w = 1 - x*x; wi = inv(w); f = 1 - 2*ri
    g, gi = mat(), mat()
    g[0][0] = -f; g[0][1] = g[1][0] = con(1); g[2][2] = r*r*wi; g[3][3] = r*r*w
    gi[0][1] = gi[1][0] = con(1); gi[1][1] = f; gi[2][2] = ri*ri*w; gi[3][3] = ri*ri*wi
    return r, ri, x, w, wi, f, g, gi
def mul(a, b): return [[summ(a[i][k]*b[k][j] for k in N4 if a[i][k].c and b[k][j].c) for j in N4] for i in N4]
def inverse(gi, h):                        # inverse of g + h, h nilpotent
    n = mul(gi, h); s = gi; t = gi
    for _ in range(sum(SMAX)):
        t = [[-z for z in row] for row in mul(n, t)]; s = [[s[i][j]+t[i][j] for j in N4] for i in N4]
    return s
def christoffel(G, GI):
    dG = [[[G[a][b].d(c) for c in N4] for b in N4] for a in N4]
    return [[[summ(GI[a][d]*(dG[d][b][c]+dG[d][c][b]-dG[b][c][d]) for d in N4 if GI[a][d].c)*Q(1, 2) for c in N4] for b in N4] for a in N4]
def ricci(G, GI):
    Ga = christoffel(G, GI); R = mat(); tr = [summ(Ga[a][a][d] for a in N4) for d in N4]
    for b in N4:
        for c in range(b, 4):
            R[b][c] = R[c][b] = summ(Ga[a][b][c].d(a) for a in N4) - tr[b].d(c) + summ(tr[d]*Ga[d][b][c] for d in N4) \
                - summ(Ga[a][c][d]*Ga[d][b][a] for a in N4 for d in N4)
    return R
def det(m):
    if len(m) == 1: return m[0][0]
    return summ((m[0][j] if j % 2 == 0 else -m[0][j])*det([[row[k] for k in range(len(m)) if k != j] for row in m[1:]]) for j in range(len(m)) if m[0][j].c)
def density(g, gi, h):                     # E^ab(g + h): sqrt(g+h)/sqrt(g) times the contravariant Einstein tensor
    G = [[g[a][b]+h[a][b] for b in N4] for a in N4]; GI = inverse(gi, h); R = ricci(G, GI)
    up = mul(mul(GI, R), GI); sc = summ(GI[a][b]*R[a][b] for a in N4 for b in N4); vol = root(det(G)*inv(det(g)))
    return [[vol*(up[a][b]-GI[a][b]*sc*Q(1, 2)) for b in N4] for a in N4]
def lie(Y, h):                             # Lie derivative of a tensor with two lower indices
    return [[summ(Y[c]*h[a][b].d(c)+h[c][b]*Y[c].d(a)+h[a][c]*Y[c].d(b) for c in N4) for b in N4] for a in N4]
def lie_density(Y, S, vol):                # Lie derivative of (S^ab times the volume), divided by the volume
    dv = summ((vol*Y[c]).d(c) for c in N4)*inv(vol)
    return [[summ(Y[c]*S[a][b].d(c)-S[c][b]*Y[a].d(c)-S[a][c]*Y[b].d(c) for c in N4)+S[a][b]*dv for b in N4] for a in N4]

def legendre(l, x):
    p, q = con(1), x
    for k in range(1, l): p, q = q, (x*q*Q(2*k+1)-p*Q(k))*Q(1, k+1)
    return q
def master(l, even, r0, lam, start):       # Psi = exp(lam v) chi(r) with the odd or even potential, order by order in r - r0
    L = l*(l+1); n = Q((l-1)*(l+2), 2); r = var(1, r0); ri = inv(r); f = 1-2*ri; fp = 2*ri*ri
    if even:
        den = inv(n*r+3); U = (2*n*n*(n+1)*r*r*r+6*n*n*r*r+18*n*r+18)*ri*ri*ri*den*den
    else: U = L*ri*ri-6*ri*ri*ri
    chi = [start[0]] + ([start[1]] if r0 != 2 else [])
    def res(c):
        X = P({(0, i, 0, 0, 0): z for i, z in enumerate(c) if z}); D = X.d(1)
        return f*D.d(1)+(fp+2*lam)*D-U*X
    while len(chi) <= DEG:
        k = len(chi); o = (0, k-1 if r0 == 2 else k-2, 0, 0, 0)
        a = res(chi+[Q(0)]).c.get(o, 0); b = res(chi+[Q(1)]).c.get(o, 0)-a; chi.append(-a/b)
    e = t = con(1)
    for k in range(1, DEG+1): t = t*var(0)*lam*Q(1, k); e = e + t
    return P({(0, i, 0, 0, 0): z for i, z in enumerate(chi) if z})*e, chi
def rebuild(l, even, Psi, bg, spoil=0):    # formulas (2.8) and (2.9) with Y replaced by the Legendre polynomial P_l
    r, ri, x, w, wi, f, g, gi = bg; fp = 2*ri*ri; n = Q((l-1)*(l+2), 2); Pv, Pr, Y, h = Psi.d(0), Psi.d(1), legendre(l, x), mat()
    if even:
        Hvv = Pv.d(0)-fp*Q(1, 2)*Pv-f*fp*Q(1, 2)*Pr; Hvr = Pv.d(1)+fp*Q(1, 2)*Pr; Hrr = Pr.d(1)
        gam = 2*n*r*inv(n*r+3); Svv = r*Hvv; Svr = r*Hvr+gam*Q(1, 2)*Pv; Srr = r*Hrr+gam*Pr; tr = 2*Svr+f*Srr
        K = Pv+f*Pr+((6+3*n*r+n*(n+1)*r*r)*ri*ri*inv(n*r+3)+spoil)*Psi
        h[0][0] = (Svv+f*tr*Q(1, 2))*Y; h[0][1] = h[1][0] = (Svr-tr*Q(1, 2))*Y; h[1][1] = Srr*Y
        h[2][2] = r*r*K*Y*wi; h[3][3] = r*r*K*Y*w
    else:
        X = w*Y.d(2); rP = r*Psi
        h[0][3] = h[3][0] = (rP.d(0)+f*rP.d(1))*Q(1, 2)*X; h[1][3] = h[3][1] = -rP.d(1)*Q(1, 2)*(1+spoil)*X
    return h
def scale(h, s): return [[z*s for z in row] for row in h]
def plus(a, b): return [[a[i][j]+b[i][j] for j in N4] for i in N4]

def part1():
    global DEG, SMAX
    ok = True
    for even, l, r0 in product((True, False), (2, 3), (Q(2), Q(3), Q(19, 10))):
        good = []
        for spoil in (0, Q(1, 5)):
            DEG, SMAX = 5, (0, 0); bg = background(r0, Q(1, 3)); h = rebuild(l, even, master(l, even, r0, Q(1, 3), (Q(1), Q(2, 7)))[0], bg, spoil)
            DEG, SMAX = 2, (1, 0); bg = background(r0, Q(1, 3)); s = P({(0, 0, 0, 1, 0): Q(1)}); h = scale(h, s)
            R = ricci(plus(bg[6], h), inverse(bg[7], h)); good.append(all(R[a][b].at(e) == 0 for a in N4 for b in N4 for e in (0, 1)))
        ok &= good[0] and not good[1]
    print('part 1  linearised vacuum equations, 12 cases, spoiled formulas recognised:', ok); return ok

def part2():
    global DEG, SMAX
    seed = [7]
    def rnd():
        seed[0] = (seed[0]*1103515245+12345) % 2**31; return Q((seed[0] >> 16) % 19-9, 7)
    def poly(d): return P({(i, j, k, 0, 0): z for i in range(d+1) for j in range(d+1-i) for k in range(d+1-i-j) for z in [rnd()] if z})
    ok = True
    for r0 in (Q(3), Q(2)):
        DEG, SMAX = 5, (0, 0); r, ri, x, w, wi, f, g, gi = background(r0, Q(1, 3))
        hp = mat(); Y = [poly(4) for _ in N4]
        for a in N4:
            for b in range(a, 4): hp[a][b] = hp[b][a] = poly(3)
        KY = lie(Y, g); h = plus(hp, KY); Z = plus(lie(Y, hp), scale(lie(Y, KY), Q(1, 2)))
        DEG, SMAX = 3, (2, 0); bg = background(r0, Q(1, 3)); g, gi = bg[6], bg[7]; s = P({(0, 0, 0, 1, 0): Q(1)})
        Eh = density(g, gi, scale(h, s)); Ehp = density(g, gi, scale(hp, s)); EZ = density(g, gi, scale(Z, s))
        LE = lie_density(Y, [[z.part(1) for z in row] for row in Ehp], bg[0]*bg[0])     # volume r^2 dv dr dx dphi
        d = [Eh[a][b].at(2)+EZ[a][b].at(1)-Ehp[a][b].at(2)-LE[a][b].at() for a in N4 for b in N4]
        bad = [Eh[a][b].at(2)+EZ[a][b].at(1)-Ehp[a][b].at(2) for a in N4 for b in N4]    # control: without the Lie derivative
        ok &= all(z == 0 for z in d) and any(z != 0 for z in bad)
    print('part 2  identity (3.2) for arbitrary perturbations, control recognised:', ok); return ok

def integral(points, values):              # integral over [-1, 1] of the polynomial through the points, exact
    tot = Q(0)
    for i, xi in enumerate(points):
        c = [Q(1)]; d = Q(1)
        for j, xj in enumerate(points):
            if j != i: c = [(c[k-1] if k else 0)-xj*(c[k] if k < len(c) else 0) for k in range(len(c)+1)]; d *= xi-xj
        tot += values[i]/d*sum(2*z/(k+1) for k, z in enumerate(c) if k % 2 == 0)
    return tot
def part3():
    global DEG, SMAX
    ok = True; lam = Q(1, 3)
    for even, l, r0 in product((True, False), (2, 3), (Q(3), Q(2))):
        pts = [Q(2*k-2*l-1, 2*l+3) for k in range(2*l+2)]; val = []      # one point more than the degree 2 l requires
        for x0 in pts:
            DEG, SMAX = 5, (0, 0); bg = background(r0, x0)
            P1, c1 = master(l, even, r0, lam, (Q(1), Q(2, 7))); P2, c2 = master(l, even, r0, -lam, (Q(3, 5), Q(-1, 4)))
            h1, h2 = rebuild(l, even, P1, bg), rebuild(l, even, P2, bg)
            DEG, SMAX = 2, (1, 1); bg = background(r0, x0); g, gi = bg[6], bg[7]
            h = plus(scale(h1, P({(0, 0, 0, 1, 0): Q(1)})), scale(h2, P({(0, 0, 0, 0, 1): Q(1)})))
            GI = inverse(gi, h); R = ricci(plus(g, h), GI); val.append(summ(GI[1][c]*R[0][c] for c in N4).at(1, 1))   # G_v^r = R_v^r
        f = 1-2/r0; flux = lam*c1[0]*(f*c2[1]-lam*c2[0])-lam*c2[0]*(f*c1[1]+lam*c1[0])
        fac = Q((l-1)*l*(l+1)*(l+2), 16*(2*l+1)); lhs = -r0*r0/4*integral(pts, val)
        deg = integral(pts[1:], val[1:]) == integral(pts, val)
        ok &= lhs == fac*flux and deg and lhs != Q(l*(l+1), 16*(2*l+1))*flux
    print('part 3  flux of second order = classical flux, 8 cases, wrong constant recognised:', ok); return ok

def box(Y, g, gi):                         # g^ab D_a D_b Y_c
    Ga = christoffel(g, gi)
    T = [[Y[b].d(a)-summ(Ga[c][a][b]*Y[c] for c in N4) for b in N4] for a in N4]
    return [summ(gi[a][b]*(T[b][c].d(a)-summ(Ga[d][a][b]*T[d][c]+Ga[d][a][c]*T[b][d] for d in N4)) for a in N4 for b in N4 if gi[a][b].c) for c in N4]
def part4():
    global DEG, SMAX
    DEG, SMAX = 4, (0, 0); ok = True; x0 = Q(1, 3); l, L, lam = 2, 6, Q(2, 9)
    r, ri, x, w, wi, f, g, gi = background(Q(2), x0); PL = legendre(l, x); e = t = con(1)
    for k in range(1, DEG+1): t = t*var(0)*lam*Q(1, k); e = e+t
    rad = lambda c: P({(0, i, 0, 0, 0): Q(z) for i, z in enumerate(c) if z})*e
    yv, yr, y1, y2 = rad([1, 2, -3, 5]), rad([2, -1, 4]), rad([3, 1, 1]), rad([-2, 5, 1])
    B = box([yv*PL, yr*PL, y1*PL.d(2), y2*w*PL.d(2)], g, gi); fp = 2*ri*ri; D = lambda z: z.d(1)
    rv = f*D(D(yv))+(2*lam+2*f*ri)*D(yv)+(2*lam*ri-L*ri*ri)*yv+lam*fp*yr
    rr = f*D(D(yr))+(2*lam+2*fp+2*f*ri)*D(yr)+(-2*ri*ri*ri+2*lam*ri+fp*ri-L*ri*ri-2*f*ri*ri)*yr-2*ri*ri*yv+2*L*ri*ri*ri*y1
    ok &= (B[0]-rv*PL).at() == 0 and (B[1]-rr*PL).at() == 0 and B[0].at() != 0
    for y, b, s in ((y1, 2, PL.d(2)), (y2, 3, w*PL.d(2))):                # at r = 2 the coefficient of Y' is f' + 2 lam, no Y''
        one = [P()]*4; one[b] = var(1)*e*s; z = box(one, g, gi)[b].at(); ok &= z == (Q(1, 2)+2*lam)*s.at()
    # the change of the mass by one unit in harmonic gauge: (2/r) dv^2 = 2 g - L_{v d_v + r d_r} g
    KX = lie([var(0), r, P(), P()], g)
    ok &= all((2*g[a][b]-KX[a][b]-(2*ri if a == b == 0 else P())).at() == 0 for a in N4 for b in N4)
    DEG, SMAX = 3, (1, 0); r, ri, x, w, wi, f, g, gi = background(Q(3), x0); s = P({(0, 0, 0, 1, 0): Q(1)})
    for j, fun in enumerate((ri-r*r*Q(1, 8), ri*ri)):                      # the change of the angular momentum; control: 1/r^2
        h = mat(); h[0][3] = h[3][0] = s*fun*w; h[1][3] = h[3][1] = -s*fun*w*inv(f)
        R = ricci(plus(g, h), inverse(gi, h)); good = all(R[a][b].at(1) == 0 for a in N4 for b in N4); ok &= good == (j == 0)
        Ga = christoffel(g, gi); H = [[z.part(1) for z in row] for row in h]     # divergence, H has no trace
        Dv = [summ(gi[a][c]*(H[c][b].d(a)-summ(Ga[d][a][c]*H[d][b]+Ga[d][a][b]*H[c][d] for d in N4)) for a in N4 for c in N4 if gi[a][c].c) for b in N4]
        ok &= all(z.at() == 0 for z in Dv)
    print('part 4  wave operator at the horizon, changes of mass and spin, control recognised:', ok); return ok

def transmission(l, spin, om, c3=None, step=0.5, far=1.0):    # |t_l(om)|^2 for f'' + (om^2 - V) f = 0, V = (1-2/r)(L/r^2 + 2(1-spin^2)/r^3)
    L = l*(l+1); c = 2*(1-spin*spin) if c3 is None else c3
    # regular solution at the horizon: exp(-i om y) chi(r), chi = sum a_k (r-2)^k; the equation times r^3:
    a = [1.0+0j]; i2 = 2j*om                                              # (r^3-2r^2) chi'' + (2r - i2 r^3) chi' - (L r + c) chi = 0
    for k in range(80):
        g = lambda j: a[j] if 0 <= j < len(a) else 0
        s = 4*k*(k-1)*g(k)+(k-1)*(k-2)*g(k-1) + (2-12*i2)*k*g(k) - i2*(6*(k-1)*g(k-1)+(k-2)*g(k-2)) - L*(2*g(k)+g(k-1)) - c*g(k)
        a.append(-s/((k+1)*(4*k+4-8*i2)))
    x = 1.0; chi = sum(z*x**k for k, z in enumerate(a)); dchi = sum(k*z*x**(k-1) for k, z in enumerate(a) if k)
    r = 3.0; f = 1-2/r; u, p = chi, -1j*om*chi+f*dchi; R = far*max(25.0, 4.0*L)/om
    def rhs(r, u, p): f = 1-2/r; return p/f, ((L+c/r)/(r*r)-om*om/f)*u
    while r < R:
        h = min(0.02*step*r, 0.06*step/om, R-r)
        if h < 1e-9: break
        k1 = rhs(r, u, p); k2 = rhs(r+h/2, u+h/2*k1[0], p+h/2*k1[1]); k3 = rhs(r+h/2, u+h/2*k2[0], p+h/2*k2[1]); k4 = rhs(r+h, u+h*k3[0], p+h*k3[1])
        u += h/6*(k1[0]+2*k2[0]+2*k3[0]+k4[0]); p += h/6*(k1[1]+2*k2[1]+2*k3[1]+k4[1]); r += h
    b = [1.0+0j]                                                          # exp(-i om y) (1 + b_1/r + ...) for large r
    for n in range(1, 13): b.append((-((n-1)*n-L)*b[n-1]+((2*(n-2)*n+c)*b[n-2] if n > 1 else 0))/(i2*n))
    g = sum(z*r**-n for n, z in enumerate(b)); dg = sum(-n*z*r**(-n-1) for n, z in enumerate(b)); q = -1j*om*g+(1-2/r)*dg
    det_ = g*q.conjugate()-q*g.conjugate(); ain = (u*q.conjugate()-p*g.conjugate())/det_; aout = (g*p-q*u)/det_
    return 1/abs(ain)**2, abs(abs(ain)**2-abs(aout)**2-1)/abs(ain)**2
def gauss(n):
    out = []
    for i in range(n):
        x = math.cos(math.pi*(i+0.75)/(n+0.5))
        for _ in range(50):
            p, q = 1.0, x
            for k in range(1, n): p, q = q, ((2*k+1)*x*q-k*p)/(k+1)
            d = n*(x*q-p)/(x*x-1); x -= q/d
        out.append((x, 2/((1-x*x)*d*d)))
    return out
def rate(spin, lmin, lmax, nodes, kappa=8*math.pi, c3=None, cut=1.2, step=0.5, far=1.0):
    tot = err = 0.0
    for x, w in nodes:
        om = cut/2*(x+1)
        for l in range(lmin, lmax+1):
            G, e = transmission(l, spin, om, c3, step, far); err = max(err, e); tot += cut/2*w*(2*l+1)/(2*math.pi)*om*G/math.expm1(kappa*om)
    return tot*(1 if spin == 0 else 2), err
def part5():
    # Convergence: two computations that differ in everything (step, matching radius, highest frequency, number of nodes, highest l)
    # must agree to 5e-6. (With 36 nodes the rate of the gravitational waves is wrong by 4e-5.)
    # Comparison: agreement with the numbers of Page (2013) to 3e-4; he estimates their accuracy as four or five digits.
    n1, n2 = gauss(48), gauss(64); ok = True
    for spin, name, lmin, ref in ((2, 'gravitational waves', 2, 3.836e-6), (1, 'light', 1, 3.3638e-5)):
        a, ea = rate(spin, lmin, lmin+4, n1); b, eb = rate(spin, lmin, lmin+5, n2, cut=1.5, step=0.25, far=1.5)
        good = abs(a/b-1) < 5e-6 and max(ea, eb) < 1e-6 and abs(b/ref-1) < 3e-4; ok &= good
        print('part 5  %-20s %.6e and, refined, %.6e   difference %.0e' % (name, a, b, abs(a/b-1)))
        print('        %-20s Page (2013): %.4e, relative difference %.1e   error of the conserved current %.0e, %.0e' % ('', ref, abs(b/ref-1), ea, eb))
    a = rate(2, 2, 6, n1, c3=0.0)[0]; b = rate(2, 2, 6, n1, kappa=4*math.pi)[0]
    print('        controls: wrong potential %.3e, wrong temperature %.3e' % (a, b)); ok &= min(abs(a/3.836e-6-1), abs(b/3.836e-6-1)) > 0.05
    return ok

if __name__ == '__main__':
    todo = [part1, part2, part3, part4, part5]
    res = [p() for p in todo]
    print('RESULT ALL CHECKS PASSED' if all(res) else 'RESULT SOME CHECK FAILED'); sys.exit(0 if all(res) else 1)
