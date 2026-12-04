"""Symbolic derivative "assembly" for the parametric bicop families.

This is the family-independent derivative calculus of the BB/Tawn derivation
note (``bb_tawn_analytic_derivatives.tex``), ported to sympy. It is used only at
code-generation time (see ``generate.py``): each requested derivative selector is
expanded symbolically in terms of the generator/Pickands derivatives, with the
copula value ``w = C(u, v)`` kept as a free runtime symbol, then CSE'd and
emitted as a fast C++ closed form. Nothing here ships in the library.

Coordinate indices ``xi``: 0=u, 1=v, 2=theta, 3=delta.
"""
import sympy as sp

th, de = sp.symbols('theta delta', positive=True)
u, v, w, z = sp.symbols('u v w z', positive=True)


def archimedean(phi_of_z):
    """Assembly for a strict Archimedean copula with generator ``phi_of_z``.

    Returns a dict of callables ``c_d1(xi)``, ``c_d2(xi, xj)``, ``h1_d1(xi)``,
    ``h1_d2(xi, xj)``, ``logc_d1(xi)``, ``logc_d2(xi, xj)`` giving the requested
    derivative as a sympy expression in (u, v, w, theta, delta).
    """
    dcache = {}

    def dz(a, b, c):
        key = (a, b, c)
        if key not in dcache:
            dcache[key] = sp.diff(phi_of_z, z, a, th, b, de, c)
        return dcache[key]

    def P(pt, a, b, c):
        return dz(a, b, c).subs(z, pt)

    def phi_field(pt):
        return dict(fz=P(pt, 1, 0, 0), fzz=P(pt, 2, 0, 0), fth=P(pt, 0, 1, 0),
                    fde=P(pt, 0, 0, 1), fzth=P(pt, 1, 1, 0), fzde=P(pt, 1, 0, 1),
                    fthth=P(pt, 0, 2, 0), fthde=P(pt, 0, 1, 1), fdede=P(pt, 0, 0, 2))

    def G_field(pt):
        g, r, zzz = P(pt, 1, 0, 0), P(pt, 2, 0, 0), P(pt, 3, 0, 0)
        zth, zde = P(pt, 1, 1, 0), P(pt, 1, 0, 1)
        zzth, zzde = P(pt, 2, 1, 0), P(pt, 2, 0, 1)
        zthth, zthde, zdede = P(pt, 1, 2, 0), P(pt, 1, 1, 1), P(pt, 1, 0, 2)
        return dict(fz=r / g, fzz=zzz / g - (r / g)**2, fth=zth / g, fde=zde / g,
                    fzth=zzth / g - r * zth / g**2, fzde=zzde / g - r * zde / g**2,
                    fthth=zthth / g - zth**2 / g**2, fthde=zthde / g - zth * zde / g**2,
                    fdede=zdede / g - zde**2 / g**2)

    def R_field(pt):
        r, zzz, zzzz = P(pt, 2, 0, 0), P(pt, 3, 0, 0), P(pt, 4, 0, 0)
        zzth, zzde = P(pt, 2, 1, 0), P(pt, 2, 0, 1)
        zzzth, zzzde = P(pt, 3, 1, 0), P(pt, 3, 0, 1)
        zzthth, zzthde, zzdede = P(pt, 2, 2, 0), P(pt, 2, 1, 1), P(pt, 2, 0, 2)
        return dict(fz=zzz / r, fzz=zzzz / r - (zzz / r)**2, fth=zzth / r, fde=zzde / r,
                    fzth=zzzth / r - zzz * zzth / r**2, fzde=zzzde / r - zzz * zzde / r**2,
                    fthth=zzthth / r - zzth**2 / r**2, fthde=zzthde / r - zzth * zzde / r**2,
                    fdede=zzdede / r - zzde**2 / r**2)

    def eth(xi): return 1 if xi == 2 else 0
    def ede(xi): return 1 if xi == 3 else 0
    def Ti(F, zi, xi): return F['fz'] * zi + F['fth'] * eth(xi) + F['fde'] * ede(xi)

    def Tij(F, zi, zj, zij, xi, xj):
        return (F['fzz'] * zi * zj + F['fz'] * zij
                + F['fzth'] * (zi * eth(xj) + zj * eth(xi))
                + F['fzde'] * (zi * ede(xj) + zj * ede(xi)) + F['fthth'] * eth(xi) * eth(xj)
                + F['fthde'] * (eth(xi) * ede(xj) + eth(xj) * ede(xi)) + F['fdede'] * ede(xi) * ede(xj))

    PHu, PHv, PHw = phi_field(u), phi_field(v), phi_field(w)
    Gu, Gv, Gw, Rw = G_field(u), G_field(v), G_field(w), R_field(w)
    gw = P(w, 1, 0, 0)

    def zu(xi): return 1 if xi == 0 else 0
    def zv(xi): return 1 if xi == 1 else 0

    def w_i(xi):
        num = Ti(PHu, zu(xi), xi) + Ti(PHv, zv(xi), xi) - (P(w, 0, 1, 0) * eth(xi) + P(w, 0, 0, 1) * ede(xi))
        return num / gw

    def w_ij(xi, xj, wi, wj):
        Tu = Tij(PHu, zu(xi), zu(xj), 0, xi, xj)
        Tv = Tij(PHv, zv(xi), zv(xj), 0, xi, xj)
        Rij = (PHw['fzz'] * wi * wj + PHw['fzth'] * (wi * eth(xj) + wj * eth(xi))
               + PHw['fzde'] * (wi * ede(xj) + wj * ede(xi)) + PHw['fthth'] * eth(xi) * eth(xj)
               + PHw['fthde'] * (eth(xi) * ede(xj) + eth(xj) * ede(xi)) + PHw['fdede'] * ede(xi) * ede(xj))
        return (Tu + Tv - Rij) / gw

    def Li(xi):
        wi = w_i(xi)
        return Ti(Gu, zu(xi), xi) + Ti(Gv, zv(xi), xi) + Ti(Rw, wi, xi) - 3 * Ti(Gw, wi, xi)

    def H1i(xi):
        wi = w_i(xi)
        return Ti(Gu, zu(xi), xi) - Ti(Gw, wi, xi)

    def Lij(xi, xj):
        wi, wj = w_i(xi), w_i(xj)
        wij = w_ij(xi, xj, wi, wj)
        return (Tij(Gu, zu(xi), zu(xj), 0, xi, xj) + Tij(Gv, zv(xi), zv(xj), 0, xi, xj)
                + Tij(Rw, wi, wj, wij, xi, xj) - 3 * Tij(Gw, wi, wj, wij, xi, xj))

    def H1ij(xi, xj):
        wi, wj = w_i(xi), w_i(xj)
        wij = w_ij(xi, xj, wi, wj)
        return Tij(Gu, zu(xi), zu(xj), 0, xi, xj) - Tij(Gw, wi, wj, wij, xi, xj)

    cval = -PHu['fz'] * PHv['fz'] * PHw['fzz'] / gw**3
    h1val = PHu['fz'] / gw
    return dict(
        vars=(u, v, w, th, de),
        c_d1=lambda xi: cval * Li(xi),
        c_d2=lambda xi, xj: cval * (Lij(xi, xj) + Li(xi) * Li(xj)),
        h1_d1=lambda xi: h1val * H1i(xi),
        h1_d2=lambda xi, xj: h1val * (H1ij(xi, xj) + H1i(xi) * H1i(xj)),
        logc_d1=lambda xi: Li(xi),
        logc_d2=lambda xi, xj: Lij(xi, xj),
    )
