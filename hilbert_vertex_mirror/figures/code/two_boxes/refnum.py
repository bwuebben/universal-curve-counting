"""
Numerical layer (mpmath) on top of refcore.py: F^{zf}, F^{af}, box products, theta functions.
Run scripts that import this with  sage -python.
"""
import mpmath as mp
from refcore import boxes, arm_leg, rpps, mp_field, v_term


def phi(x, q):
    return mp.qp(x, q)


def that(x, q):
    """theta-hat(x) = phi(x) phi(q/x)"""
    return mp.qp(x, q) * mp.qp(q / x, q)


def box_product(lam, y, hbar, q):
    """Pi_lambda(y; hbar) = prod_box xi(q/hbar, y^h hbar^-l),  xi(b, w) = phi(b w)/phi(w)."""
    r = mp.mpc(1)
    for (l, a) in arm_leg(lam):
        w = y ** (l + a + 1) * hbar ** (-l)
        r *= phi(q / hbar * w, q) / phi(w, q)
    return r


def vertex_coeff_list(lam, y, hbar, q, D):
    """c_0..c_D of V_lambda(z) at t1 = y/hbar, t2 = 1/y."""
    F = mp_field(y / hbar, 1 / y, q)
    c = [mp.mpc(0)] * (D + 1)
    for d in rpps(lam, D):
        c[sum(d)] += v_term(F, lam, d)
    return c


def polyval(c, z):
    r = mp.mpc(0)
    for a in reversed(c):
        r = r * z + a
    return r


def Fzf(lam, z, y, hbar, q, D, return_tail=False):
    c = vertex_coeff_list(lam, y, hbar, q, D)
    val = box_product(lam, y, hbar, q) * polyval(c, z)
    if return_tail:
        tail = max(abs(c[m] * z ** m) for m in range(D - 3, D + 1))
        return val, tail
    return val


def Faf(lam, z, y, hbar, q, D, return_tail=False):
    """F^{af}(z, y; hbar) = F^{zf}(y, z; q/hbar): the same series at the exchanged parameters,
    summed in its own Kaehler variable y."""
    return Fzf(lam, y, z, q / hbar, q, D, return_tail)


def sigma_n2(z, y, hbar, q):
    """M_{(2),(1,1)} for two boxes:
       t1^{-1} Stab_{-C}(2)|_{(1,1)}(1/z) / (theta(t1) theta(t1/t2)),
       Stab_{-C}(2)|_{(1,1)}(zeta) = theta(1/hbar) theta(t1) theta(zeta t2) theta(zeta^2 t1^2)
                                      / (theta(zeta t1) theta(zeta^2/hbar))
    (two-point theta expression), rewritten with theta(x) = -x^{-1/2} that(x); the half-integer
    powers combine to the monomial (t1 t2)^{-1} = hbar:
       M = hbar that(1/hbar) that(t2/z) that(t1^2/z^2) / (that(t1/z) that(1/(hbar z^2)) that(t1/t2))."""
    t1 = y / hbar
    t2 = 1 / y
    return (hbar * that(1 / hbar, q) * that(t2 / z, q) * that(t1 ** 2 / z ** 2, q)
            / (that(t1 / z, q) * that(1 / (hbar * z ** 2), q) * that(t1 / t2, q)))


def theta_log(logx, q):
    """odd theta function theta(x) = (x^{1/2} - x^{-1/2}) phi(qx) phi(q/x), with the square root
    taken on the given logarithm of x."""
    x = mp.exp(logx)
    return (mp.exp(logx / 2) - mp.exp(-logx / 2)) * mp.qp(q * x, q) * mp.qp(q / x, q)


def sigma_n2_theta(z, y, hbar, q):
    """the same entry computed literally with odd theta functions on fixed logarithms."""
    lz, ly, lh = mp.log(z), mp.log(y), mp.log(hbar)
    lt1 = ly - lh
    lt2 = -ly
    lzeta = -lz
    th = lambda L: theta_log(L, q)
    stab = (th(-lh) * th(lt1) * th(lzeta + lt2) * th(2 * lzeta + 2 * lt1)
            / (th(lzeta + lt1) * th(2 * lzeta - lh)))
    return mp.exp(-lt1) * stab / (th(lt1) * th(lt1 - lt2))
