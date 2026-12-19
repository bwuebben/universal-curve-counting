"""
Theorem 1.1 for two boxes.

  F^{af}_{(1,1)} = F^{zf}_{(1,1)},      F^{af}_{(2)} = F^{zf}_{(2)} + M_{(2),(1,1)} F^{zf}_{(1,1)},
  M_{(2),(1,1)} = t1^{-1} Stab_{-C}(2)|_{(1,1)}(1/z) / Theta(N^+_{(1,1)}).

Vertex series: printed product of Dinkins-Smirnov 4.4 (refcore.v_term), summed over reverse plane
partitions d1 <= d2.  The stable envelope for two points is evaluated by the explicit
theta expression in refnum.sigma_n2.

Parts:
  A  the identity at three parameter points, with controls
  B  quasi-periods (M1), (M1z) of M_{(2),(1,1)};  M(P) M(kappa P) = 1
  C  pole cancellation at poles y^2 = hbar q^k of F^{zf}_{(2)}  (k odd: the "general case" of [AO, 6.4.10])
  D  the asymptotic lemma along y0 q^k
Run:  sage -python check_two.py
"""
import mpmath as mp
from refnum import Fzf, Faf, sigma_n2, sigma_n2_theta, vertex_coeff_list, box_product, polyval

mp.mp.dps = 50
L2, L11 = (2,), (1, 1)

points = [
    ("P1", dict(q=mp.mpf('0.31'), hbar=mp.mpc('0.55', '0.40'), z=mp.mpc('0.11', '-0.07'), y=mp.mpc('0.09', '0.13'))),
    ("P2", dict(q=mp.mpf('0.24') * mp.expj(0.7), hbar=mp.mpf('1.7') * mp.expj(-1.1),
                z=mp.mpf('0.08') * mp.expj(2.1), y=mp.mpf('0.15') * mp.expj(-0.4))),
    ("P3", dict(q=mp.mpc('-0.35', '0.2'), hbar=mp.mpf('0.45') * mp.expj(2.2), z=mp.mpf('0.17'), y=mp.mpc(0, '-0.12'))),
]
D = 75


def n(x):
    return mp.nstr(abs(x), 3)


print("=== A. Theorem 1.1 for n = 2  (50 digits, series to degree %d)" % D)
for name, P in points:
    q, hbar, z, y = P['q'], P['hbar'], P['z'], P['y']
    zf2, t1 = Fzf(L2, z, y, hbar, q, D, True)
    zf11, t2 = Fzf(L11, z, y, hbar, q, D, True)
    af2, t3 = Faf(L2, z, y, hbar, q, D, True)
    af11, t4 = Faf(L11, z, y, hbar, q, D, True)
    s = sigma_n2(z, y, hbar, q)
    s_th = sigma_n2_theta(z, y, hbar, q)
    corr = s * zf11
    print("-- %s: q=%s hbar=%s z=%s y=%s" % (name, mp.nstr(q, 5), mp.nstr(hbar, 5), mp.nstr(z, 5), mp.nstr(y, 5)))
    print("   last terms of the four series: %s %s %s %s" % (n(t1), n(t2), n(t3), n(t4)))
    print("   |M (theta-hat form) - M (odd theta on logarithms)| / |M| = %s" % n((s - s_th) / s))
    print("   size of the correction |M F^zf_(1,1)| / |F^zf_(2)|      = %s" % n(corr / zf2))
    print("   row (1,1):  |F^af - F^zf| / |F^zf|                      = %s" % n((af11 - zf11) / zf11))
    print("   row (2):    |F^af - F^zf - M F^zf_(1,1)| / |M F^zf_(1,1)| = %s" % n((af2 - zf2 - corr) / corr))
    ctrl = [
        ("no correction (M = 0)", 0),
        ("Kaehler parameter z in place of 1/z", sigma_n2(1 / z, y, hbar, q)),
        ("Kaehler parameter 1/(hbar z)", sigma_n2(hbar * z, y, hbar, q)),
        ("Kaehler parameter q/z", sigma_n2(z / q, y, hbar, q)),
        ("without the monomial t1^(n(mu')-n(lam'))", s * (y / hbar)),
        ("sign of M reversed", -s),
        ("equivariant variable inverted in M (other chamber)", sigma_n2(z, 1 / y, hbar, q)),
    ]
    for label, sc in ctrl:
        print("   control, %-50s: %s" % (label, n((af2 - zf2 - sc * zf11) / corr)))
    print("   control, labels transposed: |F^af_(1,1) - F^zf_(1,1) - M F^zf_(2)| / |M F^zf_(2)| = %s"
          % n((af11 - zf11 - s * zf2) / (s * zf2)))

print()
print("=== B. quasi-periods of M_{(2),(1,1)} and self-duality")
for name, P in points:
    q, hbar, z, y = P['q'], P['hbar'], P['z'], P['y']
    s = sigma_n2(z, y, hbar, q)
    m1 = sigma_n2(z, q * y, hbar, q) / s
    m1z = sigma_n2(q * z, y, hbar, q) / s
    # L'_mu / L'_lam with lam = (2), mu = (1,1):  L' = z^delta (q/hbar)^{n(lam')}:  z / (z^-1 q/hbar) = z^2 hbar/q
    # L_mu / L_lam = y / (hbar/y) = y^2/hbar
    print("-- %s: (M1)  |M(z,qy)/M(z,y) - z^2 hbar/q| = %s ;  (M1z) |M(qz,y)/M(z,y) - y^2/hbar| = %s"
          % (name, n(m1 - z ** 2 * hbar / q), n(m1z - y ** 2 / hbar)))
    sk = sigma_n2(y, z, q / hbar, q)             # M at kappa P
    print("      M(P) M(kappa P) = 1  <=>  M(P) + M(kappa P) = 0 :  |sum|/|M| = %s   (control M(P) - M(kappa P): %s)"
          % (n((s + sk) / s), n((s - sk) / s)))

print()
print("=== C. pole cancellation in G_(2) = F^zf_(2) + M F^zf_(1,1) at y^2 = hbar q^k  (point P1, 60 digits)")
mp.mp.dps = 60
q, hbar, z = points[0][1]['q'], points[0][1]['hbar'], points[0][1]['z']
for k in [1, 2, 3, 4]:
    for sgn in [1, -1]:
        yp = sgn * mp.sqrt(hbar * q ** k)
        line = []
        vals = []
        for dl in ['1e-8', '1e-16']:
            dl = mp.mpf(dl)
            y = yp * (1 + dl)
            a = Fzf(L2, z, y, hbar, q, 60)
            b = sigma_n2(z, y, hbar, q) * Fzf(L11, z, y, hbar, q, 60)
            line.append("delta=%s: |delta F^zf_(2)|=%s, |rho-1|=%s" % (mp.nstr(dl, 2), n(dl * a), n(-b / a - 1)))
            vals.append(a + b)
        print("   k=%d sign %+d : %s ; G_(2) = %s, change %s"
              % (k, sgn, " ; ".join(line), mp.nstr(vals[1], 8), n(vals[1] - vals[0])))
mp.mp.dps = 50

print()
print("=== D. the asymptotic lemma: E_J(k) = |F^zf(z, y_k) - sum_{j<J} f_j(z) y_k^j| / |y_k|^J,  y_k = y0 q^k")
q, hbar = mp.mpf('0.3'), mp.mpc('0.6', '0.3')
y0 = mp.mpc('0.21', '0.17')
for z in [mp.mpf('0.1'), mp.mpf('0.02')]:
    thr = mp.log(abs(z ** 2 * hbar / q)) / mp.log(abs(q))
    print("-- z = %s ;  |z^2 hbar/q| = |q|^J*  with  J* = %s" % (mp.nstr(z, 3), mp.nstr(thr, 5)))
    for lam in [L2, L11]:
        # Taylor coefficients f_j(z) of F^{af}_lam in y:  Pi_lam(z; q/hbar) * c_j(z; q/hbar)
        cj = vertex_coeff_list(lam, z, q / hbar, q, 12)
        pref = box_product(lam, z, q / hbar, q)
        f = [pref * c for c in cj]
        rows = []
        for k in range(0, 7):
            yk = y0 * q ** k
            val = Fzf(lam, z, yk, hbar, q, 60)
            rows.append([abs(val - polyval(f[:J], yk)) / abs(yk) ** J for J in range(1, 8)])
        for J in range(1, 8):
            print("   lambda=%-6s J=%d : E_J(k), k=0..6 : %s"
                  % (str(lam), J, " ".join(mp.nstr(r[J - 1], 3) for r in rows)))
    # decay of the difference of the two resummations
    prev = None
    rat = []
    for k in range(0, 6):
        yk = y0 * q ** k
        dif = Fzf(L2, z, yk, hbar, q, 60) - Faf(L2, z, yk, hbar, q, 60)
        if prev is not None:
            rat.append(dif / prev)
        prev = dif
    print("   ratios (F^zf_(2) - F^af_(2))(y_{k+1}) / (..)(y_k): %s ;  z^2 hbar/q = %s"
          % (" ".join(mp.nstr(r, 6) for r in rat), mp.nstr(z ** 2 * hbar / q, 6)))
