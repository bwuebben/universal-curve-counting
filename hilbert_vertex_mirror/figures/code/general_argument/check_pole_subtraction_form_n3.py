"""Hilb^3 (and Hilb^2): the statement in the opposite-chamber form.

   F^af_lam = sum_mu  t1^{n(mu') - n(lam')}  Ltilde_{lam mu}(a; 1/z)  F^zf_mu ,
   Ltilde_{lam mu} = Stab_{-sigma}(lam)|_mu / Stab_{-sigma}(mu)|_mu   (chamber a -> infinity),

with Stab_{-sigma}(lam)|_mu (t1, t2; w) = Stab_sigma(lam')|_{mu'} (t2, t1; w)   [Smirnov, arXiv:2102.10726, Lemma 3]
and Stab_sigma = Smirnov's formula (arXiv:1804.08779, Theorem 4), evaluated at Kaehler parameter w = 1/z.
This is the right side of Aganagic-Okounkov's (105) up to a factor depending on lam only (Section 4 of the paper).

Entries with mu not dominated by lam vanish identically (support of the stable envelope); numerically they are
0/0 limits and come out as noise (printed), so they are set to zero in the test.

Uses the vertex and Smirnov's formula in ../three_boxes/hilbcore.py.
Controls: w = z; w = 1/(hbar z); no monomial; transposed labels.
Run: sage -python check_pole_subtraction_form_n3.py [2|3]
"""
import sys
import os
import mpmath as mp
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'three_boxes'))
from hilbcore import Vertex, boxprod, boxes, stab_restriction, Mono

mp.mp.dps = 50
EPS = mp.mpf('1e-28')


def nprime(lam):
    return sum(n - 1 for (m, n) in boxes(lam))


def transp(lam):
    return tuple(sum(1 for r in lam if r > j) for j in range(lam[0]))


def Lmat(lams, q, s, a, w):
    """L[(lam, mu)] = Stab_{-sigma}(lam)|_mu at Kaehler parameter w: Smirnov's formula with a -> 1/a, transposed labels"""
    Mono.L = {'a': -mp.log(a), 's': mp.log(s), 'z': mp.log(w)}
    return {(l, m): stab_restriction(transp(l), transp(m), q, EPS) for l in lams for m in lams}


def dominated(mu, lam):
    """mu <= lam in dominance order"""
    s = t = 0
    for i in range(max(len(mu), len(lam))):
        s += mu[i] if i < len(mu) else 0
        t += lam[i] if i < len(lam) else 0
        if s > t:
            return False
    return True


def run(lams, D, pts):
    VX = {l: Vertex(l, D) for l in lams}
    for (q, s, a, z) in pts:
        sp = mp.sqrt(q) / s
        hb = s * s
        t1 = a / s
        Fz = {l: boxprod(l, a, s, q) * VX[l](a, z, s, q) for l in lams}
        Fa = {l: boxprod(l, z / sp, sp, q) * VX[l](z / sp, a * s, sp, q) for l in lams}
        print(f'q={mp.nstr(q,3)} s={mp.nstr(s,4)} a={mp.nstr(a,4)} z={mp.nstr(z,4)}')

        def resid(w, mono=True, labelsT=False):
            L = Lmat(lams, q, s, a, w)
            out = []
            for l in lams:
                acc = 0
                for m in lams:
                    if not dominated(m, l):
                        continue
                    e = L[(l, m)] / L[(m, m)]
                    if labelsT:
                        e = L[(transp(l), transp(m))] / L[(transp(m), transp(m))]
                    acc += (t1**(nprime(m) - nprime(l)) if mono else 1) * e * Fz[m]
                out.append(abs(acc - Fa[l]) / abs(Fa[l]))
            return [mp.nstr(x, 3) for x in out]
        L = Lmat(lams, q, s, a, 1 / z)
        print('   noise: entries of Ltilde with mu not dominated by lam (vanish identically):',
              mp.nstr(max(abs(L[(l, m)] / L[(m, m)]) for l in lams for m in lams if not dominated(m, l)), 3))
        print('   claim, w = 1/z                 :', resid(1 / z))
        print('   control w = z                  :', resid(z))
        print('   control w = 1/(hbar z)         :', resid(1 / (hb * z)))
        print('   control no monomial            :', resid(1 / z, mono=False))
        print('   control transposed labels      :', resid(1 / z, labelsT=True))
        print('   size |Fa-Fz|/|Fa|              :', [mp.nstr(abs(Fa[l] - Fz[l]) / abs(Fa[l]), 3) for l in lams])


if __name__ == '__main__':
    pts = [(mp.mpf('0.3'), mp.mpf('0.8') * mp.expj(0.5), mp.mpf('0.15') * mp.expj(0.7), mp.mpf('0.12') * mp.expj(-0.3)),
           (mp.mpf('0.45'), mp.mpf('1.2') * mp.expj(-0.6), mp.mpf('0.08') * mp.expj(1.3), mp.mpf('0.13') * mp.expj(0.4)),
           (mp.mpf('0.4') * mp.expj(0.5), mp.mpf('0.9') * mp.expj(0.2), mp.mpf('0.09') * mp.expj(1.0), mp.mpf('0.15') * mp.expj(-1.1))]
    which = sys.argv[1] if len(sys.argv) > 1 else '3'
    if which == '2':
        run([(2,), (1, 1)], 50, pts)
    else:
        run([(3,), (2, 1), (1, 1, 1)], 42, pts)
