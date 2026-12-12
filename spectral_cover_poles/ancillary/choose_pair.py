# Choose the integer quartic through the six points and check basic data
# over Q: smoothness, h^0(L)=0, h^0(L^2)=2, h^0(L^3)=4, h^0(L^4 K^-1)=2.
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sage.all import QQ
from pair import find_quartic, Pair, PTS

f = find_quartic(seed=int(sys.argv[1]) if len(sys.argv) > 1 else 1)
print("f =", f)
P = Pair(QQ, f)
print("points:", PTS, " on C:", [P.faff(a, b) == 0 for a, b in PTS])
for name, d, k in [("H^0(L)   = conics, ord>=1", 2, 1),
                   ("H^0(L^2) = quartics, ord>=2", 4, 2),
                   ("H^0(L^3) = sextics, ord>=3", 6, 3),
                   ("H^0(L^4 K^-1) = septics, ord>=4", 7, 4),
                   ("H^0(K L) = cubics, ord>=1", 3, 1)]:
    print(name, " dim =", len(P.sections(d, [k] * 6)))
