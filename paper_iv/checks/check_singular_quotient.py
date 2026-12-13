"""Run sage -python check_singular_quotient.py.
Compare the annihilator of the actual simultaneous restriction kernel
to a predicted ideal by two independent standard basis calculations.
Check the socle dimension separately by a module quotient.
Use the local ring at the origin over Q for the first cusp, Q(zeta_3)
for three graphs, and F_2521 for the remaining systems.
"""
from sage.all import GF, singular, cyclotomic_polynomial


def family(k, m, d, moved):
    h = m*(k-1)-1-d
    return ['y-x^%d'%m + (f'-x^{h}' if moved else '')] + [
        f'y-a^{i}*x^{m}' for i in range(1,k)]


def matrices(tag, k, branches, limit):
    if k >= 4:
        field = f'2521,(x,y),ds;number a={int(GF(2521).zeta(k))}'
        # No additional scalar is needed in the local ring after imap.
    elif k:
        field = f'(0,a),(x,y),ds;minpoly={str(cyclotomic_polynomial(k)).replace("x","a")}'
    else:
        field = '0,(x,y),ds' if tag == 'cusp' else '2521,(x,y),ds'
    factors = ['('+g+')' for g in branches]
    k = len(factors)
    # Take syzygies and presentations globally, then localize.
    # All modules are finitely presented and localization is flat.
    local_field = field.split(";number")[0]
    polyfield = field.replace(',ds', ',dp')
    code = [f'ring r{tag}={polyfield};', 'poly f='+'*'.join(factors)+';',
            'module boundaries=[f,0],[0,f],[diff(f,y),-diff(f,x)];']
    for i, g in enumerate(factors):
        code.append(f'poly g{i}={g};poly h{i}='+'*'.join(factors[:i]+factors[i+1:])+';')
    for n in range(1,limit+1):
        # (A,B) gives a class in the torsion differentials iff
        # A*f_x+B*f_y=C*f. For each deletion its restriction times
        # g^(n-1) must be a multiple of (h_y,-h_x) modulo h.
        M = f'b{n}'
        code += [f'matrix {M}[{1+2*k}][{3+3*k}];',
                 f'{M}[1,1]=diff(f,x);{M}[1,2]=diff(f,y);{M}[1,3]=-f;']
        for i in range(k):
            row, col = 2+2*i, 4+3*i
            code += [f'{M}[{row},1]=g{i}^{n-1};{M}[{row+1},2]=g{i}^{n-1};',
                     f'{M}[{row},{col}]=-diff(h{i},y);{M}[{row+1},{col}]=diff(h{i},x);',
                     f'{M}[{row},{col+1}]=h{i};{M}[{row+1},{col+2}]=h{i};']
        code += [f'matrix sy{n}=matrix(syz({M}));',
                 f'matrix cut{n}[2][ncols(sy{n})]=sy{n}[1..2,1..ncols(sy{n})];',
                 f'module ker{n}=module(cut{n});',
                 f'module rel{n}=modulo(ker{n},boundaries);',
                 f'ideal ann{n}=quotient(rel{n},freemodule(ncols(ker{n})));',
                 f'ideal point{n}=x,y; module sc{n}=quotient(rel{n},point{n});',
                 f'ring d{tag}zn{n}={local_field};poly f=imap(r{tag},f);',
                 ''.join(f'poly g{i}=imap(r{tag},g{i});' for i in range(k)),
                 f'module rel{n}=imap(r{tag},rel{n});ideal ann{n}=imap(r{tag},ann{n});',
                 f'module sc{n}=imap(r{tag},sc{n}); vdim(std(sc{n}));',
                 f'vdim(std(rel{n})); vdim(std(ann{n}));']
        # Compare ideals by the colengths of both and their sum.
        for e in (n,n+1,n+2):
            ideal = f'pred{n}e{e}'
            code += [f'ideal {ideal}=f,diff(f,x),diff(f,y),'+','.join(f'g{i}^{e}' for i in range(k))+';',
                     f'vdim(std({ideal}));']
        code += [f'vdim(std(ann{n}+pred{n}e{n+1}));setring r{tag};']
    data = list(map(int, singular.eval('\n'.join(code)).split()))
    assert len(data) == 7*limit
    lengths, small, large = [], 0, 0
    for n in range(1,limit+1):
        sat, length, ann, lo, right, hi, both = data[7*(n-1):7*n]
        assert length - sat == 1, (tag,n,data)
        assert length == ann == right == both and length >= 0, (tag,n,data)
        lengths.append(length)
        small += lo != length
        large += hi != length
    print(f'{tag}: lengths {lengths}; wrong exponents detected {small}, {large}')
    return lengths


if __name__ == '__main__':
    for k, m, d in [(3,3,1),(3,4,2),(4,3,1),(5,3,1)]:
        L = 2*k-2
        v, w = [matrices(f'graphs{k}m{m}v{a}',k,family(k,m,d,a),L) for a in (0,1)]
        assert [i-j for i,j in zip(v,w)] == [0]*(2*k-4)+[d,d]
    for tag, branches in [
        ('cusp', ['y^2-x^3','y','x']),
        ('tangent', ['y^2-x^5','y-x^2','y+x^3']),
        ('twoCusps', ['y^2-x^3','y^3-x^4','x-y']),
        ('four', ['y^2-x^3-x^4','y','x','y-x^2'])]:
        L = matrices(tag,0,branches,7)
        assert L[0] < L[-1] and L == sorted(L)
    print('PASS: all simultaneous kernel lengths and annihilator ideals agree with the power n+1. Every socle has dimension one.')
