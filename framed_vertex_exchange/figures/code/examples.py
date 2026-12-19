"""Opening table, mixed coefficient and a finite comparison at small ranks."""
from quivers import P, pair, core, tuples, diffs

rows = [((2,), ()), ((1,1), ()), ((1,), (1,)), ((), (2,)), ((), (1,1))]
assert [core(x) for x in rows] == [(3,1),(1,1,1,1),(2,2),(4,),(2,1,1)]
for s,c in [(4,9),(25,49)]:
    p=s*c
    u,v=pair(rows[2],s,c,(2,2,2))
    mixed=((1-s)*(1-c)*pow(1-p,-2,P)*(p+pow(p*c,-1,P)))%P
    assert u[1,0,1] == v[1,0,1] == mixed
    assert u[0,0,1] == v[0,0,1] == (1-c)*pow(1-p,-1,P)%P
    print('s, c, xy1 coefficient mod',P,':',s,c,mixed)
    for r,charge,limit in [(1,5,3),(2,4,2),(3,3,2),(4,3,1)]:
        count = 0
        for m in range(charge+1):
            for shapes in tuples(r,m):
                f,g = pair(shapes,s,c,(limit,)*(r+1))
                assert not diffs(f,g), (shapes,diffs(f,g)[:2])
                count+=1
        print('rank',r,'charges 0 through',charge,'tuples',count,'bound per variable',limit)
