"""Recompute cell minima from paired coordinate weights and normal poles.
This is a finite test of the diagram inequality, not a cohomology computation.
"""
from math import comb


def parts(n, maximum):
    if n == 0:
        yield ()
    for r in range(1,min(n,maximum)+1):
        for tail in parts(n-r,r):
            yield (r,)+tail


def check(diagram, g):
    n=sum(diagram)
    b=g-1
    # Before discarding the plane of translations. Its two coordinates
    # have scalar degree one, so have zero extra exterior cost.
    minimum=n-1
    equal=theta=missed=0
    for row,width in enumerate(diagram):
        for j in range(width):
            a=width-1-j
            leg=sum(l>j for l in diagram[row+1:])
            equal += a==leg
            theta += abs(a-leg)
            for x,y in ((a+1,-leg),(-a,leg+1)):
                weight=x+y
                contracts=(n+1)*weight+y
                assert contracts
                minimum += g*min(weight-1,0)
                if contracts<0:
                    minimum -= weight
                if weight==0 and contracts>0:
                    missed += 1
    assert minimum == equal-1-b*theta
    if len(diagram)>1 and diagram[0]>1:
        assert equal>=2 and theta<=comb(n-1,2)-1
        assert minimum >= 1-b*comb(n-1,2)+b
    return minimum,minimum+g*missed


if __name__=='__main__':
    assert check((2,2),2)==(-1,1)
    print("Square in genus two: true minimum -1, omitting the attracting zero gives 1.")
    count=0
    for n in range(2,19):
        for diagram in parts(n,n):
            for g in (2,3,5,9):
                check(diagram,g)
                count+=1
    print(count,"diagram and genus pairs checked through length 18.")
