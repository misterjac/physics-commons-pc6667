"""Finite-volume layer geometry, with exact cell inertia and a density-only bound."""
from fractions import Fraction as F
from itertools import product


def measure(rows):
    nx,nv = len(rows),len(rows[0])
    centers = [F(2*i+1-nv,2) for i in range(nv)]
    levels = sorted({0,*[a for row in rows for a in row]})
    energy = sum(a*(v*v+F(1,12))/2 for row in rows for a,v in zip(row,centers))/nx
    total = [F(0)]*4
    for low,high in zip(levels,levels[1:]):
        lengths,flows,inertias = [],[],[]
        for row in rows:
            pts = [v for a,v in zip(row,centers) if a>=high]
            width = len(pts)
            lengths.append(width)
            flows.append(sum(pts)**2/F(2*width) if width else 0)
            inertias.append(sum((v*v+F(1,12))/2 for v in pts)-flows[-1]-F(width**3,24))
        mean = F(sum(lengths),nx)
        ground = mean**3/24
        hetero = sum((l-mean)**2*(l+2*mean) for l in lengths)/(24*nx)
        local = [ground,hetero,F(sum(flows),nx),F(sum(inertias),nx)]
        assert min(local)>=0
        total = [a+(high-low)*b for a,b in zip(total,local)]
    assert sum(total)==energy
    if levels[-1]:
        density = [sum(row) for row in rows]
        avg = F(sum(density),nx)
        mass_bound = sum(abs(n-avg)**3 for n in density)/(24*nx*levels[-1]**2)
        assert total[1]>=mass_bound
        current_bound = sum(sum(a*v for a,v in zip(row,centers))**2/(2*n)
                            for n,row in zip(density,rows) if n)/nx
        assert total[2]>=current_bound
    return total


def check_jumps():
    # Comoving superlevel volumes on intervals of width one third.
    # The first profile represents two disjoint beams of width 1/2.
    profiles = [(1, 1, 1), (F(3, 2), F(3, 2), 0), (2, F(1, 2), F(1, 2))]
    for start, end in product(profiles, repeat=2):
        assert sum(start) == sum(end) == 3
        sizes = [a*a + a*b + b*b for a, b in zip(start, end)] + [0]
        stop_difference = F(0)
        integral = F(0)
        for i, (a, b) in enumerate(zip(start, end)):
            stop_difference += F(b-a, 3)
            integral += stop_difference * (sizes[i] - sizes[i+1])
        delta = sum(F(b**3-a**3, 3) for a, b in zip(start, end))
        assert stop_difference == 0 and integral == delta


if __name__=="__main__":
    for state in product(range(3), repeat=6):
        measure([state[:3],state[3:]])
    print("729 exact two-position, three-velocity distributions: four-term identity and both moment bounds verified.")
    uniform = measure([[0,1,2,1,0]]*3)
    assert uniform[1:]==[0,0,0]
    test=measure([[2,0,0,0,2],[0,2,0,0,0],[1,1,1,0,0]])
    print("Nonuniform example (ground, width, centroid, shape):",*(str(x) for x in test))
    print("Uniform centered monotone example: zero available kinetic energy.")
    check_jumps()
    print("Finite-interval Gardner law: all nine ordered step-profile pairs agree exactly.")
