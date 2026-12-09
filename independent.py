"""Coarea production versus exact energy-conserving Ornstein-Uhlenbeck evolution."""
import math
import numpy as np
from scipy.optimize import brentq
from numpy.polynomial.legendre import leggauss

NU = 0.3
THETA = 1.09
NODES, WEIGHTS = leggauss(220)


def quantities(t):
    mean = math.exp(-NU*t)
    variance = THETA-mean**2
    norm = 1/(2*math.sqrt(2*math.pi*variance))
    def density(v):
        return norm*(math.exp(-(v-mean)**2/(2*variance))+math.exp(-(v+mean)**2/(2*variance)))
    def gradient(v):
        return -norm/variance*((v-mean)*math.exp(-(v-mean)**2/(2*variance))+
                               (v+mean)*math.exp(-(v+mean)**2/(2*variance)))
    peak = brentq(gradient,1e-10,mean*1.01) if mean**2>variance else 0.
    cuts = [0,density(0),density(peak)] if peak else [0,density(0)]
    eg,source,casimir,loss = 0.,0.,0.,0.
    for low,high in zip(cuts,cuts[1:]):
        for z,w in zip(NODES,WEIGHTS):
            a = (z+1)*math.pi/4
            eta = low+(high-low)*math.sin(a)**2
            weight = w*math.pi/4*(high-low)*math.sin(2*a)
            outer=brentq(lambda v:density(v)-eta,peak,14,xtol=1e-14)
            inner=brentq(lambda v:density(v)-eta,0,peak,xtol=1e-14) if eta>density(0) else 0
            slopes=[abs(gradient(outer))]
            if inner:
                slopes.append(abs(gradient(inner)))
            length=2*(outer-inner)
            rho=2*sum(1/s for s in slopes)
            q=2*NU*THETA*sum(slopes)
            eg+=weight*length**3/24
            source+=weight*length*rho*q/4
            casimir+=weight*2*eta*length
            loss+=weight*q
    return eg,source-2*NU*eg,casimir,NU*casimir-2*loss


if __name__=="__main__":
    for t in (0.05,0.3,0.7,1.5,2.0):
        eg,prod,cas,cdot=quantities(t)
        dt=1e-4
        plus,minus=quantities(t+dt),quantities(t-dt)
        d=(plus[0]-minus[0])/(2*dt)
        dc=(plus[2]-minus[2])/(2*dt)
        assert abs(prod-d)<4e-7 and abs(cdot-dc)<4e-7
        print(f"t={t:.2f} EG={eg:.8f} prod={prod:.8f} finite_diff={d:.8f} C2_rate={cdot:.8f}")
    # Once the homogeneous profile is centered monotone, its own Gardner state
    # follows the shape changes and keeps the entirety of the kinetic energy.
    assert abs(quantities(2)[0]-THETA/2)<1e-8
