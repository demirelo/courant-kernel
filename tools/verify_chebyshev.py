"""Verify diagnostics against the exact five-tap recurrence of the stored rows."""
import argparse
from fractions import Fraction as F
from pathlib import Path

import numpy as np

if __package__:
    from .verify_krylov import encode, precision, check
else:
    from verify_krylov import encode, precision, check


def walk(c):
    """Counts over denominator 2**k. Absorb transitions past the upper edge."""
    nxt = [0]*len(c)
    nxt[1] = 2*c[0]
    for j in range(1,len(c)):
        nxt[j-1] += c[j]
        if j+1<len(c):
            nxt[j+1] += c[j]
    return nxt


def verify(rows,initial,output,steps,basis,mean,tolerance):
    if type(steps) is not int or not 1 <= steps <= 512:
        raise ValueError("step count")
    m = len(basis)-2
    if not 1<=m<=64 or basis.shape!=(m+2,*initial.shape) or basis.dtype!=np.float64:
        raise ValueError("basis layout")
    if not np.isfinite(basis).all() or type(mean) is not float or not np.isfinite(mean):
        raise ValueError("mean or basis")
    replay = check(rows,initial,output,steps,tolerance)
    wb = precision(rows)
    sb = max(80,precision(basis),precision(initial),precision(output),precision(np.array(mean)))
    wd,sd = 1<<wb,1<<sb
    W = encode(rows,wb)
    B = encode(basis,sb)
    b = int(F(mean)*sd)
    sums = W.sum(axis=2)
    rho = F(int(sums.max()),wd)
    delta = F(int(abs(sums-wd).max()),wd)
    norm = lambda a: F(int(abs(a).max()),sd)
    def charge(count,size):
        return count*(size/F(2**52)+F(1,2**1074))
    Q = encode(initial,sb)
    err = norm(Q-b-B[0])
    if err>charge(4,norm(Q)+abs(F(mean))):
        raise ValueError("centering error")
    defects = []
    for j in range(m+1):
        x = B[j]
        ax = W[:,:,0]*x
        for i,(shift,axis) in enumerate(((-1,1),(1,1),(-1,0),(1,0)),1):
            ax += W[:,:,i]*np.roll(x,shift,axis)
        r = B[j+1]*wd-ax if j==0 else (B[j+1]+B[j-1])*wd-2*ax
        size = rho*norm(x) if j==0 else 2*rho*norm(x)+norm(B[j-1])
        defect = norm(r)/wd
        if defect>charge(32,size):
            raise ValueError(f"basis defect at degree {j}")
        defects.append(defect if j==0 else defect/2)
    edge = norm(B[-1])/2
    c = [1]+[0]*m
    for k in range(steps):
        local = c[m]*edge + sum(x*y for x,y in zip(c,defects,strict=True))
        err = rho*err+local/(1<<k)+abs(F(mean))*delta
        c = walk(c)
    final = (encode(output,sb)-b)*(1<<steps)
    for j,z in enumerate(c):
        if z:
            final -= z*B[j]
    reconstruction = norm(final)/(1<<steps)
    M = norm(B)
    if reconstruction>charge(4*steps,M)+charge(4*m+12,abs(F(mean))+2*M):
        raise ValueError("final accumulation")
    err += reconstruction
    if err>F(tolerance):
        raise ValueError("residual budget exceeds tolerance")
    return err,replay


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("record",type=Path)
    p.add_argument("--tolerance",required=True)
    args=p.parse_args()
    with np.load(args.record,allow_pickle=False) as d:
        bound,replay=verify(d["rows"],d["initial"],d["output"],d["steps"].item(),
                            d["basis"],d["mean"].item(),args.tolerance)
    for name,value in [("trajectory",bound),("independent replay",replay)]:
        print(name,"upper bound, rounded up to units of 1e-18", -((-value*10**18)//1))
