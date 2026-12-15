"""Bound an output against the exact recurrence of supplied binary64 rows."""
import argparse
from fractions import Fraction
from pathlib import Path

import numpy as np


def encode(a, bits):
    # Convert without rounding. Never scale the inputs in floating point.
    def exact(x):
        n,d = float(x).as_integer_ratio()
        return n << (bits-(d.bit_length()-1))
    return np.fromiter((exact(x) for x in a.flat),dtype=object,count=a.size).reshape(a.shape)


def precision(a):
    return max(float(x).as_integer_ratio()[1].bit_length()-1 for x in a.flat)


def enclose(rows, initial, output, steps):
    """Use exact integer products and an upward-rounded residual recurrence."""
    if type(steps) is not int or steps<0:
        raise ValueError("expected a natural step count")
    if initial.ndim!=2 or initial.shape[0]!=initial.shape[1] or len(initial)<3 or (
            output.shape!=initial.shape or rows.shape!=initial.shape+(5,)):
        raise ValueError("expected two N by N fields and five weights per cell")
    if any(a.dtype!=np.float64 or not np.isfinite(a).all() for a in (rows,initial,output)):
        raise ValueError("expected finite binary64 data")
    if np.any(rows<0):
        raise ValueError("negative stencil entry")
    wb = precision(rows)
    sb = max(80,precision(initial),precision(output))
    weights = encode(rows,wb)
    den = 1 << wb
    rho = int(weights.sum(axis=2).max())
    v,goal = encode(initial,sb),encode(output,sb)
    err = 0
    for _ in range(steps):
        numerator = weights[:,:,0]*v
        for i,(offset,axis) in enumerate(((-1,1),(1,1),(-1,0),(1,0)),1):
            numerator += weights[:,:,i]*np.roll(v,offset,axis)
        # Python integer right shift rounds down, including for negative fields.
        v = np.right_shift(numerator,wb)
        defect = int((numerator-v*den).max())
        err = (rho*err+defect+den-1)//den
    return Fraction(err+int(abs(v-goal).max()),1<<sb)


def check(rows,initial,output,steps,tolerance):
    tolerance=Fraction(tolerance)
    bound=enclose(rows,initial,output,steps)
    if bound>tolerance:
        raise ValueError(f"bound {bound} exceeds requested tolerance {tolerance}")
    return bound


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("record",type=Path)
    p.add_argument("--tolerance",required=True,help="absolute error as a decimal or fraction")
    args=p.parse_args()
    with np.load(args.record,allow_pickle=False) as data:
        result=check(data["rows"],data["initial"],data["output"],data["steps"].item(),args.tolerance)
    print("Exact rational upper bound",result)
