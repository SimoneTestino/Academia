"""Analytical ventilation-tube checks for the finite-volume flux convention.

A five-cell tube exchanges clean air at one end. A passive source operates in
one cell. There are no geographic, pollutant or installation inputs.
"""
import math

def solve(flux, diffusion, source):
    size=len(source)
    downstream=diffusion+max(flux,0.0)
    upstream=diffusion+max(-flux,0.0)
    lower=[0.0]+[-downstream]*(size-1)
    upper=[-upstream]*(size-1)+[0.0]
    diagonal=[downstream+upstream]*size
    diagonal[0]=downstream+max(-flux,0.0)
    diagonal[-1]=upstream+max(flux,0.0)
    rhs=list(source)
    for i in range(1,size):
        ratio=lower[i]/diagonal[i-1]
        diagonal[i]-=ratio*upper[i-1]
        rhs[i]-=ratio*rhs[i-1]
    result=[0.0]*size
    for i in reversed(range(size)):
        neighbour=upper[i]*result[i+1] if i+1<size else 0.0
        result[i]=(rhs[i]-neighbour)/diagonal[i]
    return result

def verify():
    cases=0
    for direction in (-1,1):
        for diffusion in (0.,0.25,4.):
            for rate in (0.,0.23,1.):
                flux=2.0
                ratio=diffusion/(diffusion+flux)
                expected=[rate*ratio**2/flux,rate*ratio/flux,rate/flux,rate/flux,rate/flux]
                if direction<0:expected.reverse()
                result=solve(direction*flux,diffusion,[0.,0.,rate,0.,0.])
                assert all(math.isclose(a,b,abs_tol=1e-13,rel_tol=1e-12) for a,b in zip(result,expected))
                assert math.isclose(flux*result[-1 if direction>0 else 0],rate,abs_tol=1e-13)
                cases+=1
    return cases

if __name__=="__main__":
    print(f"{verify()} analytical tube checks passed")
