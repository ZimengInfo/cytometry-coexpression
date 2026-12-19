"""Small-table checks for the secondary partial-overlap analysis."""
from itertools import product
from math import comb
import numpy as np
from check_overlap import intersect,limits

def check_inversion():
    # Tail settings for 28 and 104 frames for the two allocations and joint-only.
    checked=0
    for f in (28,104):
        for w in (1,3,10,1.25):
            denom=int(40*f*w)
            examples=[]
            for N in range(1,21):
                for n in range(N+1):
                    for k in range(n+1):
                        accept=[]
                        for t in range(k,N-n+k+1):
                            a=sum(comb(t,x)*comb(N-t,n-x) for x in range(k,n+1))
                            b=sum(comb(t,x)*comb(N-t,n-x) for x in range(k+1))
                            if min(a,b)*denom>=comb(N,n):
                                accept.append(t)
                        examples.append([N,n,k,min(accept),max(accept)])
            N,n,k,L,U=np.array(examples).T
            l,u=limits(N,n,k,1/denom)
            assert np.array_equal(l,L) and np.array_equal(u,U)
            checked+=len(k)
    print('Small hypergeometric cases checked',checked)

def check_signs():
    # Every complete table with 1..12 events and every joint subsample table.
    # Test both exact margins and deliberately widened valid limits.
    data=[]
    for full in product(range(13),repeat=4):
        if 1<=sum(full)<=12:
            for sample in product(*(range(x+1) for x in full)):
                data.append([*full,*sample])
    pp,pn,np_,nn,x,y,z,w=np.array(data).T
    N=pp+pn+np_+nn
    a=pp+pn
    b=pp+np_
    j=x+y+z+w
    for gap in [0,2]:
        A=(np.maximum(a-gap,0),np.minimum(a+gap,N))
        B=(np.maximum(b-gap,0),np.minimum(b+gap,N))
        Q=(x,N-j+x)
        L,U=intersect(N,A,B,Q,(x,y,z,w),False)
        l,u=intersect(N,A,B,Q,(x,y,z,w),True)
        assert np.all((L<=l)&(l<=pp)&(pp<=u)&(u<=U))
        if gap==0:
            # Subtract the four known cell types and apply Frechet on the residual.
            assert np.array_equal(l,x+np.maximum(0,(a-x-y)+(b-x-z)-(N-j)))
            assert np.array_equal(u,x+np.minimum(a-x-y,b-x-z))
    print('Full-table, shared-sample and interval combinations checked',len(data)*2)

if __name__=='__main__':
    assert __debug__
    check_signs()
    check_inversion()
