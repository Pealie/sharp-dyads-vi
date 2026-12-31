# SPDX-License-Identifier: Apache-2.0
"""Integer proof of positive definiteness for the particular endpoint weight."""
from pathlib import Path
import json
import decode as dc

def floor_matrix(data):
    # P = L^t D^{-1} L. Here LN and DN are scaled integers, DN for D^{-1}.
    codes,L,H=data['codes'],data['LN'],data['DN']
    h=[[dc.dot(row,col) for col in zip(*L)] for row in H]
    den=data['QD']*data['QL']**2
    q=data['QO']
    cols=list(zip(*L))
    return [[((data['signed'][dc.pair(i,j)]*den-dc.dot(row,col)*q)<<52)//(q*den)
             for j,col in zip(codes,cols)] for i,row in zip(codes,zip(*h))]

def check(data):
    A=floor_matrix(data)
    R=json.loads(Path(__file__).with_name('congruence.json').read_bytes())
    n=len(A)
    dc.require(len(R)==n==237 and all(len(r)==i+1 and r[-1]>0 and all(type(t)==int for t in r)
                for i,r in enumerate(R)),'integer triangular witness')
    dc.require(A==[list(x) for x in zip(*A)],'symmetry')
    # R stores the lower triangle only. zip drops the implicit trailing zeros.
    def mul(a,b):
        return sum(x*y for x,y in zip(a,b))
    at=list(zip(*A))
    RA=[[mul(row,col) for col in at] for row in R]
    q=[[mul(row,r) for r in R] for row in RA]
    margin=min(2*row[i]-sum(map(abs,row)) for i,row in enumerate(q))
    z=[sum(map(abs,r)) for r in R]
    error=max(z)*sum(z)
    dc.require(margin>error,'positive-definiteness test')
    print('W positive definite: scaled diagonal margin',margin,'> error bound',error)

if __name__=='__main__':
    check(dc.read_events(Path(__file__).resolve().parents[1]/'evidence/distinct/Solution.lean'))
