# SPDX-License-Identifier: Apache-2.0
"""Re-run the four Sharp Dyads VI fits from the two-level hats source.
Adapted from the VI build scripts. Fixed parameters, no packing, no pickle.
"""
import sys,os,json
from pathlib import Path
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[k]='1'
if not __debug__:
    raise RuntimeError('Use ordinary Python with assertions enabled')
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'arithmetic'))
from decode import *
from check import dec as show, fraction
import numpy as np
import scipy.linalg as la
from scipy.linalg import qr
D=read_events(ROOT/'evidence/predecessor/Solution.lean')

inds=[[cells[0][1] for ts,cells in v] for _,v in D['partitions'][:2]]
Y,M=[np.array([D['factors'][i] for i in I],dtype=np.int64) for I in inds]
X=Y/2**32
Z=M/2**32
n=237
codes=D['codes']
T=D['S']<<52
Q=D['QO']
A=1<<104
O=np.array([[D['signed'][pair(i,j)]/Q for i in codes] for j in codes])
B=np.array([[D['bounds'][pair(i,j)]/A for i in codes] for j in codes])
order=np.array([codes.index(ts[0][1]) for ts,_ in D['partitions'][1][1][:n]])
assert sorted(order)==list(range(n))
Z[:n]=Z[:n][order.argsort()]


def projection():
 L=D['LN']; H=D['DN']; QL=D['QL']; QD=D['QD']
 raw=[[dot(row,col) for col in zip(*L)] for row in H]
 ans=np.array([[dot(row,col)/(QD*QL*QL) for col in zip(*raw)] for row in zip(*L)])
 return ans
P=projection()
W=O-P
L=np.linalg.cholesky(W)

def base_residuals():
 C=np.zeros((3,n,n))
 for i,a in enumerate(codes):
  for j in range(i,n):
   k=(a,codes[j]);C[:,i,j]=C[:,j,i]=[r.get(k,0)/T/(1 if i==j else 2) for r in D['cls']]
 return C


def tri(mat,mode=1):
 if mode==1:
  _,r,piv=qr(mat.T,pivoting=True,mode='economic')
  return r.T[np.argsort(piv)]
 if mode==2:
  _,r=qr(mat.T,mode='economic')
  return r.T
 return mat


def gmat(x):
 x=x.astype(object)
 return x@x.T


R0=Z[n:]@Z[:n].T
S0=Z[n:]@Z[n:].T
a0,b0,c0=base_residuals()


h2,h3=[[cells[0][1] for ts,cells in v] for _,v in D['partitions'][9:]]
pairs=[(ts[0][1],ts[0][2]) for ts,cells in D['partitions'][9][1]]
assert pairs==[(ts[0][1],ts[0][2]) for ts,cells in D['partitions'][10][1]]
sel=[i for i,(l,r) in enumerate(pairs) if not r and l in codes];pairs=[pairs[i] for i in sel]
ids=[codes.index(l) for l,r in pairs]
def project(E):
 # Restrict the residual in the sign representation to the common support.
 return E[np.ix_(ids,ids)]
H2,H3=[np.array([D['factors'][i] for i in I],dtype=np.int64) for I in (h2,h3)]


unit=2**32
assert (Y[:,84:]==0).all()


def rot(x,k=0):
 if k==0:return tri(x,1)
 # orthogonal action with weighted pivots
 w=np.linalg.norm(x,axis=1)**k
 q,r,p=qr((x/np.maximum(w[:,None],1e-20)).T,pivoting=True,mode='economic')
 return r.T[np.argsort(p)]*w[:,None]
def quant(x,drop=0):return np.rint(x*unit/2**drop).astype('int64')*2**drop
def gram(x):return (x/unit)@(x/unit).T
def fill(x,select,n):
 out=np.zeros((n,x.shape[1]),dtype=x.dtype);out[select,:]=x;return out


def full_score(y,m,h,g):
 # recompute replacements in all 14 class contributions
 cls=[defaultdict(int,r) for r in D['cls']]
 for mat,block,classes in [(y,0,[0]),(m,1,[1,2]),(h,9,[1]),(g,10,[2])]:
  assert abs(mat).max()<2**33
  for c in classes:
   for k,v in D['blocks'][block].items():cls[c][k]+=D['cm']*v
  gr=gmat(mat)
  parts=D['partitions'][block][1]
  for i,([(a,l,r)],_) in enumerate(parts):
   for j,([(b,t,s)],_) in enumerate(parts[i:],i):
    key=pair(l+s,r+t)
    assert key in D['bounds'] and a==b==1
    d=gr[i,j]*(4 if i==j else 8)*D['cm']
    for c in classes:cls[c][key]-=d
 tr=trace(D,y.tolist())
 bp=ei=0
 for k,bound in D['bounds'].items():
  a,b,c=[r[k] for r in cls]
  if k in D['signed']:
   bp+=c*D['signed'][k];ei+=(abs(a-c)+abs(b-c))*bound
  else:ei+=(abs(a)+abs(b)+abs(c))*bound
 F=Fraction(tr,D['QD']*D['QL']**2*2**64)+Fraction(bp,T*Q)-Fraction(ei,T*A)
 return F,dict(trLit=tr,bpLit=bp,eiLit=ei)


def wsplit(G,w,cap=237,neg=237):
    l=la.cholesky((w+w.T)/2,lower=True)
    d,v=la.eigh(l.T@G@l)
    vs=la.solve_triangular(l.T,v,lower=False)*np.sqrt(abs(d))
    return vs[:,np.where(d>0)[0][::-1][:cap]],vs[:,np.where(d<0)[0][:neg]]

# The three multiplicity classes contribute a,b,c. Fold equivalent monomials
# before projecting the two multiple-class arrays onto the sign component.
pairs70=[(ts[0][1],ts[0][2]) for ts,cells in D['partitions'][9][1]]
allkeys=sorted(D['bounds'])
ki={k:i for i,k in enumerate(allkeys)}
s70=np.array([[ki[pair(l+s,r+t)] for t,s in pairs70] for l,r in pairs70])
s237=np.array([[ki[pair(l,r)] for r in codes] for l in codes])
counts=np.bincount(s70.ravel(),minlength=len(ki))
mult=np.bincount(s237.ravel(),minlength=len(ki))
c3=np.array([[r.get(k,0)/T for k in allkeys] for r in D['cls']])
signed=np.array([k in D['signed'] for k in allkeys])
assert np.array_equal(signed,mult>0)
wt=np.array([D['bounds'][k]/A for k in allkeys])
om=np.array([D['signed'].get(k,0)/Q for k in allkeys])
def pay(a,b,c):
    e=np.where(signed,abs(a-c)+abs(b-c),abs(a)+abs(b)+abs(c))
    return np.dot(c,om)-np.dot(wt,e)
basepay=pay(*c3)
def fold(gs,m=s70):
    return np.bincount(m.ravel(),weights=gs.ravel(),minlength=len(ki))
def zfit(mode=28,ex=1,pow=1.,k=0):
    a,b,c=c3
    if mode==0:return (H2,H3,b,c)
    val=(b-c)*pow
    if mode==28:
        sel70=sel
        z=project(b0-c0)*pow
    else:
        sel70=np.arange(mode)
        ix=s70[:mode,:mode]
        count=np.bincount(ix.ravel(),minlength=len(ki))
        z=val[ix]/count[ix]
    wi=np.diag(wt[s70[sel70,sel70]]**ex)
    f,g=[fill(quant(rot(t,k)),sel70,70) for t in wsplit(z,wi)]
    return np.c_[H2,f],np.c_[H3,g],b-fold(gram(f)),c-fold(gram(g))
def rem(c):
    return ((c3[0]-c)[s237])/mult[s237]
def calc(h,g,b,c,wx,wz):
    a=c3[0]-fold(wx,s237)
    dz=fold(wz,s237)
    return pay(a,b-dz,c-dz)-basepay+np.sum(wx*P)


# Orthogonal projection in column space fixes the rows of the conjugate block.
R=la.cholesky(S0,lower=True)
F=la.solve_triangular(R,R0,lower=True).T
xx0=X@X.T
zz0=Z[:n]@Z[:n].T
allM=[(ts[0][1],ts[0][2]) for ts,cells in D['partitions'][1][1]]
assert [i for i,j in allM[:n]]==[codes[x] for x in order]
sbot=np.array([[ki[pair(l+s,r+t)] for t,s in allM[n:]] for l,r in allM[n:]])
scross=np.array([[ki[pair(l,r+t)] for t in codes] for l,r in allM[n:]])
def coupling(r):
    R1,F1=[quant(h*np.sqrt(1-r*r))/unit for h in (R,F)]
    R2=quant(R*r)/unit
    F2=quant(la.solve_triangular(R2,R0-R1@F1.T,lower=True).T)/unit
    h1=np.hstack((F1,F2)); h2=np.hstack((R1,R2))
    change=h1@h1.T-zz0
    delta=fold(h2@h2.T-S0,sbot)+2*fold(h2@h1.T-R0,scross)
    return h1,h2,change,delta
def joint(zs,coupled,rx=94,rz=86,nz=220,eta=0,shift=.1,k=0,mode=0):
    h,g,b,c=zs
    h1,h2,change,delta=coupled
    gap=rem(c-delta)+xx0+change
    wt=W+np.diag(np.diag(B))*eta
    x,z=wsplit(gap,wt,rx,rz)
    x,z=[quant(rot(t,k)) for t in (x,z)]
    resid=gap-gram(x)+gram(z)
    wx=W+shift*np.diag(np.diag(B)) if mode==0 else np.diag(np.diag(B))
    dx,dz=wsplit(resid,wx,n-x.shape[1],nz-h1.shape[1]-z.shape[1])
    dx,dz=[quant(rot(t,.6)) for t in (dx,dz)]
    y=np.c_[x,dx]
    m=np.c_[z,dz]
    if abs(y).max()>=2**33 or abs(m).max()>=2**33:return -1,None
    actual=calc(h,g,b-delta,c-delta,gram(y)-xx0,change+gram(m))
    yy=np.pad(y,((0,0),(0,n-y.shape[1])))
    mm=np.c_[np.vstack((quant(h1[order]),quant(h2))),np.pad(m[order],((0,26),(0,0)))]
    return actual,(yy,mm,h,g)

def run():
    expected=read_events(ROOT/'evidence/distinct/Solution.lean')
    reference=[np.array([expected['factors'][rs[0][1]] for ts,rs in expected['partitions'][i][1]]) for i in (0,1,9,10)]
    assert sel==list(range(27))+[69]
    for size in (0,28,53,70):
        score,ms=joint(zfit(size,-.5),coupling(.004),104,104,236,0,.1,.3,0)
        f,lits=full_score(*ms)
        assert abs(float(f-D['target'])-score)<1e-14
        print('support',size,'simple percent',show(100*(2*f-1),42))
        if size==70:
            print('integer factors equal to archived VI:',all(np.array_equal(x,y) for x,y in zip(ms,reference)))
            print('witnesses equal to archived VI:',all(expected[k]==v for k,v in lits.items()))
            print('difference from published d:',show(f-expected['target'],20))
if __name__=='__main__':
    run()
