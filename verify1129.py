"""Independent exact verifier for certificate1129.json.
Interval arithmetic (mpmath.iv, directed rounding, 60 digits) + second-order automatic differentiation.
Proves, for each total n=5..10, existence+uniqueness (Krawczyk) of an
equioscillating symmetric canonical node set in the certified box, and that
each gap maximum is the common value (concavity on each gap)."""
import json, sys, copy
from fractions import Fraction

from mpmath import iv as _iv, mp as _mp
_iv.dps=60; _mp.dps=60
class Iv:
    """Interval with directed rounding via mpmath.iv (60 digits)."""
    __slots__=('x',)
    def __init__(self,lo,hi=None):
        if isinstance(lo,Iv) and hi is None:
            self.x=lo.x
        elif hi is None:
            self.x=_iv.mpf(str(lo)) if isinstance(lo,str) else _iv.mpf(lo)
        else:
            self.x=_iv.mpf([str(lo),str(hi)])
    @property
    def lo(self): return _mp.mpf(self.x.a)
    @property
    def hi(self): return _mp.mpf(self.x.b)
    def _wrap(self,x):
        o=object.__new__(Iv); o.x=x; return o
    def __add__(self,o):
        o=o if isinstance(o,Iv) else Iv(o); return self._wrap(self.x+o.x)
    __radd__=__add__
    def __neg__(self): return self._wrap(-self.x)
    def __sub__(self,o):
        o=o if isinstance(o,Iv) else Iv(o); return self._wrap(self.x-o.x)
    def __rsub__(self,o): return Iv(o)-self
    def __mul__(self,o):
        o=o if isinstance(o,Iv) else Iv(o); return self._wrap(self.x*o.x)
    __rmul__=__mul__
    def __truediv__(self,o):
        o=o if isinstance(o,Iv) else Iv(o)
        assert o.lo>0 or o.hi<0, 'division by interval containing 0'
        return self._wrap(self.x/o.x)
    def width(self): return self.hi-self.lo
    def mid(self): return (self.lo+self.hi)/2
    def __repr__(self): return f'[{float(self.lo):.17g},{float(self.hi):.17g}]'

def iv_from(pair): return Iv(pair[0],pair[1])

class D2:
    """Second-order dual over intervals: value, gradient, Hessian."""
    __slots__=('v','g','H','n')
    def __init__(self,v,g,H):
        self.v=v; self.g=g; self.H=H; self.n=len(g)
    @staticmethod
    def const(c,n): return D2(Iv(c),[Iv(0)]*n,[[Iv(0)]*n for _ in range(n)])
    @staticmethod
    def var(val,idx,n):
        g=[Iv(0)]*n; g[idx]=Iv(1)
        return D2(val,g,[[Iv(0)]*n for _ in range(n)])
    def __add__(self,o):
        if not isinstance(o,D2): o=D2.const(o,self.n)
        return D2(self.v+o.v,[a+b for a,b in zip(self.g,o.g)],
                  [[self.H[i][j]+o.H[i][j] for j in range(self.n)] for i in range(self.n)])
    __radd__=__add__
    def __neg__(self):
        return D2(-self.v,[-a for a in self.g],[[-a for a in row] for row in self.H])
    def __sub__(self,o):
        if not isinstance(o,D2): o=D2.const(o,self.n)
        return self+(-o)
    def __rsub__(self,o): return D2.const(o,self.n)-self
    def __mul__(self,o):
        if not isinstance(o,D2): o=D2.const(o,self.n)
        n=self.n
        g=[self.v*o.g[i]+o.v*self.g[i] for i in range(n)]
        H=[[self.v*o.H[i][j]+o.v*self.H[i][j]+self.g[i]*o.g[j]+self.g[j]*o.g[i]
            for j in range(n)] for i in range(n)]
        return D2(self.v*o.v,g,H)
    __rmul__=__mul__
    def inv(self):
        n=self.n; v=self.v
        ivv=Iv(1)/v; ivv2=ivv*ivv; ivv3=ivv2*ivv
        g=[-self.g[i]*ivv2 for i in range(n)]
        H=[[-self.H[i][j]*ivv2+Iv(2)*self.g[i]*self.g[j]*ivv3 for j in range(n)] for i in range(n)]
        return D2(ivv,g,H)
    def __truediv__(self,o):
        if not isinstance(o,D2): o=D2.const(o,self.n)
        return self*o.inv()

def node_duals(total,params,nvars):
    """params: list of D2. Nodes as D2 affine functions."""
    m=len(params)
    nodes=[D2.const(-1,nvars)]
    nodes+=[-params[m-1-i] for i in range(m)]
    if total%2: nodes.append(D2.const(0,nvars))
    nodes+=list(params)
    nodes.append(D2.const(1,nvars))
    assert len(nodes)==total
    return nodes

def lam_dual(total,params,x,signs,nvars):
    nodes=node_duals(total,params,nvars)
    out=D2.const(0,nvars)
    for k in range(total):
        num=D2.const(1,nvars); den=D2.const(1,nvars)
        for j in range(total):
            if j!=k:
                num=num*(x-nodes[j]); den=den*(nodes[k]-nodes[j])
        out=out+signs[k]*(num/den)
    return out

def check_cert(cert,verbose=True):
    total=cert['total_nodes']
    params_iv=[iv_from(p) for p in cert['params_interval']]
    u_iv=[iv_from(p) for p in cert['u_interval']]
    m=len(params_iv); g=m+1
    assert len(u_iv)==g
    # ordering
    assert params_iv[0].lo>0 and params_iv[-1].hi<1
    for i in range(m-1): assert params_iv[i].hi<params_iv[i+1].lo
    bounds_iv=[Iv(0)]+params_iv+[Iv(1)]
    for gj in range(g):
        if total%2==0 and gj==0:
            assert u_iv[gj].lo==0 and u_iv[gj].hi==0
        else:
            assert bounds_iv[gj].hi<u_iv[gj].lo and u_iv[gj].hi<bounds_iv[gj+1].lo, (total,gj)
    # variables: params, then u (excluding central even)
    var_iv=list(params_iv)+[u_iv[gj] for gj in range(g) if not(total%2==0 and gj==0)]
    nvars=len(var_iv)
    def build(var_values):
        params=[D2.var(var_values[i],i,nvars) for i in range(m)]
        us=[]; idx=m
        for gj in range(g):
            if total%2==0 and gj==0: us.append(D2.const(0,nvars))
            else: us.append(D2.var(var_values[idx],idx,nvars)); idx+=1
        lams=[lam_dual(total,params,us[gj],cert['signs'][gj],nvars) for gj in range(g)]
        F=[]; J=[]
        for gj in range(g):
            if total%2==0 and gj==0: continue
            uidx=m+(gj-1 if total%2==0 else gj)
            F.append(lams[gj].g[uidx]); J.append(list(lams[gj].H[uidx]))
        for gj in range(g-1):
            F.append(lams[gj].v-lams[gj+1].v)
            J.append([lams[gj].g[i]-lams[gj+1].g[i] for i in range(nvars)])
        return F,J,lams
    # Krawczyk: K(X)=x0 - Y F(x0) + (I - Y J(X))(X-x0) strictly inside X
    x0=[v.mid() for v in var_iv]
    F0,_,_=build([Iv(v) for v in x0])
    _,JX,lams_box=build(var_iv)
    Y=[[Iv(v) for v in row] for row in cert['Y']]
    assert len(Y)==nvars and all(len(r)==nvars for r in Y)
    # YF0
    YF=[sum((Y[i][j]*F0[j] for j in range(nvars)),Iv(0)) for i in range(nvars)]
    # I-YJ
    IYJ=[[ (Iv(1) if i==j else Iv(0)) - sum((Y[i][k]*JX[k][j] for k in range(nvars)),Iv(0))
           for j in range(nvars)] for i in range(nvars)]
    dx=[var_iv[i]-x0[i] for i in range(nvars)]
    K=[]
    for i in range(nvars):
        Ki=Iv(x0[i])-YF[i]+sum((IYJ[i][j]*dx[j] for j in range(nvars)),Iv(0))
        K.append(Ki)
        assert var_iv[i].lo<Ki.lo and Ki.hi<var_iv[i].hi, (total,i,'Krawczyk inclusion fails',Ki,var_iv[i])
    # Lambda interval contains lam_0(u_0) over box
    lam_iv=iv_from(cert['lambda_interval'])
    assert lam_iv.lo<=lams_box[0].v.lo and lams_box[0].v.hi<=lam_iv.hi, (total,'lambda enclosure')
    assert lam_iv.width()<_mp.mpf(10)**-25
    for v in params_iv: assert v.width()<_mp.mpf(10)**-25
    # Concavity on each gap: lam_gap as polynomial in x with interval
    # coefficients (params in their intervals), adaptive subdivision.
    node_iv=[Iv(-1)]+[-params_iv[m-1-i] for i in range(m)]+([Iv(0)] if total%2 else [])+list(params_iv)+[Iv(1)]
    for gj in range(g):
        # coefficients low->high
        coeff=[Iv(0)]*(total)  # degree total-1
        for k in range(total):
            poly=[Iv(1)]; den=Iv(1)
            for j in range(total):
                if j==k: continue
                # multiply poly by (x - node_j)
                new=[Iv(0)]*(len(poly)+1)
                for i,c in enumerate(poly):
                    new[i]=new[i]-c*node_iv[j]
                    new[i+1]=new[i+1]+c
                poly=new; den=den*(node_iv[k]-node_iv[j])
            for i,c in enumerate(poly):
                coeff[i]=coeff[i]+cert['signs'][gj][k]*(c/den)
        # second derivative coefficients
        d2=[coeff[i]*Iv(i*(i-1)) for i in range(2,len(coeff))]
        def eval_poly(cs,x):
            out=Iv(0)
            for c in reversed(cs): out=out*x+c
            return out
        lo=bounds_iv[gj].lo; hi=bounds_iv[gj+1].hi
        stack=[(lo,hi)]; checked=0
        while stack:
            a,b=stack.pop(); checked+=1
            assert checked<100000
            val=eval_poly(d2,Iv(a,b))
            if val.hi<0: continue
            assert b-a>_mp.mpf(10)**-13,(total,gj,'concavity not proved',a,b,val)
            mid=(a+b)/2; stack.append((a,mid)); stack.append((mid,b))
    if verbose:
        print(f"n={total}: PASS params widths<1e-25, lambda={float(lam_iv.lo):.15f}.. width {float(lam_iv.width()):.2e}, Krawczyk+concavity OK")
    return True

def self_test(certs):
    # negative control 1: shift a param interval by 1e-20 -> must fail
    bad=copy.deepcopy(certs[0])
    lo,hi=bad['params_interval'][0]
    bad['params_interval'][0]=[str(Fraction(lo)+Fraction(1,10**20)),str(Fraction(hi)+Fraction(1,10**20))]
    try:
        check_cert(bad,verbose=False); print('SELF-TEST FAIL: shifted box accepted'); return False
    except AssertionError:
        print('negative control 1 (shifted param box): correctly rejected')
    # negative control 2: tamper lambda interval
    bad=copy.deepcopy(certs[0]); bad['lambda_interval']=['1.5','1.51']
    try:
        check_cert(bad,verbose=False); print('SELF-TEST FAIL: tampered lambda accepted'); return False
    except AssertionError:
        print('negative control 2 (tampered lambda): correctly rejected')
    # negative control 3: flip a sign
    bad=copy.deepcopy(certs[0]); bad['signs'][0][0]*=-1
    try:
        check_cert(bad,verbose=False); print('SELF-TEST FAIL: flipped sign accepted'); return False
    except AssertionError:
        print('negative control 3 (flipped sign): correctly rejected')
    return True

def main():
    path=sys.argv[1] if len(sys.argv)>1 else 'certificate1129.json'
    certs=json.load(open(path))
    for cert in certs: check_cert(cert)
    assert self_test(certs)
    print('PASS')
if __name__=='__main__':
    main()
