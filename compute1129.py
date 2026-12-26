"""Numeric solution + certificate proposal for canonical Lebesgue minimizers, 5..10 nodes.
The certificate is proved by verify1129.py (exact rational interval arithmetic)."""
import json
from mpmath import mp, mpf, findroot, matrix, fabs
mp.dps = 80
SOL = {5:([0.6209113046899127],[0.3186217376207867,0.833712434730807]),
6:([0.26890704,0.73412667],[0.0,0.5120432528092511,0.886374375147049]),
7:([0.44612153,0.80344024],[0.2267418685786094,0.6351738217457649,0.9174250113631365]),
8:([0.19928773,0.5674306,0.84887196],[0.0,0.38844801627845876,0.7176179193423298,0.9372743744474915]),
9:([0.34778797,0.65353348,0.88023085],[0.1757790438737641,0.5060981073984704,0.7752627623810263,0.9507342254712089]),
10:([0.15856529,0.46014983,0.71661386,0.90277098],[0.0,0.31214571376006567,0.5936946172451741,0.8170442856712475,0.9602819771081204])}

def nodes_of(params,total):
    pos=list(params)
    return [mpf(-1)]+[-q for q in reversed(pos)]+([mpf(0)] if total%2 else [])+pos+[mpf(1)]

def lam_and_deriv(x,params,total,signs):
    nodes=nodes_of(params,total)
    total_v=mpf(0); total_d=mpf(0)
    for k in range(total):
        # basis l_k and derivative via product rule
        factors=[]; den=mpf(1)
        for j in range(total):
            if j!=k:
                factors.append(x-nodes[j]); den*=nodes[k]-nodes[j]
        prod=mpf(1)
        for f in factors: prod*=f
        dprod=mpf(0)
        for i in range(len(factors)):
            term=mpf(1)
            for j in range(len(factors)):
                if j!=i: term*=factors[j]
            dprod+=term
        total_v+=signs[k]*prod/den
        total_d+=signs[k]*dprod/den
    return total_v,total_d

def signs_for(total,params):
    pf=[float(q) for q in params]; bounds=[0.0]+pf+[1.0]
    nodesf=[-1.0]+[-q for q in reversed(pf)]+([0.0] if total%2 else [])+pf+[1.0]
    signs=[]
    for gj in range(len(pf)+1):
        xm=(bounds[gj]+bounds[gj+1])/2
        ss=[]
        for k in range(total):
            v=1.0
            for j in range(total):
                if j!=k: v*=(xm-nodesf[j])/(nodesf[k]-nodesf[j])
            ss.append(1 if v>0 else -1)
        signs.append(ss)
    return signs

def system(vars_,total,signs):
    m=len(SOL[total][0]); g=m+1
    params=list(vars_[:m])
    # u values for all gaps; central even gap u=0 fixed, not a variable
    if total%2==0:
        us=[mpf(0)]+list(vars_[m:])
    else:
        us=list(vars_[m:])
    vals=[]; ders=[]
    for gj in range(g):
        v,d=lam_and_deriv(us[gj],params,total,signs[gj])
        vals.append(v); ders.append(d)
    eqs=[]
    for gj in range(g):
        if total%2==0 and gj==0: continue
        eqs.append(ders[gj])
    for gj in range(g-1):
        eqs.append(vals[gj]-vals[gj+1])
    return eqs

def fmt(z,digits=45):
    return mp.nstr(z,digits,strip_zeros=False)

def main():
    certs=[]
    radius=mpf(10)**-32
    for total in range(5,11):
        p0,u0=SOL[total]; m=len(p0)
        signs=signs_for(total,p0)
        init=[mpf(str(v)) for v in p0]+[mpf(str(v)) for v in (u0[1:] if total%2==0 else u0)]
        sol=findroot(lambda *v: system(list(v),total,signs),tuple(init),tol=mpf(10)**-70,maxsteps=100)
        vars_=[sol[i] for i in range(len(init))]
        resid=system(vars_,total,signs)
        print(total,'max resid',mp.nstr(max(fabs(r) for r in resid),3))
        # Jacobian numeric via mp.diff on each equation
        n=len(vars_)
        J=matrix(n,n)
        for i in range(n):
            for j in range(n):
                J[i,j]=mp.diff(lambda z: system(vars_[:j]+[z]+vars_[j+1:],total,signs)[i],vars_[j])
        Y=J**-1
        params=vars_[:m]
        us=[mpf(0)]+vars_[m:] if total%2==0 else vars_[m:]
        lam,_=lam_and_deriv(us[0],params,total,signs[0])
        cert={
          'total_nodes':total,
          'params_interval':[[fmt(v-radius),fmt(v+radius)] for v in params],
          'u_interval':[[fmt(v-radius),fmt(v+radius)] if not(total%2==0 and gj==0) else ['0','0']
                         for gj,v in enumerate(us)],
          'lambda_interval':[fmt(lam-mpf(10)**-30),fmt(lam+mpf(10)**-30)],
          'signs':signs,
          'Y':[[fmt(Y[i,j],40) for j in range(n)] for i in range(n)],
          'numeric_params':[fmt(v,40) for v in params],
          'numeric_u':[fmt(v,40) for v in us],
          'numeric_lambda':fmt(lam,40),
        }
        certs.append(cert)
        print(' params',[mp.nstr(v,20) for v in params],'lambda',mp.nstr(lam,20))
    with open('certificate1129.json','w') as fh: json.dump(certs,fh,indent=1)
    print('wrote certificate1129.json')
if __name__=='__main__':
    main()
