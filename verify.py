"""Independent Fraction verification for exported browser certificates; Python is not required for UI."""
import json,sys
from fractions import Fraction as F
from pathlib import Path
EPS=F(1,10**12); TOL=F(1,10**10)
def ff(x): return F.from_float(float(x))
def median(x):
    a=sorted(x);n=len(a);return a[n//2] if n%2 else (a[n//2-1]+a[n//2])/2
def q95(x):
    a=sorted(x);h=F(95,100)*(len(a)-1);i=h.numerator//h.denominator;w=h-i
    return (1-w)*a[i]+w*a[min(i+1,len(a)-1)]
def verify(r):
    assert r['schema']=='ASTRO-TRUST-scalar-v0.1'
    a=[ff(x[0]) for x in r['controls']];b=[ff(x[1]) for x in r['controls']];s=ff(r['source']);assert len(a)==r['control_count'] and len(a)>=30 and all(x<=y for x,y in zip(a,b))
    if a==b:
        m=median(a);q=q95([abs(x-m) for x in a]);g=abs(s-m)-q
        assert {k:F(v) for k,v in r['point'].items()}==dict(median=m,q95=q,margin=g)
    else: assert r['point'] is None
    c=r['certificate']
    if c is None: assert r['decision']=='HOLD';return
    assert c['label']==r['decision'] and F(c['epsilon'])==EPS and F(c['tolerance'])==TOL
    lo=[x-EPS for x in a];hi=[x+EPS for x in b];sl=s-EPS;su=s+EPS
    left,right=median(lo),median(hi);assert F(c['center_lower'])==left and F(c['center_upper'])==right
    for sa,sb,reported in c['leaves']:
        x,y,v=F(sa),F(sb),F(reported);assert x==left and x<=y;left=y
        if c['label']=='NOT_ABOVE':
            q=q95([max(F(0),z-y,x-w) for z,w in zip(lo,hi)]);calc=max(abs(sl-x),abs(sl-y),abs(su-x),abs(su-y))-q;assert calc < -TOL
        elif c['label']=='ABOVE':
            q=q95([max(abs(z-x),abs(z-y),abs(w-x),abs(w-y)) for z,w in zip(lo,hi)]);calc=max(F(0),sl-y,x-su)-q;assert calc>TOL
        else: raise AssertionError('Invalid label')
        assert v==calc
    assert c['leaves'] and left==right
if __name__=='__main__':
    data=json.loads(Path(sys.argv[1]).read_text());rows=data if isinstance(data,list) else [data]
    for row in rows: verify(row)
    print(f'PASS {len(rows)} records; HOLD is not a certified label.')
