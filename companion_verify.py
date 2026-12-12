"""Verify exact-companion JSON exports with Python standard-library rational arithmetic.
This independently re-implements the endpoint formula and small subset enumeration.
It does not establish observational admission, physical validation or global theorem novelty.
Usage: python companion_verify.py exported.json
"""
import json, sys, itertools, re
from fractions import Fraction as F
from pathlib import Path

def require(cond, message):
    if not cond: raise ValueError(message)

def decimal(x):
    require(isinstance(x,str) and re.fullmatch(r"[-+]?\d{1,15}(?:\.\d{1,18})?",x.strip(),flags=re.ASCII) is not None,"Invalid decimal input")
    return F(x.strip())

def med(x):
    a=sorted(x); n=len(a)
    return a[n//2] if n%2 else (a[n//2-1]+a[n//2])/2

def q95(x):
    a=sorted(x); h=F(19,20)*(len(a)-1); i=int(h); w=h-i
    return (1-w)*a[i]+w*a[min(i+1,len(a)-1)]

def upper(s,rows):
    require(len(s)==2 and s[0]<=s[1] and 30<=len(rows)<=2000 and all(len(r)==2 and r[0]<=r[1] for r in rows),"Invalid boxes")
    return max(max(abs(s[0]-m),abs(s[1]-m))-q95([max(F(0),a-m,m-b) for a,b in rows]) for m in (med([a for a,b in rows]),med([b for a,b in rows])))

def scalar(r):
    s=list(map(decimal,r["source"])); rows=[list(map(decimal,x)) for x in r["controls"]]
    require(r["controlCount"]==len(rows),"Control count mismatch")
    es=decimal(r["sourceRadius"]); ec=decimal(r["controlRadius"])
    require(min(es,ec)>=0,"Negative radius")
    p=r["pixel"]
    if p is not None:
        n=p["n"]; e=decimal(p["epsilon"])
        require(type(n) is int and 1<=n<=1000000 and e>=0,"Invalid pixel parameters")
        es+=4*n*e; ec+=4*n*e
    m0=upper(s,rows); m=upper([s[0]-es,s[1]+es],[(a-ec,b+ec) for a,b in rows])
    t=F(1,10**10)
    for key,value in {"effectiveSourceRadius":es,"effectiveControlRadius":ec,"baselineUpperExact":m0,"expandedUpperExact":m,"threshold":t,"expansionLowerExact":m0+es+ec,"expansionUpperExact":m0+es+3*ec}.items():
        require(F(r[key])==value,"Mismatch: "+key)
    require(m0+es+ec<=m<=m0+es+3*ec,"Expansion invariant")
    require(r["baselineCertificate"]==("NOT_ABOVE" if m0 < -t else "NOT_CERTIFIED"),"Baseline label mismatch")
    require(r["certificate"]==("NOT_ABOVE" if m < -t else "NOT_CERTIFIED"),"Expanded label mismatch")

def support(r):
    contexts=r["input"]["contexts"]
    require(1<=len(contexts)<=20 and sum(len(c["packets"]) for c in contexts)<=80,"Context or packet limit")
    for c in contexts:
        require(isinstance(c["name"],str) and type(c["required"]) is int and 0<=c["required"]<=len(c["packets"]),"Invalid context")
        require(all(isinstance(p,list) and all(isinstance(x,str) and x.strip() for x in p) for p in c["packets"]),"Invalid position IDs")
    ids=sorted({x for c in contexts for p in c["packets"] for x in p})
    require(len(ids)<=18 and r["uniquePositions"]==len(ids) and r["subsetsEnumerated"]==2**len(ids),"Position/subset count mismatch")
    def counts(chosen):
        return [sum(set(p)<=chosen for p in c["packets"]) for c in contexts]
    def feasible(chosen):
        return all(k>=c["required"] for k,c in zip(counts(chosen),contexts))
    selected=set(r["selected"]); k=r["minimum"]
    require(type(k) is int and len(r["selected"])==len(selected)==k and selected<=set(ids) and feasible(selected),"Infeasible plan")
    require(r["completeCounts"]==[dict(context=c["name"],required=c["required"],complete=v) for c,v in zip(contexts,counts(selected))],"Count mismatch")
    for size in range(k):
        require(not any(feasible(set(x)) for x in itertools.combinations(ids,size)),"Smaller feasible plan exists")

if __name__=="__main__":
    r=json.loads(Path(sys.argv[1]).read_text())
    if r.get("schema")=="astro-trust-exact-upper-decimal-v1": scalar(r)
    elif r.get("schema")=="astro-trust-small-support-enumeration-v1": support(r)
    else: raise ValueError("Unknown export schema")
    print("PASS: exact companion export verified")
