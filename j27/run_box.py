"""Exact scalar-box certificates, with an independently checked vertex proof.
Usage: python -B run_box.py example.json result.json [node_limit]
Inputs use rational/decimal strings. No FITS or detector inference.
"""
import json,sys
from pathlib import Path
from fractions import Fraction as F
from math import lcm
from solve_outer_regions import solve, oldmax
from verify_outer_regions import check_tree
T=F(1,10**10)
def evaluate(data,limit=100000):
    s=F(data['source']); intervals=data['intervals']
    if not intervals: raise ValueError('empty control box')
    l,u=map(list,zip(*[(F(a),F(b)) for a,b in intervals]));n=len(l)
    if any(a>b for a,b in zip(l,u)): raise ValueError('reversed interval')
    D=lcm(*(v.denominator for v in [s]+l+u));a=[int(v*D) for v in l];b=[int(v*D) for v in u]
    M,A,B,L,U=oldmax(l,u,s)
    # Old relaxed bounds are valid irrespective of search completion.
    from verify_outer_regions import leaf_bound
    alo=[-v for v in b];ahi=[-v for v in a]
    aa=-F(leaf_bound(alo,ahi),20*D)-T;bb=F(leaf_bound(a,b),20*D)+T
    out=dict(n=n,source=str(s),guard=str(T),scale=D,median=[str(L),str(U)],exact_upper=str(M),negative_region=[str(A+T),str(B-T)],relaxed_outer=[str(aa),str(bb)],exact_outer=None,proofs=None)
    # The scientific support gate is separate from the mathematical calculation.
    if n<30: out['admission']='HOLD_INSUFFICIENT_SUPPORT'
    else: out['admission']='ADMITTED_FINITE_BOX'
    base='NOT_ABOVE' if M<-T else 'ABOVE' if s<aa or s>bb else 'NOT_CERTIFIED'
    out['baseline_label']=base if n>=30 else 'HOLD_INSUFFICIENT_SUPPORT'
    try:
        p=solve(a,b,limit);q=solve(alo,ahi,limit)
        check_tree(a,b,p);check_tree(alo,ahi,q)
    except ValueError as e:
        if 'node cap' not in str(e):raise
        out.update(search='CAP_REACHED',label=out['baseline_label'])
        return out
    left=-F(q['max_num'],20*D);right=F(p['max_num'],20*D)
    out.update(search='EXACT_VERIFIED',exact_outer=[str(left-T),str(right+T)],proofs={'right':p,'negated_left':q},minimum_margin_exterior=str(left-s if s<=L else s-right) if s<=L or s>=U else None)
    out['label']=('NOT_ABOVE' if M<-T else 'ABOVE' if s<left-T or s>right+T else 'NOT_CERTIFIED') if n>=30 else 'HOLD_INSUFFICIENT_SUPPORT'
    return out
if __name__=='__main__':
    inp,out=sys.argv[1:3];res=evaluate(json.loads(Path(inp).read_text()),int(sys.argv[3]) if len(sys.argv)>3 else 100000)
    Path(out).write_text(json.dumps(res,indent=2)+'\n');print(res['label'],res['search'])
