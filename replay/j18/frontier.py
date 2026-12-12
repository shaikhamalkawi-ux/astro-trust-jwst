"""Exact full-domain upper-tail sensitivity certificates from frozen J17 ledger.
No new observation, error measurement, or detector-forward model.
"""
from fractions import Fraction as F
from pathlib import Path
from collections import defaultdict,Counter
import hashlib, io, json, statistics, sys, zipfile

ROOT=Path(__file__).resolve().parent
OUT=Path(sys.argv[1]); OUT.mkdir(parents=True,exist_ok=False)
T=F(1,10**10); P95=F(19,20)
sha=lambda b:hashlib.sha256(b).hexdigest()
archive=(ROOT/'inherited/91ANAS_J17_ContrastError_Reproducibility.zip').read_bytes()
assert sha(archive)=='a60e4c0a110b708a397fe007f1d6017c9585983df3f21c4a94b0aae34e535e36'
with zipfile.ZipFile(io.BytesIO(archive)) as z:
    assert z.testzip() is None
    for line in z.read('SHA256SUMS.txt').decode().splitlines():
        h,p=line.split(maxsplit=1);assert sha(z.read(p.strip()))==h
    p4=z.read('inherited/91ANAS_WS29_P4_ExactJointSupport_Evidence.zip')
    prior=json.loads(z.read('inherited/J16_BOUNDS.json'))
    oldr=json.loads(z.read('results/RADII.json'))
    olds=json.loads(z.read('results/SUMMARY.json'))
assert sha(p4)=='765bfd440168baa019f8a4d6756df4dfac81f9ff2fc2fc87e398d16f9617e218'
with zipfile.ZipFile(io.BytesIO(p4)) as z: p2=z.read('91ANAS_WS29_P2_NaturalCompletion_and_ExactSupport_Evidence.zip')
assert sha(p2)=='aa0def618391183017daebda31ee435ce93b0bfeac757254e211d2495911851b'
with zipfile.ZipFile(io.BytesIO(p2)) as z:
    packets=json.loads(z.read('results/PACKETS.json'));contexts=json.loads(z.read('results/CONTEXTS.json'))
key=lambda r:(r['candidate_index'],r['variant'],r['pair'])
previous={key(r):F(r['exact']) for r in prior};rad={key(r):r for r in oldr}
pp=defaultdict(list)
for p in packets: pp[p['candidate_index'],p['variant']].append([[F(x) for x in a] for a in p['branch_aperture_intervals']])
assert len(packets)==5468 and len(pp)==44 and len(contexts)==len(previous)==132 and len(rad)==45
names=['OFF','MEDIAN','AUTOPARAM']
def quantile(vals,p=P95):
    v=sorted(vals);t=p*(len(v)-1);k=t.numerator//t.denominator;w=t-k
    return (1-w)*v[k]+w*v[min(k+1,len(v)-1)]
def stats(s,l,u):
    n=len(l);L=statistics.median(l);U=statistics.median(u);assert L<=U
    assert n%2 or P95>=F(n//2,n-1)
    dl=[max(F(0),a-L,L-b) for a,b in zip(l,u)]
    du=[max(F(0),a-U,U-b) for a,b in zip(l,u)]
    ql,qu=quantile(dl),quantile(du)
    pl,pu=quantile([max(F(0),a-L) for a in l]),quantile([max(F(0),U-b) for b in u])
    m0=max(s-L-ql,U-s-qu);mplateau=max(s-L-pl,U-s-pu)
    e_sat=max(F(0),max(L-b for b in u),max(a-U for a in l))/2
    assert pl<=ql and pu<=qu and m0<=mplateau
    return dict(L=L,U=U,qL0=ql,qU0=qu,qLinf=pl,qUinf=pu,M0=m0,Hinf=mplateau,e_sat=e_sat)
def serialize(d):return {k:str(v) if isinstance(v,F) else v for k,v in d.items()}
rows=[]
for r in sorted(contexts,key=key):
    i,j=map(names.index,r['pair'].split('__TO__'));s=F(r['source_delta']);a=pp[key(r)[:2]]
    l=[v[j][0]-v[i][1] for v in a];u=[v[j][1]-v[i][0] for v in a]
    assert len(a)==r['n_all_controls'] and all(x<=y for x,y in zip(l,u))
    d=stats(s,l,u);M=d['M0'];assert M==previous[key(r)]
    equal=M==d['Hinf'];loss=-T-M if M<-T else None
    if loss is not None:
        o=rad[key(r)]
        assert F(o['source_only_loss'])==loss and F(o['control_loss']['radius'])==loss and F(o['combined_loss']['radius'])==loss/2
        assert F(o['control_positive_boundary']['radius'])==T-M and F(o['combined_positive_boundary']['radius'])==(T-M)/2
    rows.append(serialize(dict(candidate_index=r['candidate_index'],variant=r['variant'],pair=r['pair'],n=len(a),s=s,**d,global_linear=equal,loss_budget=loss)))
assert sum(r['global_linear'] for r in rows)==132
# Reconstruct the historical grid using the global law, rather than numerical interpolation.
for curve in olds['curves']:
    e=F(curve['radius']);total=2*e if curve['mode']=='combined' else e
    counts=Counter('N' if (g:=F(r['M0'])+total)<-T else 'BOTH' if g>T else 'HOLD' for r in rows)
    assert all(counts[k]==curve[k] for k in ['N','BOTH','HOLD'])
summary=dict(contexts=len(rows),source_screen_contexts=len(pp),packet_count=len(packets),control_contrast_intervals=sum(r['n'] for r in rows),even_contexts=sum(r['n']%2==0 for r in rows),odd_contexts=sum(r['n']%2==1 for r in rows),min_n=min(r['n'] for r in rows),max_n=max(r['n'] for r in rows),global_linear_contexts=sum(r['global_linear'] for r in rows),negative_certificates=sum(r['loss_budget'] is not None for r in rows),prior_grid_rows_reproduced=len(olds['curves']),prior_grid_context_evaluations=len(olds['curves'])*len(rows),all_previous_radii_equal=True,scope='Exact conditional scalar-box result over all nonnegative source/control radii; not physical error estimates, new data, or a generic identity for all interval inputs.')
# Keep deterministic full-precision machine-readable rows.
for n,obj in [('FRONTIER',rows),('SUMMARY',summary)]: (OUT/(n+'.json')).write_text(json.dumps(obj,indent=2,sort_keys=True)+'\n')
print(json.dumps(summary,indent=2))
