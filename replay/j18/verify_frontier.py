"""Independent exact checker: original clamping construction vs frontier ledger.
The all-radii conclusion follows from the analytic monotone plateau argument,
not the finite test grid. No optimizer or generated detector data is used.
"""
from fractions import Fraction as F
from pathlib import Path
from itertools import combinations_with_replacement,product
from collections import Counter
import io,hashlib,json,zipfile,sys
root=Path(__file__).resolve().parent
rows=json.loads((Path(sys.argv[1])/'FRONTIER.json').read_text())
summary=json.loads((Path(sys.argv[1])/'SUMMARY.json').read_text())
out=Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=False)
archive=(root/'inherited/91ANAS_J17_ContrastError_Reproducibility.zip').read_bytes()
assert hashlib.sha256(archive).hexdigest()=='a60e4c0a110b708a397fe007f1d6017c9585983df3f21c4a94b0aae34e535e36'
with zipfile.ZipFile(io.BytesIO(archive)) as z:
    oldr=json.loads(z.read('results/RADII.json'));olds=json.loads(z.read('results/SUMMARY.json'));prior=json.loads(z.read('inherited/J16_BOUNDS.json'))
    p4=z.read('inherited/91ANAS_WS29_P4_ExactJointSupport_Evidence.zip')
assert hashlib.sha256(p4).hexdigest()=='765bfd440168baa019f8a4d6756df4dfac81f9ff2fc2fc87e398d16f9617e218'
with zipfile.ZipFile(io.BytesIO(p4)) as z: p2=z.read('91ANAS_WS29_P2_NaturalCompletion_and_ExactSupport_Evidence.zip')
assert hashlib.sha256(p2).hexdigest()=='aa0def618391183017daebda31ee435ce93b0bfeac757254e211d2495911851b'
with zipfile.ZipFile(io.BytesIO(p2)) as z:
    P=json.loads(z.read('results/PACKETS.json'));R=json.loads(z.read('results/CONTEXTS.json'));W=json.loads(z.read('results/WITNESSES.json'))
key=lambda a:(a['candidate_index'],a['variant'],a['pair'])
assert len({key(x) for x in rows})==len(rows)==132
lookup={key(x):x for x in R};base={key(x):F(x['exact']) for x in prior};radii={key(x):x for x in oldr}
T=F(1,10**10);p95=F(19,20)
def med(xs):
    v=sorted(xs);n=len(v);return (v[(n-1)//2]+v[n//2])/2
def q(xs,p):
    x=sorted(xs);a,b=divmod((len(x)-1)*p.numerator,p.denominator)
    return (x[a]*(p.denominator-b)+x[min(a+1,len(x)-1)]*b)/p.denominator

def attain(bounds,c):
    n=len(bounds);lo=sorted(a for a,b in bounds);hi=sorted(b for a,b in bounds);h=n//2
    if n%2:k=c
    else:
        t1=lo[h]-c;t2=c-hi[h-1]
        k=c-max(F(0),t1) if t1>=t2 else c+max(F(0),t2)
    v=[min(max(k,a),b) for a,b in bounds];assert med(v)==c and all(a<=x<=b for (a,b),x in zip(bounds,v))
    return v

def exact_upper(s,bounds,es,ec,p=p95):
    ex=[(a-ec,b+ec) for a,b in bounds];L=med([a for a,b in ex]);U=med([b for a,b in ex]);vals=[]
    for c in (L,U):
        v=attain(ex,c);ss=s+es if s>=c else s-es
        vals.append(abs(ss-c)-q([abs(x-c) for x in v],p))
    return max(vals)

def bound(row):
    r=lookup[key(row)];pairs={'OFF__TO__MEDIAN':(0,1),'OFF__TO__AUTOPARAM':(0,2),'MEDIAN__TO__AUTOPARAM':(1,2)};i,j=pairs[r['pair']];b=[]
    for p in P:
        if (p['candidate_index'],p['variant'])==key(r)[:2]:
            a=p['branch_aperture_intervals'];x=tuple(map(F,a[i]));y=tuple(map(F,a[j]));b.append((y[0]-x[1],y[1]-x[0]))
    assert len(b)==r['n_all_controls']==row['n'];return F(r['source_delta']),b

def check(row,s,b):
    n=len(b);L=med([a for a,z in b]);U=med([z for a,z in b]);assert F(row['s'])==s and F(row['L'])==L and F(row['U'])==U
    assert n%2==1 or p95*(n-1)>=n//2
    for c,label in ((L,'L'),(U,'U')):
        # Use the actual attaining vector for the base quantile.
        v=attain(b,c);raw=[max(F(0),a-c,c-z) for a,z in b];actual=q([abs(x-c) for x in v],p95)
        assert actual==q(raw,p95)==F(row['q'+label+'0'])
        fixed=[max(F(0),a-L) if label=='L' else max(F(0),U-z) for a,z in b]
        assert q(fixed,p95)==F(row['q'+label+'inf'])
    m=exact_upper(s,b,F(0),F(0));assert m==F(row['M0'])==base[key(row)]
    e=max([F(0)]+[L-z for a,z in b]+[a-U for a,z in b])/2;assert e==F(row['e_sat'])
    # At the finite saturation radius the clamped-vector result is the plateau + radius.
    plateau=exact_upper(s,b,F(0),e)-e
    assert plateau==F(row['Hinf'])==max(s-L-F(row['qLinf']),U-s-F(row['qUinf']))
    assert plateau==m and row['global_linear'] is True
    # Independent constructive spot checks, including asymmetric radii far beyond J17 grid.
    for es,ec in ((F(0),F(0)),(F(0),e),(F(1,100),F(1,1000)),(F(1,1000),F(1,100)),(e,F(0)),(e/3,e*2),(F(1),F(3))):
        assert exact_upper(s,b,es,ec)==m+es+ec
    if m<-T:
        slack=-T-m;assert F(row['loss_budget'])==slack
        old=radii[key(row)];assert F(old['source_only_loss'])==slack
        # Verify all four old threshold witnesses directly, plus asymmetric boundary and strict sides.
        for mode in ('control','combined'):
            for tag,target in (('loss',-T),('positive_boundary',T)):
                w=old[mode+'_'+tag];ec=F(w['radius']);es=ec if mode=='combined' else F(0);ss=F(w['source']);v=list(map(F,w['controls']))
                assert len(v)==n and s-es<=ss<=s+es and all(a-ec<=x<=z+ec for (a,z),x in zip(b,v))
                c=med(v);assert abs(ss-c)-q([abs(x-c) for x in v],p95)==target==m+es+ec==F(w['G'])
        assert exact_upper(s,b,slack/3,2*slack/3)==-T
        assert exact_upper(s,b,slack/6,slack/3)<-T
        assert exact_upper(s,b,slack,T-m)>T
    else: assert row['loss_budget'] is None
    return 7
checks=0; saved=None; nneg=0
for row in rows:
    s,b=bound(row);checks+=check(row,s,b)
    if row['loss_budget'] is not None:nneg+=1
    if saved is None:saved=(row,s,b)
assert nneg==45
# Independently check old opposing witness sign persistence (base box included in every expansion).
neg=pos=0
for w in W:
    r=next(x for x in rows if key(x)==key(w));s,b=bound(r);v=list(map(F,w['contrasts_exact']));assert len(v)==len(b) and all(a<=x<=z for (a,z),x in zip(b,v));m=med(v);g=abs(s-m)-q([abs(x-m) for x in v],p95)
    if w['label']=='NOT_ABOVE':assert g<-T;neg+=1
    else:assert w['label']=='ABOVE' and g>T;pos+=1
assert (neg,pos)==(132,87)
# Exact finite fixtures for upper-half rank invariance and sharp threshold.
intervals=list(combinations_with_replacement([F(-1),F(0),F(1)],2))
boxes=medians=rank_checks=quantile_checks=positive_gaps=0
for n in (2,3,4):
    for b in product(intervals,repeat=n):
        boxes+=1;L=med([a for a,z in b]);U=med([z for a,z in b]);h=n//2
        for c in sorted({L,(L+U)/2,U}):
            medians+=1;v=attain(b,c);raw=sorted(max(F(0),a-c,c-z) for a,z in b);res=sorted(abs(x-c) for x in v)
            if n%2:assert raw==res;start=0
            else:
                gamma=max(F(0),sorted(a for a,z in b)[h]-c,c-sorted(z for a,z in b)[h-1]);positive_gaps+=gamma>0;start=h
                assert res==[max(x,gamma) for x in raw]
            for j in range(start,n):assert raw[j]==res[j];rank_checks+=1
            pset={F(0),F(1,4),F(1,2),F(3,4),p95,F(1)}
            if n%2==0:pset.add(F(h,n-1))
            for p in pset:
                if n%2 or p*(n-1)>=h:assert q(raw,p)==q(res,p);quantile_checks+=1
# Sharpness at every chosen even n and representative probabilities below/at threshold.
examples=[]
for n in (2,4,6,20,100):
    h=n//2;threshold=F(h,n-1);b=[(F(0),F(2))]*h+[(F(4),F(6))]*h
    for p in sorted({F(0),threshold/2,threshold-F(1,100*(n-1)),threshold,p95}):
        v=q([F(0)]*h+[F(2)]*h,p);s=F(2)+(v+2)/2;ex=exact_upper(s,b,F(0),F(0),p)
        raw=s-2-v
        if p<threshold:assert raw>0 and ex<0 and raw==-ex
        else:assert ex==raw==0
        examples.append({'n':n,'p':str(p),'threshold':str(threshold),'source':str(s),'relaxed_Gmax':str(raw),'exact_Gmax':str(ex)})
# J17 counterexample: normalized maximum can genuinely grow.
b=[(F(x),F(x)) for x in (-1,0,1)];assert exact_upper(F(0),b,F(0),F(0))==-1 and exact_upper(F(0),b,F(0),F(1,10))==F(-22,25)
# Tamper tests on certificate fields; check does not trust stored bool or plateau.
rejected=[]
for field in ('M0','Hinf','qLinf','e_sat','global_linear'):
    row,s,b=saved;bad=dict(row);bad[field]=False if field=='global_linear' else str(F(row[field])+1)
    try:check(bad,s,b)
    except AssertionError:rejected.append(field)
assert len(rejected)==5
assert summary['global_linear_contexts']==len(rows) and summary['negative_certificates']==nneg
qa={'status':'PASS','original_contexts':len(rows),'actual_clamped_endpoint_checks':264,'asymmetric_radius_checks':checks,'threshold_witnesses_rechecked':nneg*4,'asymmetric_loss_and_strict_side_checks':nneg*3,'prior_negative_witnesses':neg,'prior_positive_witnesses':pos,'synthetic_boxes':boxes,'synthetic_medians':medians,'synthetic_positive_gap_medians':positive_gaps,'synthetic_rank_equalities':rank_checks,'synthetic_quantile_equalities':quantile_checks,'sharpness_fixtures':len(examples),'strict_sign_reversal_fixtures':sum(F(e['exact_Gmax'])<0 for e in examples),'counterexample_growth':True,'tamper_rejected':rejected}
for n,obj in [('VERIFY',qa),('SHARPNESS',examples)]: (out/(n+'.json')).write_text(json.dumps(obj,indent=2,sort_keys=True)+'\n')
print(json.dumps(qa,indent=2))
