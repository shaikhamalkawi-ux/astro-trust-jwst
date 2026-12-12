from fractions import Fraction as F
from pathlib import Path
from itertools import combinations, product
from collections import defaultdict
import io, zipfile, json, hashlib, statistics, sys
root=Path(__file__).resolve().parent; out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=False)
def sha(x): return hashlib.sha256(x).hexdigest()
def checked(data,h):
    assert sha(data)==h
    z=zipfile.ZipFile(io.BytesIO(data));assert z.testzip() is None
    for line in z.read('SHA256SUMS.txt').decode().splitlines():
        h,p=line.split(maxsplit=1);assert sha(z.read(p.strip()))==h
    return z
z=checked((root/'inherited/91ANAS_J18_FullDomainFrontier_Reproducibility.zip').read_bytes(),'b5fa2b5e746a6e5f9f723978a71b96c3e5535290173cc5182d12e360b815a28d')
rows=json.loads(z.read('results/base/FRONTIER.json'))
z17=checked(z.read('inherited/91ANAS_J17_ContrastError_Reproducibility.zip'),'a60e4c0a110b708a397fe007f1d6017c9585983df3f21c4a94b0aae34e535e36')
p4=checked(z17.read('inherited/91ANAS_WS29_P4_ExactJointSupport_Evidence.zip'),'765bfd440168baa019f8a4d6756df4dfac81f9ff2fc2fc87e398d16f9617e218')
p2=checked(p4.read('91ANAS_WS29_P2_NaturalCompletion_and_ExactSupport_Evidence.zip'),'aa0def618391183017daebda31ee435ce93b0bfeac757254e211d2495911851b')
p1=checked(p2.read('PARENT_WS29_P1R1.zip'),'d41ae98742bebcf4779ff14a23b2aa982c8b0968b4af3f1a46b4c59d0e462038')
sources={r['candidate_index']:r for r in json.loads(p1.read('analysis/SOURCE_ADMISSION.json')) if r['admitted']}
plan=json.loads(p2.read('PLAN.json'));assert '29 core' in plan['fixed_inputs']
packets=json.loads(p2.read('results/PACKETS.json')); g=defaultdict(list)
for p in packets:g[p['candidate_index'],p['variant']].append((p['control_x'],p['control_y']))
assert len(g)==44 and len(sources)==22 and len(packets)==5468
# Enclosing disks radius 10; strict disjointness in each context only.
sc=[];cc=[]
for (i,v),ps in g.items():
    a=sources[i];sc.extend((x-a['x'])**2+(y-a['y'])**2 for x,y in ps)
    cc.extend((x-X)**2+(y-Y)**2 for (x,y),(X,Y) in combinations(ps,2))
assert min(sc)>400 and min(cc)>400
T=F(1,10**10); n=29; factor=8*n
# independently recompute J18 maxima from original intervals using Type-7 rank positions
pg=defaultdict(list)
for p in packets:pg[p['candidate_index'],p['variant']].append([[F(t) for t in x] for x in p['branch_aperture_intervals']])
def q95(x):
    x=sorted(x); k,r=divmod(19*(len(x)-1),20);return ((20-r)*x[k]+r*x[min(k+1,len(x)-1)])/20
def upper(s,lo,hi):
    L,U=statistics.median(lo),statistics.median(hi)
    return max(abs(s-m)-q95([max(F(0),a-m,m-b) for a,b in zip(lo,hi)]) for m in (L,U))
branch=['OFF','MEDIAN','AUTOPARAM']; results=[]; tests=0
for r in rows:
    i,j=map(branch.index,r['pair'].split('__TO__')); p=pg[r['candidate_index'],r['variant']]; s=F(r['s']);m=F(r['M0']);lo=[x[j][0]-x[i][1] for x in p];hi=[x[j][1]-x[i][0] for x in p]
    assert len(p)==r['n'] and upper(s,lo,hi)==m and r['global_linear']
    loss=-T-m; b=loss/factor if loss>0 else None
    for e in [F(0),F(1,10**6),F(1,10**5),F(1,10**4),F(1,1000)]+([b] if b else []):
        a=4*n*e; w=max(upper(s-a,[x-a for x in lo],[x+a for x in hi]),upper(s+a,[x-a for x in lo],[x+a for x in hi]));assert w==m+factor*e; tests+=1
    results.append(dict(candidate_index=r['candidate_index'],variant=r['variant'],pair=r['pair'],M0=str(m),uniform_pixel_radius_loss=str(b) if b else None))
# Direct enumeration of synthetic aperture completions: independently bounded accepted pixel errors,
# unknowns bracketed by values outside all accepted samples. Test both endpoints and offsets.
# For even and odd annuli, skip cases with unbounded original median.
fixtures=0; evaluations=0; offset_checks=0
for total in range(3,7):
    for k in range(0,(total-1)//2+1):
        a,b=(total-1)//2,total//2
        if a-k<0 or b>=total-k:continue
        for sky in [tuple(F(i) for i in range(total-k)),tuple(F((i%3)-1) for i in range(total-k))]:
            core=[F(2),F(3)]; n0=len(core); sv=sorted(sky);mn=(sv[a-k]+sv[b-k])/2;mx=(sv[a]+sv[b])/2; orig=(sum(core)-n0*mx,sum(core)-n0*mn)
            for lo,hi in [(F(-1,3),F(1,3)),(F(5),F(6)),(F(-4),F(-4)),(F(-2),F(1))]:
                vals=[]
                for zc in product([lo,hi],repeat=n0):
                    for za in product([lo,hi],repeat=len(sky)):
                        obs=[x+y for x,y in zip(sky,za)]; cs=sum(x+y for x,y in zip(core,zc));lower=min(obs)-1;upper_=max(obs)+1
                        for zm in product([lower,upper_],repeat=k):
                            vals.append(cs-n0*statistics.median(obs+list(zm))); evaluations+=1
                assert (min(vals),max(vals))==(orig[0]-n0*(hi-lo),orig[1]+n0*(hi-lo));fixtures+=1
                if lo==hi:assert (min(vals),max(vals))==orig;offset_checks+=1
limits=[F(r['uniform_pixel_radius_loss']) for r in results if r['uniform_pixel_radius_loss'] is not None];assert len(limits)==45
example=next(r for r in results if r['candidate_index']==8 and r['variant']=='dilate5' and r['pair']=='OFF__TO__MEDIAN')
summary=dict(contexts=len(results),certificates=len(limits),common_core_pixels=n,scalar_growth_per_uniform_pixel_radius=factor,source_control_distance_checks=len(sc),control_pair_distance_checks=len(cc),minimum_source_distance_squared=min(sc),minimum_control_distance_squared=min(cc),direct_expanded_scalar_replays=tests,synthetic_fixtures=fixtures,synthetic_vertex_evaluations=evaluations,offset_invariance_fixtures=offset_checks,min_loss=str(min(limits)),median_loss=str(statistics.median(limits)),max_loss=str(max(limits)),source8=example,retention=[{'epsilon':str(e),'count':sum(x>e for x in limits)} for e in [F(0),F(1,10**6),F(1,10**5),F(1,20000),F(1,10000),F(1,1000)]],scope='Hypothetical independent bounded perturbations of accepted RATE pixels and free finite missing-annulus values, fixed stencils and gates; no measured physical error, no new FITS or exposure, no cross-context or raw-pipeline joint realizability.')
for name,obj in [('PIXEL_LIMITS',results),('SUMMARY',summary)]: (out/(name+'.json')).write_text(json.dumps(obj,indent=2,sort_keys=True)+'\n')
print(json.dumps(summary,indent=2))
