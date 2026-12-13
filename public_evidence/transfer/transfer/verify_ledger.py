"""Read-only review of stored scalar interval and witness ledgers (not RATE-level verification)."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from pathlib import Path
import json, sys

T=F(1,10**10)
PAIRS={'OFF__TO__MEDIAN':(0,1),'OFF__TO__AUTOPARAM':(0,2),'MEDIAN__TO__AUTOPARAM':(1,2)}
SLOTS={'PRIMARY_1':(84,2091,168,{'OPPOSING_COMPLETIONS':84}), 'PRIMARY_2':(108,1,0,{'HOLD_INSUFFICIENT_OR_UNBOUNDED':108}), 'SECONDARY_DETECTOR':(132,548,29,{'CERTIFIED_NOT_ABOVE':19,'OPPOSING_COMPLETIONS':5,'HOLD_INSUFFICIENT_OR_UNBOUNDED':108})}

def need(ok,msg):
    if not ok: raise ValueError(msg)
def med(v):
    x=sorted(v);return (x[(len(x)-1)//2]+x[len(x)//2])/2
def q95(v):
    x=sorted(v);h=F(19,20)*(len(x)-1);k=int(h);w=h-k
    return (1-w)*x[k]+w*x[min(k+1,len(x)-1)]
def margin(s,v):
    c=med(v);return abs(s-c)-q95([abs(x-c) for x in v])
def key(row): return row['candidate_index'],row['variant']
def ckey(row): return *key(row),row['pair']
def verify(root,expected):
    def load(name):return json.loads((root/'exact'/f'{name}.json').read_text())
    P=defaultdict(list);W=defaultdict(list);S={}
    packets,contexts,support,witnesses=map(load,['PACKETS','CONTEXTS','SUPPORT','WITNESSES'])
    for r in packets:P[key(r)].append(r)
    for r in witnesses:W[ckey(r)].append(r)
    for r in support:
        k=key(r);need(k not in S,'duplicate support');S[k]=r
    need(len({ckey(r) for r in contexts})==len(contexts),'duplicate contexts')
    need(set(P)<=set(S),'orphan packet')
    need({ckey(r) for r in contexts}=={(*k,p) for k in S for p in PAIRS},'context coverage')
    need(set(W)<={ckey(r) for r in contexts},'orphan witness')
    for k,r in S.items():
        need(len(P[k])==r['admitted_controls'],'control count')
        need(len({(p['control_x'],p['control_y']) for p in P[k]})==len(P[k]),'duplicate packet')
        need(sum(not p['missing_offsets_21x21'] for p in P[k])==r['exact_controls'],'complete controls')
    states=Counter(); endpoints=0; wc=0
    for r in contexts:
        k=key(r);rows=P[k];i,j=PAIRS[r['pair']];source=F(r['source_delta']);ws=W[ckey(r)]
        need(r['n_all_controls']==len(rows) and r['n_exact_controls']==S[k]['exact_controls'],'context denominator')
        need(r['complete_reference_eligible']==(r['n_exact_controls']>=30),'complete reference gate')
        intervals=[]
        for p in rows:
            a,b=p['branch_aperture_intervals'][i],p['branch_aperture_intervals'][j]
            if a is None or b is None:intervals.append(None);continue
            al,au=map(F,a);bl,bu=map(F,b);need(al<=au and bl<=bu,'invalid branch interval');intervals.append((bl-au,bu-al))
        if len(intervals)<30 or any(t is None for t in intervals):
            need(r['state']=='HOLD_INSUFFICIENT_OR_UNBOUNDED' and r['upper_exact'] is None and not ws,'HOLD mismatch')
            states[r['state']]+=1;continue
        l,u=zip(*intervals);centres=med(l),med(u)
        # Type-7 Q95 shortcut: n>=30 meets the even-sample threshold.
        n=len(l);need(n%2 or F(19,20)>=F(n//2,n-1),'shortcut condition')
        upper=[abs(source-c)-q95([max(F(0),a-c,c-b) for a,b in intervals]) for c in centres];M=max(upper)
        need([str(c) for c in centres]==r['endpoint_centers'] and list(map(str,upper))==r['endpoint_margins'] and M==F(r['upper_exact']),'endpoint mismatch')
        endpoints+=2; seen={}
        for w in ws:
            v=list(map(F,w['contrasts_exact']));need(len(v)==len(intervals) and all(a<=x<=b for (a,b),x in zip(intervals,v)),'witness outside box')
            m=margin(source,v);need(m==F(w['margin_exact']) and w['kind'] not in seen,'witness margin or duplicate');seen[w['kind']]=m;wc+=1
        need(seen.get('ATTAINING_UPPER')==M,'upper witness missing')
        state='CERTIFIED_NOT_ABOVE' if M<-T else 'OPPOSING_COMPLETIONS' if M>T and seen.get('NEGATIVE_COMPLETION',F(0))<-T else None
        need(state is not None and r['state']==state,'unexpected state in frozen panel')
        need(set(seen)==({'ATTAINING_UPPER'} if state=='CERTIFIED_NOT_ABOVE' else {'ATTAINING_UPPER','NEGATIVE_COMPLETION'}),'witness-kind mismatch')
        states[state]+=1
    ectx,epack,ewit,estate=expected;summary=load('SUMMARY')
    need((len(contexts),len(packets),wc,dict(states))==(ectx,epack,ewit,estate),'locked outcome mismatch')
    need(dict(states)==summary['states'] and endpoints==summary['endpoint_attainment_checks'] and wc==summary['witness_vectors'],'summary mismatch')
    return dict(contexts=len(contexts),packets=len(packets),support_contexts=len(support),endpoint_checks=endpoints,witness_vectors=wc,states=dict(states))
def main():
    root=Path(__file__).resolve().parent/'ledgers';out={k:verify(root/k,v) for k,v in SLOTS.items()}
    print(json.dumps({'status':'PASS_STORED_SCALAR_LEDGER','slots':out,'scope':'Rechecks scalar intervals, median-endpoint margins and witness vectors; does not re-read FITS or recheck lifting to pixel values. The inherited RATE-level verifier and records are separate.'},indent=2,sort_keys=True))
if __name__=='__main__':main()
