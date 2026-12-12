#!/usr/bin/env python3
"""Replay P4 and J16–J19 from the public numerical ledger archive.
No network, optimizer search, FITS reprocessing, or new scientific admission.
Only the archive hash constants are rebound in temporary copies of the verified original scripts.
"""
import argparse, hashlib, io, json, os, re, subprocess, sys, tempfile, zipfile
from pathlib import Path

DATA=Path(__file__).resolve().parent

def sha(b): return hashlib.sha256(b).hexdigest()
def require(ok, message):
    if not ok: raise ValueError(message)
def checked(data, expected=None):
    if expected is not None: require(sha(data)==expected,'Archive SHA-256 mismatch')
    z=zipfile.ZipFile(io.BytesIO(data))
    require(z.testzip() is None,'Archive CRC failure')
    names=z.namelist();require(len(names)==len(set(names)),'Duplicate archive member')
    for line in z.read('SHA256SUMS.txt').decode().splitlines():
        h,n=line.split(None,1);require(sha(z.read(n.lstrip('* ')))==h,'Manifest mismatch: '+n)
    return z

def member(z, suffix):
    matches=[n for n in z.namelist() if n.endswith(suffix)]
    require(len(matches)==1,'Ambiguous archive member: '+suffix)
    return z.read(matches[0])

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data',type=Path,default=DATA/'ASTRO_TRUST_J20_Public_Ledgers.zip')
    p.add_argument('--source-root',type=Path,default=DATA.parent/'replay')
    p.add_argument('output',type=Path,help='New directory; existing output is never overwritten')
    p.add_argument('--stage',choices=['all','p4','j16','j17','j18','j19'],default='all',help='Run one stage separately when execution time is limited')
    a=p.parse_args();require(not sys.flags.optimize,'Do not run with Python -O: original assertions are essential')
    ROOT=a.source_root.resolve();LOCK=json.loads((ROOT/'SOURCE_LOCK.json').read_text())
    bundle=checked(a.data.read_bytes(),'7b409aa2630fc0fb5807fb19b3f63ebc8f1944e13b2a6049052a72ff32026113')
    public=json.loads(bundle.read('PUBLIC_LOCK.json'));require(public['original_source_sha256']==LOCK['sources'],'source lock mismatch')
    raw={};z={}
    def add(tag,data):
        raw[tag]=data;z[tag]=checked(data,public['containers'][tag]['public_sha256'])
    add('j18',bundle.read('J18_PUBLIC_INPUT.zip'));add('ep1',bundle.read('EP1_PUBLIC_MAXIMA.zip'))
    add('j17',z['j18'].read('inherited/91ANAS_J17_ContrastError_Reproducibility.zip'))
    add('p4',z['j17'].read('inherited/91ANAS_WS29_P4_ExactJointSupport_Evidence.zip'))
    add('p2',z['p4'].read('91ANAS_WS29_P2_NaturalCompletion_and_ExactSupport_Evidence.zip'));add('p1',z['p2'].read('PARENT_WS29_P1R1.zip'))
    for path,rec in public['leaf_files'].items():
        tag,n=path.split('/',1);data=z[tag].read(n);require(sha(data)==rec['sha256'] and len(data)==rec['bytes'],'leaf mismatch: '+path)
    for tag,rec in LOCK['sources'].items():
        for name,h in rec['scripts'].items():require(sha((ROOT/tag/name).read_bytes())==h,'Original source mismatch: '+tag+'/'+name)
    replacements={v['original_sha256']:v['public_sha256'] for v in public['containers'].values()}
    pat=re.compile('|'.join(map(re.escape,replacements)));rev={v:k for k,v in replacements.items()};rpat=re.compile('|'.join(map(re.escape,rev)))
    archives={'p4':z['p4'],'j17':z['j17'],'j18':z['j18'],'j16':None,'j19':None}
    output=a.output.resolve();output.mkdir(parents=True,exist_ok=False)
    result={'status':'IN_PROGRESS','scope':'Public ledger-level arithmetic replay only, not FITS or physical validation','requested_stage':a.stage,'original_scripts_verified':sum(len(x['scripts']) for x in LOCK['sources'].values()),'commands':[],'comparisons':[],'leaf_files_verified':len(public['leaf_files']),'source_rebinding':[]}
    def save(): (output/'REPLAY_REPORT.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    save()
    try:
        with tempfile.TemporaryDirectory(prefix='astro-trust-replay-') as tmp:
            work=Path(tmp)
            for tag,z in archives.items():
                d=work/tag;d.mkdir()
                for name in LOCK['sources'][tag]['scripts']:
                    before=(ROOT/tag/name).read_text();after,n=pat.subn(lambda m:replacements[m.group()],before)
                    require(rpat.sub(lambda m:rev[m.group()],after)==before,'non-hash modification');(d/name).write_text(after)
                    result['source_rebinding'].append({'script':tag+'/'+name,'hash_substitutions':n,'temporary_sha256':sha(after.encode())})
            def put(path,data):path.parent.mkdir(exist_ok=True,parents=True);path.write_bytes(data)
            p4=work/'p4';pn='91ANAS_WS29_P2_NaturalCompletion_and_ExactSupport_Evidence.zip';p4n='91ANAS_WS29_P4_ExactJointSupport_Evidence.zip'
            put(p4/pn,raw['p2']);put(p4/'JOINT_SUPPORT.json',archives['p4'].read('JOINT_SUPPORT.json'))
            for tag in ('j16','j17'):put(work/tag/'inherited'/p4n,raw['p4'])
            put(work/'j16/inherited/91ANAS_J13_EP1_EditorialConcentration_AuthorReview.zip',raw['ep1'])
            put(work/'j17/inherited/J16_BOUNDS.json',archives['j17'].read('inherited/J16_BOUNDS.json'))
            put(work/'j18/inherited/91ANAS_J17_ContrastError_Reproducibility.zip',raw['j17'])
            put(work/'j19/inherited/91ANAS_J18_FullDomainFrontier_Reproducibility.zip',raw['j18'])
            def run(tag,script,*args):
                label=tag+'/'+script;log=output/(tag+'_'+script+'.log')
                env=os.environ.copy();env.pop('PYTHONOPTIMIZE',None)
                with log.open('w') as f:
                    cp=subprocess.run([sys.executable,'-B',str(work/tag/script),*map(str,args)],cwd=work/tag,stdout=f,stderr=subprocess.STDOUT,env=env,timeout=600)
                result['commands'].append({'script':label,'returncode':cp.returncode,'log':log.name});save();require(cp.returncode==0,'Command failed: '+label+'; see '+log.name);return log
            def compare(tag,produced,expected):
                a=produced.read_bytes();ok=sha(a)==public['expected_output_sha256'][tag][expected]
                result['comparisons'].append({'stage':tag,'member':expected,'sha256':sha(a),'byte_identical':ok});save();require(ok,'Output mismatch: '+tag+'/'+expected)
            if a.stage in ('all','p4'):
                log=run('p4','verify_joint_exact.py',p4/'91ANAS_WS29_P2_NaturalCompletion_and_ExactSupport_Evidence.zip',p4/'JOINT_SUPPORT.json')
                proof=json.loads(log.read_text());require(proof['witness_cost']==412 and proof['exact_lower_bound']=='412','P4 optimum field mismatch')
                result['p4_proof']=proof;save()
                log=run('p4','test_rejection.py');require('5/5 PASS_REJECTED' in log.read_text(),'P4 tamper checks did not complete')
            for tag in ['j16','j17','j18','j19']:
                if a.stage not in ('all',tag): continue
                d=work/tag;out=output/tag
                if tag=='j16':
                    p4z=d/'inherited/91ANAS_WS29_P4_ExactJointSupport_Evidence.zip';ep1=d/'inherited/91ANAS_J13_EP1_EditorialConcentration_AuthorReview.zip'
                    run(tag,'benchmark.py',p4z,ep1,out)
                    run(tag,'verify_benchmark.py',p4z,ep1,out,output/'j16_check')
                    for n in ['SUMMARY.json','BOUNDS.json','PLANS.json']: compare(tag,out/n,'results/'+n)
                    compare(tag,output/'j16_check/VERIFY.json','results/VERIFY.json')
                elif tag=='j17':
                    p4z=d/'inherited/91ANAS_WS29_P4_ExactJointSupport_Evidence.zip';b=d/'inherited/J16_BOUNDS.json'
                    if a.stage=='all': require(b.read_bytes()==(output/'j16/BOUNDS.json').read_bytes(),'J16→J17 handoff mismatch')
                    run(tag,'stress.py',p4z,b,out);run(tag,'verify_stress.py',p4z,b,out,output/'j17_check')
                    for n in ['SUMMARY.json','RADII.json']: compare(tag,out/n,'results/'+n)
                    compare(tag,output/'j17_check/VERIFY.json','results/VERIFY.json')
                elif tag=='j18':
                    run(tag,'frontier.py',out);run(tag,'verify_frontier.py',out,output/'j18_check')
                    for n in ['SUMMARY.json','FRONTIER.json']: compare(tag,out/n,'results/base/'+n)
                    for n in ['VERIFY.json','SHARPNESS.json']: compare(tag,output/'j18_check'/n,'results/check/'+n)
                else:
                    run(tag,'audit_pixel_bridge.py',out)
                    for n in ['SUMMARY.json','PIXEL_LIMITS.json']: compare(tag,out/n,'results/'+n)
        result['status']='PASS';save();print('PASS:',len(result['commands']),'commands;',len(result['comparisons']),'byte-identical JSON files; requested stage completed')
    except Exception as e:
        result['status']='FAIL';result['error']=str(e);save();raise
if __name__=='__main__':main()
