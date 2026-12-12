#!/usr/bin/env python3
"""Independent verifier must reject five malformed certificates."""
import copy, json, subprocess, sys, tempfile
from pathlib import Path
root=Path(__file__).resolve().parent
r=json.loads((root/'JOINT_SUPPORT.json').read_text()); cases=[]
t=copy.deepcopy(r);t['selection'][0]['missing_offsets_21x21']=[];cases.append(('removed_offset',t))
t=copy.deepcopy(r);t['rational_lower_bound']='413';cases.append(('inflated_lower_bound',t))
t=copy.deepcopy(r);t['contexts'][0]['dual_lambda']='-1';cases.append(('negative_multiplier',t))
t=copy.deepcopy(r);t['selection'].append(copy.deepcopy(t['selection'][0]));cases.append(('duplicate_centre',t))
t=copy.deepcopy(r);t['contexts'][0]['final_exact']+=1;cases.append(('altered_support',t))
with tempfile.TemporaryDirectory() as d:
    for name,bad in cases:
        p=Path(d)/'bad.json'; p.write_text(json.dumps(bad))
        result=subprocess.run([sys.executable,str(root/'verify_joint_exact.py'),str(root/'91ANAS_WS29_P2_NaturalCompletion_and_ExactSupport_Evidence.zip'),str(p)],capture_output=True,text=True)
        if result.returncode==0: raise RuntimeError('Accepted '+name)
        print(name+': PASS_REJECTED')
print('5/5 PASS_REJECTED')
