"""Brute-force endpoint and interior grid checks; independent rational objective."""
from fractions import Fraction as F
from itertools import product
from statistics import median
from random import Random
from pathlib import Path
from solve_outer_regions import solve
from verify_outer_regions import check_tree
import json
rng=Random(20261215);count=0;vertices=0;interior=0;checks=0
for n in range(1,10):
 for trial in range(40):
  l=[rng.randrange(-8,9) for _ in range(n)];u=[x+rng.randrange(0,10) for x in l]
  def f(v):
   m=median([F(x) for x in v]);a=sorted(abs(F(x)-m) for x in v);h=F(19,20)*(n-1);k=int(h);return m+a[k]+(h-k)*(a[min(k+1,n-1)]-a[k])
  cert=solve(l,u);check_tree(l,u,cert);pred=F(cert['max_num'],20)
  verts=list(product(*zip(l,u)));vertices+=len(verts);require=max(map(f,verts))==pred
  assert require,(l,u,pred)
  if n<=5:
   grid=list(product(*[(F(a),F(a+b,2),F(b)) for a,b in zip(l,u)]));interior+=len(grid);assert max(map(f,grid))==pred
  for _ in range(10):
   v=[F(a)+F(rng.randrange(101),100)*(b-a) for a,b in zip(l,u)];assert f(v)<=pred;checks+=1
  count+=1
qa=dict(status='PASS',boxes=count,endpoint_vectors=vertices,three_point_grid_vectors=interior,random_interior_vectors=checks)
Path('results/SMALL_BOX_QA.json').write_text(json.dumps(qa,indent=2,sort_keys=True)+'\n');print(qa)
