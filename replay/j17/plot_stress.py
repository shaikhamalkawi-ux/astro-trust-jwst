"""Figure from exact threshold ledger (no interpolation of observations)."""
from pathlib import Path
import json,sys
from fractions import Fraction as F
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=json.loads(Path(sys.argv[1]).read_text());out=Path(sys.argv[2]);plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42})
fig,ax=plt.subplots(figsize=(6.9,2.65));fig.subplots_adjust(left=.10,right=.985,top=.94,bottom=.22)
for label,radii,col,ls in [('Source only / controls only',[F(r['source_only_loss']) for r in R],'#477ba8','-'),('Source + controls (exact)',[F(r['combined_loss']['radius']) for r in R],'#397e69','-'),('Source + controls (norm-only bound)',[F(r['source_only_loss'])/4 for r in R],'#929aa3','--')]:
 x=sorted(set([F(0),*radii,F(33,1000)]));y=[sum(r>e for r in radii) for e in x];ax.step([float(e)*1000 for e in x],y,where='post',color=col,ls=ls,lw=1.7,label=label)
ax.set_xlim(0,33);ax.set_ylim(0,47);ax.set_yticks([0,10,20,30,40,45]);ax.set_xlabel(r'Additional contrast error radius ($10^{-3}$ DN/s)');ax.set_ylabel('Certificates retained');ax.legend(loc='upper right',fontsize=8,frameon=False);ax.spines[['top','right']].set_visible(False);ax.grid(axis='y',alpha=.17);fig.savefig(out,metadata={'CreationDate':None,'ModDate':None});plt.close(fig)
