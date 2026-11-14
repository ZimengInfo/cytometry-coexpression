"""Original saved-table plotting calculations; path-only wrapper, no model fitting."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from incomplete_panel_cytometry._execution import external_output
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--results-dir',required=True,type=Path)
parser.add_argument('--output-dir',required=True,type=Path)
args=parser.parse_args()
RESULTS=args.results_dir.resolve()
FIG=external_output(args.output_dir,Path(__file__).resolve().parents[1])
PAIR_NAMES={'CD34_CD117':'CD34 / CD117','CD13_CD33':'CD13 / CD33','CD34_HLADR':'CD34 / HLA-DR',
            'KLRG1_TIGIT':'KLRG1 / TIGIT','CD57_CD28':'CD57 / CD28','CD27_TIM3':'CD27 / TIM-3'}
THREE=[('conditional_independence','Conditional independence','o'),('constant_reference_odds','Constant reference odds','s'),('marginally_constrained_reference','HGB association projection','D')]
def save(fig,name):
 fig.tight_layout()
 fig.savefig(FIG/(name+'.pdf'),bbox_inches='tight')
 fig.savefig(FIG/(name+'.png'),dpi=220,bbox_inches='tight')
 plt.close(fig)
p=pd.read_csv(RESULTS/'INDIVIDUAL_RESULTS.csv')
order=[(a,pair,q) for a in ['01B_002','12B_012','24B_023'] for pair in ['KLRG1_TIGIT','CD57_CD28','CD27_TIM3'] for q in [.5,.75]]
y=np.arange(len(order));fig,ax=plt.subplots(figsize=(7.7,7.7))
for off,(control,label,marker) in zip([-.17,0,.17],[('conditional_independence','HGB minus independence','o'),('constant_reference_odds','HGB minus constant odds','s'),('knn_association_projection_generic','HGB minus kNN association','^')]):
 vals=[]
 for a,pair,q in order:
  d=p[(p.acquisition==a)&(p.pair==pair)&(p['quantile']==q)].set_index('method')
  vals.append(d.loc['marginally_constrained_reference','abs_error_pp']-d.loc[control,'abs_error_pp'])
 ax.plot(vals,y+off,linestyle='none',marker=marker,markersize=4.5,label=label)
ax.axvline(0,linestyle='--',linewidth=.8)
ax.set_yticks(y,[a+' | '+PAIR_NAMES[pair]+(' | 50th' if q==.5 else ' | 75th') for a,pair,q in order],fontsize=8)
ax.invert_yaxis(); ax.set_xlabel('Difference in absolute frequency error (percentage points)\nNegative values favor the HGB association projection',fontsize=10)
ax.legend(loc='upper center',bbox_to_anchor=(.5,-.10),fontsize=9,frameon=False)
save(fig,'fig3_public_contrasts')
# Prespecified strata; this illustrative context is selected after evaluation.
s=pd.read_csv(RESULTS/'SUBGROUP_DIAGNOSTICS.csv')
s=s[(s.acquisition=='12B_012')&(s.pair=='CD27_TIM3')&(s['quantile']==.5)&(s.method=='marginally_constrained_reference')].sort_values('stratum')
fig,ax=plt.subplots(figsize=(7,3.7))
ax.bar(s.stratum,s.signed_error_pp)
ax.axhline(0,linestyle='--',linewidth=.8)
ax.set_xticks(s.stratum,[f'Stratum {int(r.stratum)+1}\n{int(r.observed_count):,} / {int(r.n):,}' for _,r in s.iterrows()],fontsize=9)
ax.set_ylabel('Signed frequency error (percentage points)')
ax.set_title('12B_012 | CD27 / TIM-3 | reference median',fontsize=11)
save(fig,'figS1_subgroup_cancellation')
