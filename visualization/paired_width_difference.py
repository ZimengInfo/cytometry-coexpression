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
O=external_output(args.output_dir,Path(__file__).resolve().parents[1])
p=pd.read_csv(RESULTS/'PAIRED_COMPARISONS.csv')
acqs=['01B_002','12B_012','24B_023'];x=np.arange(len(acqs))
fig,ax=plt.subplots(figsize=(8.8,4.4))
for i,a in enumerate(acqs):
 y=p[(p.acquisition==a)&(p.control_partition=='source_tree_depth2')].sort_values('mask').multi_minus_own_pp.to_numpy()
 ax.scatter(i+np.linspace(-.18,.18,len(y)),y,s=21,label=a)
 ax.hlines(float(y.mean()),i-.28,i+.28,linewidth=2)
ax.axhline(0,linestyle='--',linewidth=1)
ax.set_xticks(x,acqs);ax.set_xlim(-.5,2.5);ax.set_ylim(-.1,1.35)
ax.set_ylabel('Full-family minus standalone width\n(percentage points; positive favors standalone)')
ax.set_title('All 90 paired masks favor the fixed shallow standalone procedure')
fig.tight_layout()
for ext in ['pdf','png']:fig.savefig(O/f'paired_width_difference.{ext}',dpi=180)
plt.close(fig)
