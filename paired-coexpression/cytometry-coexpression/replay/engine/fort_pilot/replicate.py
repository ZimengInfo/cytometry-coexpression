"""Run both analyses on a new, validated six-endpoint cohort in a fresh directory."""
import argparse
from pathlib import Path
import pandas as pd
import analyze, sensitivity, verify

def main():
    if not __debug__:
        raise ValueError("Use ordinary Python with assertions enabled.")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=Path,help='New cohort in the input_counts.csv schema')
    p.add_argument('output',type=Path,help='A new directory. Must not already exist.')
    args=p.parse_args()
    here=args.output.resolve()
    cols=['donor','specimen','instrument','parent','marker_A','marker_B',
          'CD3_count','parent_count','pp','pn','np','nn']
    t=pd.read_csv(args.input,dtype={'donor':str,'specimen':str})
    if t.columns.tolist()!=cols:
        raise ValueError('Expected columns in this order '+str(cols))
    if (t.groupby(['donor','instrument','parent']).size()!=3).any():
        raise ValueError("Expected three plots in each donor, instrument and parent.")
    here.mkdir(parents=True,exist_ok=False)
    analyze.HERE=sensitivity.HERE=here
    analyze.validate(t,require_fort=False)
    # Canonical ordering makes seeded masking independent of input row order.
    t=t.sort_values(cols[:6],key=lambda s: -s.map({'navios':1,'lx':0}) if s.name=='instrument' else s)
    t.to_csv(here/'input_counts.csv',index=False)
    analyze.run(require_fort=False)
    table=pd.read_csv(here/'exact_bounds.csv',dtype={'donor':str,'specimen':str})
    sensitivity.gap_analysis(table,fort=False)
    sensitivity.bridge(table)
    verify.audit(here,fort=False)
    print("Results saved in",here)

if __name__=='__main__':
    main()
