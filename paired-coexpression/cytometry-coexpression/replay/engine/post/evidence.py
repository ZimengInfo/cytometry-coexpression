from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'code'))
from intake import *
import gzip,zipfile
from collections import Counter
from functools import lru_cache
from names import ENDS,AXES,gate_list,key,pop,quad
from seal import I,verify
from exact import SIZES
def scan(coh):
 folder=L/coh;verified=read(folder/'audit.json');ensure(all(sha(folder/k)==v for k,v in verified['output_hash'].items()),'cohort audit drift');a=pd.read_csv(folder/'all.csv');q=pd.read_csv(folder/'qc.csv',keep_default_na=False);b=pd.read_csv(folder/'checks.csv',keep_default_na=False);u=pd.read_csv(I/'keys.csv',keep_default_na=False);u=u[u.study==coh];ensure(len(a)==verified['rows']==len(q)==len(u)*12 and len(b)==len(u)*8,'closure');z=q.merge(a,on=COLUMNS[:6],how='outer',validate='one_to_one',indicator=True);ensure(z._merge.eq('both').all(),'QC key mismatch');z=z.drop(columns='_merge');ensure(z[['row_issue','event_issue']].eq('').all().all() and z['CD3_FCS'].eq(z.CD3_count).all() and z.parent_count.eq(z.events_replayed).all() and z[COLUMNS[-4:]].sum(axis=1).eq(z.parent_count).all() and z[['parent_intersection','CD3_diff','parent_diff','diff_pp','diff_pn','diff_np','diff_nn','no_quad','multi_quad']].eq(0).all().all(),'unresolved gate issue');ensure(b.difference.eq(b.x1-b.x2).all() and b.event_mismatch.eq(b.difference.abs()).all() and b.loc[~b.different_cuts,'difference'].eq(0).all(),'marker definitions');ensure((a.parent_count>0).all() and (a.CD3_count>=a.parent_count).all(),'parent size');
 if coh=='FORT':
  one=b[b.difference!=0];ensure(len(one)==1 and tuple(one.iloc[0][['instrument','parent','marker','difference']])==('lx','CD8','CD27',1),'original FORT marker discrepancy')
 prefix='' if coh=='FORT' else coh+'_';lookup={(prefix+d,prefix+s,inst,tv,fi) for (d,s,tv,fi) in u[['dID','sID','tvt','first']].itertuples(index=False,name=None) for inst in INSTR};
 for t in (z,b):
  ensure(set(t[['donor','specimen','instrument','tvt','first']].itertuples(index=False,name=None))==lookup,'join mismatch')
 return z,b

def qc():
 rows=[]
 for cohort in BATCHES:
  q,c=scan(cohort)
  for (tvt,first),x in q.groupby(['tvt','first'],sort=False):
   m=c[(c.tvt==tvt)&(c['first']==first)];name=cohort if cohort!='R1' else cohort+'_'+tvt;pref=dict(cohort=name,visit='first' if first else 'repeat_QC_only');n=x.specimen.nunique();nd=x.donor.nunique();ensure(n*12==len(x) and n*8==len(m) and (not first or nd==n==SIZES[name]),'unexpected size');
   def record(ty,inst,sub,**kw):
    ensure(len(sub)==n,'unexpected denominator');rows.append(dict(**pref,row_type=ty,instrument=inst,donors=nd,specimens=n,checked=n,valid=n,invalid=0,missing=0,ambiguous=0,**kw))
   for inst,z in x.groupby('instrument'):
    base=z.drop_duplicates(['donor','specimen']);record('CD3',inst,base,cd3_reported_sum=int(base.CD3_count.sum()),cd3_fcs_sum=int(base.CD3_FCS.sum()),cd3_fcs_nonzero_differences=int(base.CD3_diff.ne(0).sum()),cd4_cd8_overlap_events=int(base.parent_intersection.sum()))
    for (p,a,b),v in z.groupby(COLUMNS[3:6]):
     record('plot',inst,v,parent=p,marker_A=a,marker_B=b,reported_parent_sum=int(v.parent_count.sum()),replayed_parent_sum=int(v.events_replayed.sum()),parent_nonzero_differences=int(v.parent_diff.ne(0).sum()),nonclosing_tables=int(v[COLUMNS[-4:]].sum(axis=1).ne(v.parent_count).sum()),no_quadrant_events=int(v.no_quad.sum()),multiple_quadrant_events=int(v.multi_quad.sum()),**{'sum_'+tag:int(v[tag].sum()) for tag in COLUMNS[-4:]},**{'replay_mismatches_'+tag:int(v['diff_'+tag].ne(0).sum()) for tag in COLUMNS[-4:]})
   for (p,a,b),v in x.groupby(COLUMNS[3:6]):
    pair=v.groupby(['donor','specimen']).instrument.nunique();ensure(pair.eq(2).all(),'missing paired endpoint');record('paired_endpoint','both',pair,parent=p,marker_A=a,marker_B=b,paired_specimens=len(pair),missing_instrument=0,complete_case_loss=0,scored_donors=nd if first else 0)
   for (inst,p,marker),v in m.groupby(['instrument','parent','marker']):
    different=v.difference.ne(0);hist=' | '.join('delta '+str(i)+': '+str(j) for i,j in sorted(Counter(v.difference).items()));record('marker',inst,v,parent=p,shared_marker=marker,first_plot='CD27/CD28' if marker=='CD27' else 'CD57/CD27',second_plot='CD57/CD27' if marker=='CD27' else 'CD57/PD1',different_cutpoints=int(v.different_cuts.sum()),nonzero_differences=int(different.sum()),affected_donors=v.loc[different,'donor'].nunique(),signed_difference_histogram=hist,absolute_difference_sum=int(v.difference.abs().sum()),max_absolute_difference=int(v.difference.abs().max()),event_flag_disagreements=int(v.event_mismatch.sum()))
 d=pd.DataFrame(rows);first=['cohort','visit','row_type','instrument','parent','marker_A','marker_B','shared_marker','donors','specimens','checked','valid','invalid','missing','ambiguous'];return d[first+[k for k in d if k not in first]]

def inventory():
 verify();records=[];keys=pd.read_csv(I/'keys.csv',keep_default_na=False);m=read(I/'members.json');joins=read(I/'joins.json');paths=read(I/'paths.json')
 def add(section,cohort,scope,metric,value,unit='count',detail=''):
  records.append(dict(section=section,cohort=cohort,scope=scope,metric=metric,value=value,unit=unit,detail=detail))
 t=Counter((x[0].split('/')[0],x[0].split('/')[1],x[0].split('.')[-1]) for f in m if '.03-1-' in f for x in m[f]);ensure(len(joins)==len(keys)*2 and len({tuple(z['key']) for z in joins})==len(joins) and len({z['members']['fcs'][0]['sha'] for z in joins})==len(joins),'join uniqueness');expected={(*p,d) for p in keys[ID].itertuples(index=False,name=None) for d in INSTR};ensure({tuple(z['key']) for z in joins}==expected,'unexpected sample');ensure(len(paths)==6 and len(set(map(tuple,paths.values())))==1 and set(gate_list())<=set(next(iter(paths.values()))),'gate paths')
 for i in joins:
  a0=i['members'];ensure(i['status']=='ok' and all(len(a0[x])==1 for x in ('table','fcs','pb','gs','h5')),'member ambiguity');ta=a0['table'][0];ensure(ta['unique_paths']==ta['paths_n']==49 and all(ta['paths_ok']) and key(ta['sample'],'ungated')==tuple(i['key']),'gate coverage');ensure(a0['gs'][0]['version']=='2.16.0' and a0['pb'][0]['rectangles']==26 and not a0['pb'][0]['indices_present'] and a0['h5'][0]['data_shape']==[13,0],'gate scaffold')
 for cohort in BATCHES:
  q,c=scan(cohort);allkeys=keys[keys.study==cohort];js=[v for v in joins if v['key'][0]==cohort];distinct=allkeys.dID.nunique();first=allkeys[allkeys['first']];excess=len(allkeys)-len(first);ensure(len(first)==distinct==len(set(first.dID)) and allkeys.groupby('dID').tvt.nunique().eq(1).all(),'visit crosswalk');
  def tot(k,v,u='records',info=''):add('paired cohort',cohort,'all visits',k,int(v),u,info)
  tot('specimens',len(allkeys),'specimens');tot('unique_donors',distinct,'donors');tot('repeat_donors',(allkeys.groupby('dID').size()>1).sum(),'donors');tot('repeat_visits',excess,'specimens','QC only: same donor, later specimen. Never scored as a new donor.');tot('paired_specimens',len(js)//2,'specimens','One Navios and one CytoFLEX LX acquisition per specimen.');tot('acquisitions',len(js),'FCS');tot('validated_plots',len(q),'tables','Two parents by three signed quadrant plots per instrument. Includes repeats.');tot('event_verified_plots',q.event_issue.eq('').sum(),'tables');tot('full_six_endpoint_pairs',q.groupby('specimen').size().eq(12).sum(),'specimens');tot('cd3_events',q.drop_duplicates(['instrument','specimen']).CD3_count.sum(),'events','Sum over acquisitions for integrity only. No matching of cells across instruments.');tot('scored_donors',len(first),'donors','One visit per donor; R1 results are by split, not pooled.');tot('scored_plots',int(q['first'].sum()),'tables');tot('marker_comparisons',len(c),'comparisons');tot('different_cutpoints',c.different_cuts.sum(),'comparisons');tot('different_counts',c.difference.ne(0).sum(),'comparisons');tot('affected_donors',c[c.difference!=0].donor.nunique(),'donors');tot('affected_specimens',c[c.difference!=0].specimen.nunique(),'specimens');tot('sum_absolute_count_differences',c.difference.abs().sum(),'events');tot('max_absolute_count_difference',c.difference.abs().max(),'events');
  for d in INSTR:
   cases=[i['members'] for i in js if i['key'][-1]==d];fcs=t[cohort,d,'fcs'];ensure(len(cases)==fcs==len(allkeys) and t[cohort,d,'csv']==1,'workflow availability');npar={len(x['fcs'][0]['header'][3]) for x in cases};ensure(len(npar)==1,'profile');add('workflow',cohort,d,'complete_file_joins',fcs,'acquisitions','Each has FCS, quadrant source and gate scaffold. FCS channels: '+str(npar.pop())+'. The 16-channel profile adds FSC-H and SSC-H.');add('workflow',cohort,d,'counts_percent_MFI.csv',1,'tables','49 unique paths per acquisition; same complete vocabulary on six workflows. 27 used. No MFI or rounded percentage used.')
  for reason,unit in [('missing_Navios','specimens'),('missing_LX','specimens'),('missing_count_table_or_sample','acquisitions'),('missing_gate_path','plots'),('missing_or_ambiguous_gate_link','acquisitions'),('ambiguous_key_or_split','specimens'),('duplicate_or_unlinked_in_scope','acquisitions'),('cd3_count_mismatch','acquisitions'),('invalid_counts_or_closure','plots'),('incompatible_parent_or_event_replay','plots'),('excluded_for_complete_case','donors'),('excluded_for_repeated_marker_conflict','donors')]:add('losses',cohort,'paired workflow',reason,0,unit,'Eligibility verified on the complete in-scope grid.')
  if cohort=='R1':
   for tvt,x in allkeys.groupby('tvt'):
    name='R1_'+tvt
    for label,value,unit in [('all_visits',len(x),'specimens'),('first_visits',x['first'].sum(),'donors'),('repeats_QC_only',(~x['first']).sum(),'specimens'),('returning_donors',x.loc[~x['first'],'dID'].nunique(),'donors')]:add('R1 split',name,'official split',label,int(value),unit,'Verified study, donor, specimen, official split and first presentation. No donor crossed splits.')
 return pd.DataFrame([row for row in records if row['section'] in ('paired cohort','losses','R1 split')])
