"""Independent, integer-only check of directions and filters from canonical quadrants."""
from intake import *
from names import ENDS
from contrasts import estimate,MODES,ratio
from math import comb
CUTS=(0,10,50,100,200,500)
DN=('parent_count','CD3_count')
SIZES={'FORT':14,'R1_train':50,'R1_validation':50,'R1_test':53,'R2':52}
def decide(l1,h1,d1,l2,h2,d2):
 ensure(0<=l1<=h1<=d1 and 0<=l2<=h2<=d2 and min(d1,d2)>0,'invalid interval')
 return int(l1*d2>h2*d1)-int(h1*d2<l2*d1)
def check_full(t,n):
 ensure(t.columns.tolist()==COLUMNS and len(t)==n*12 and not t.isna().any().any(),'wrong number or missing tables')
 ensure(t.donor.nunique()==t.specimen.nunique()==len(t[['donor','specimen']].drop_duplicates())==n and not t.duplicated(COLUMNS[:6]).any(),'crosswalk')
 ensure(set(t[COLUMNS[:1]+COLUMNS[2:6]].itertuples(index=False,name=None))=={(d,i,*e) for d,i,e in it.product(t.donor.unique(),INSTR,ENDS)},'not cartesian')
 ensure(t[COLUMNS[6:]].to_numpy().dtype.kind in 'iu' and (t[COLUMNS[6:]]>=0).all().all() and (t.CD3_count>=t.parent_count).all() and (t.parent_count>0).all() and (t[COLUMNS[-4:]].sum(axis=1)==t.parent_count).all(),'invalid counts')
 ensure(t.groupby(['donor','instrument']).CD3_count.nunique().eq(1).all() and t.groupby(['donor','instrument','parent']).parent_count.nunique().eq(1).all(),'inconsistent denominators')
 return True

def endpoint(t,e,dn):
 ensure(e in ENDS and dn in DN,'invalid estimand');g=t[(t.parent==e[0])&(t.marker_A==e[1])&(t.marker_B==e[2])];a={};spec={}
 for z in g.itertuples():
  k=z.donor,z.instrument;ensure(k not in a and spec.setdefault(z.donor,z.specimen)==z.specimen and z.instrument in INSTR,'duplicated or cross-visit key');d=int(getattr(z,dn));n=int(z.parent_count);q=int(z.pp);x=q+int(z.pn);y=q+int(z.np);lo=max(0,x+y-n);hi=min(x,y);ensure(0<=lo<=q<=hi<=n<=d,'contradictory plot');a[k]=(q,d,n,lo,hi,x*y)
 ids=sorted([v for v in spec if all((v,i) in a for i in INSTR)]);base=dict(parent=e[0],marker_A=e[1],marker_B=e[2],denominator=dn,donors=len(ids),eligible_pairs=comb(len(ids),2));p={};truth=rev=tie=corr=err=bad_dir=both=0;f={bp:[0,0,0] for bp in CUTS};widths=[100*(h-l)/d for k,(q,d,n,l,h,xy) in a.items() if k[0] in ids]
 for i,j in it.combinations(ids,2):
  det=[];meas=[];ind=[];gaps=[]
  for ins in INSTR:
   q,d,n,l,h,xy=a[i,ins];u,v,m,o,w,ab=a[j,ins];r=q*v-u*d;meas.append((r>0)-(r<0));det.append(decide(l,h,d,o,w,v));ind.append(decide(xy,xy,n*d,ab,ab,m*v));gaps.append((10000*abs(r),d*v))
  def both_sign(y):return y[0] if y[0]==y[1] else 0
  same,forced,model=map(both_sign,[meas,det,ind]);ensure(not forced or forced==same,'contradiction');p[i,j]=(bool(same),bool(forced));truth+=bool(same);rev+=meas[0]*meas[1]<0;tie+=0 in meas;both+=meas==[0,0];corr+=bool(model) and model==same;err+=bool(model) and model!=same;bad_dir+=model*same<0
  for bp in CUTS:
   if all(x>bp*y for x,y in gaps):f[bp][0]+=1;f[bp][1]+=bool(same);f[bp][2]+=bool(forced)
 r=f[0][-1];n=base['eligible_pairs'];ensure(truth+rev+tie==n and truth==f[0][1] and truth+rev==f[0][0],'classification');v=dict(**base,same_order=truth,measured_reversals=rev,measured_ties=tie,tied_both=both,exact_resolved=r,D=ratio(r,truth),fraction_all=ratio(r,n),exact_abstentions=n-r,measured_same_fraction=ratio(truth,n),measured_reversal_fraction=ratio(rev,n),measured_tie_fraction=ratio(tie,n),independence_correct=corr,independence_unsupported_by_both=err,independence_opposite_concordant=bad_dir,independence_abstentions=n-corr-err,median_exact_width_pp=float(np.median(widths)) if widths else np.nan)
 s=[dict(**base,filter='gap_gt_'+str(b)+'bp',cut_pp=b/100,pass_absolute_gap=z,same_order=m,measured_reversals=z-m,exact_resolved=w,D=ratio(w,m),fraction_gap_all=ratio(w,z)) for b,(z,m,w) in f.items()]
 return v,s,p

def all_exact(name,root):
 if name=='R2':
  from seal import verify
  verify()
 t=pd.read_csv(root/'input_counts.csv',dtype={'donor':str,'specimen':str});check_full(t,SIZES[name]);rows=[];s=[];ctr=[];plot={}
 for dn in DN:
  for e in ENDS:
   row,f,p=endpoint(t,e,dn);rows.append(row);s.extend(f);plot[e,dn]=p
   if name=='FORT':
    audit=pd.read_csv(root/'marginal_checks.csv');flag=audit.loc[audit.difference!=0,'donor'].item();v,j,_=endpoint(t[t.donor!=flag],e,dn);b=j[0];b.update(filter='omit_one_flagged_donor',cut_pp=np.nan);s.append(b)
  one,two=[plot[e,dn] for e in [ENDS[3],ENDS[5]]];ks=sorted(one);ensure(ks==sorted(two),'crosswalk varies across targets');w=[np.array([u[k][a] for k in ks]) for u in (one,two) for a in (0,1)]
  for mode in MODES:ctr.append(dict(denominator=dn,**estimate(ks,*w,mode)))
 df,fe,c=map(pd.DataFrame,[rows,s,ctr]);groups=COLUMNS[3:6]+['denominator']
 def match(file,data,by):
  old=pd.read_csv(root/(file+'.csv'));q=[k for k in old if k in data];old=old[q].replace('omit_'+flag+'_all_gaps','omit_one_flagged_donor') if name=='FORT' else old[q];norm=lambda x:x.sort_values(by).reset_index(drop=True);pd.testing.assert_frame_equal(norm(old),norm(data[q]),rtol=1e-12,atol=1e-12)
 match('summary',df,groups);match('sensitivity_summary',fe,groups+['filter']);match('primary_contrast',c[c.denominator=='parent_count'],['comparison']);a=pd.read_csv(root/'all_pairs.csv');ensure(len(a)==sum(map(len,plot.values())) and not a.duplicated(groups+['donor_i','donor_j']).any(),'pair count');ensure(all(plot[(z.parent,z.marker_A,z.marker_B),z.denominator][z.donor_i,z.donor_j]==(z.same_order,z.exact_resolved) for z in a.itertuples()),'pair status differed')
 return df,fe,c