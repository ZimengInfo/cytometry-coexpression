"""Run frozen paired/replayed analyses without updating pilot files."""
from breakdown import *
from contrasts import compute
from rows import authorize
from concurrent.futures import ProcessPoolExecutor
ALL=['FORT','R1_train','R1_validation','R1_test','R2'];IDS=COLUMNS[3:6]
def split(name):
 ensure(name in ALL,'unknown cohort');coh=name.split('_')[0];return coh,ROOT/'fort_pilot' if name=='FORT' else L/('run_'+name)
def source(name):
 c,_=split(name);authorize(c,L/'seal.json' if c=='R2' else None)
 if name=='R1_train':return None
 r=read(L/'trees.json');ensure(r['ref_input']==sha(L/'R1/audit.json') and len(r['keys'])==50 and len(r['trees'])==12,'trees');return dict(cohort=c,trees=r['trees'],shas=read(L/c/'audit.json')['event_shas'])
def pick(d,k):return d[(d.parent==k[0])&(d.marker_A==k[1])&(d.marker_B==k[2])]
def fixed_masks(t,z,ep,b):
 sel=pick(t,ep).index.to_numpy();n=t.loc[sel,'parent_count'].to_numpy()[:,None];g=z[sel];first=g[:,:,0];second=g[:,:,1];A=first[:,:,0]+first[:,:,1];base=first[:,:,0]
 def verify(q,k,j):
  ensure(np.array_equal(q.table.to_numpy(),np.repeat(sel,REPS)) and np.array_equal(q['mask'],np.tile(np.arange(REPS),len(sel))),'mask index');
  for tag,mat in [('kA',A),('kB',k[:,:,0]+k[:,:,2]),('kJoint',j),('n',2*n//5)]:ensure(np.array_equal(q[tag],np.broadcast_to(mat,base.shape).ravel()),'exposure differs from pilot '+tag)
 verify(pick(pd.read_csv(b/'masked_bounds.csv.gz'),ep),second,base);d=pick(pd.read_csv(b/'bridge_bounds.csv.gz'),ep)
 for j,p in enumerate(PCT):
  q=d[d.pct==p];ensure(np.array_equal(q.directK,base.ravel()) and np.array_equal(q.j,np.repeat(n.ravel()*p//100,REPS)),'joint identity');verify(q,second+g[:,:,2+2*j]-g[:,:,3+2*j],g[:,:,2+2*j,0])
 return True

def check_output(b,df,iv,ep):
 v=df[df.partition=='none'];c=iv[iv.partition=='none'];u=pick(pd.read_csv(b/'interval_coverage.csv'),ep);summary=pick(pd.read_csv(b/'summary.csv'),ep);br=pick(pd.read_csv(b/'bridge_summary.csv'),ep)
 ensure(len(v)==24 and len(c)==11 and len(u)==8 and len(summary)==2 and len(br)==12,'output grid')
 def eq(a,b):np.testing.assert_allclose(np.asarray(a,float),np.asarray(b,float),rtol=0,atol=1e-11)
 for x in u.itertuples():
  sub=c[(c.design==x.design)&(c.percent_joint==x.joint_pct)];ensure(len(sub)==1,'duplicate or missing coverage');h=sub.iloc[0];cols=list(u)[5:];eq([h[y] for y in cols],[getattr(x,y) for y in cols])
 for x in summary.itertuples():
  h=v[v.denominator==x.denominator].set_index(['design','percent_joint']);e=h.loc[('exact',-1),:];eq([e.mean_correct,e.same_order,e.median_width_pp],[x.exact_resolved,x.same_order,x.median_exact_width_pp])
  for d,p in [('joint',40),('split',0)]:
   m=h.loc[(d,p),:];eq([m.mean_correct,m.min_correct,m.max_correct,m.total_wrong],[getattr(x,d+'_'+z) for z in ['mean_correct','min_correct','max_correct','incorrect_sum']])
  for z in br[br.denominator==x.denominator].itertuples():
   m=h.loc[('subset' if z.design=='joint_subset_alone' else z.design,z.percent_joint),:];eq([m.mean_correct,m.min_correct,m.max_correct,m.total_wrong],[z.mean_correct,z.min_correct,z.max_correct,z.total_wrong])
 ensure(np.allclose(df.mean_correct+df.mean_wrong+df.mean_abstentions,df.eligible_pairs,atol=1e-10,rtol=0),'accounting')
def runep(arg):
 name,ep=arg;c,b=split(name);data=source(name);t,z=read_counts(b);fixed_masks(t,z,ep,b);ss=subsets(t.donor.nunique()) if name=='R2' else [];q,v,s=inspect_endpoint(b,t,z,ep,ss,data);df=pd.DataFrame(q);iv=pd.DataFrame(v);check_output(b,df,iv,ep);print('verified',name,ep,len(q),len(v),len(s),flush=True);return q,v,s

def execute(names,workers):
 todo=[]
 for name in names:
  c,b=split(name);out=L/('analysis_'+name);ensure(not out.exists(),'new output required');authorize(c,L/'seal.json' if c=='R2' else None);ensure((b/'primary_contrast.csv').is_file(),'runner not finished');check=pd.read_csv(b/'primary_contrast.csv');t=pd.read_csv(b/'input_counts.csv');u=pd.read_csv(L/c/(name+'_counts.csv'));norm=lambda v:v.sort_values(COLUMNS[:6]).reset_index(drop=True);pd.testing.assert_frame_equal(norm(t),norm(u));main,bands=compute(b,14 if name=='R2' else 0);pd.testing.assert_frame_equal(check,main[main.denominator=='parent_count'][check.columns].reset_index(drop=True),rtol=1e-11,atol=1e-11);out.mkdir();main.to_csv(out/'contrasts.csv',index=False)
  if len(bands):bands.to_csv(out/'bounds_deletion.csv',index=False);np.save(out/'subsets.npy',subsets(t.donor.nunique()))
  todo.extend([(name,e) for e in ENDS])
 with ProcessPoolExecutor(max_workers=workers) as pool:
  jobs={pool.submit(runep,key):key for key in todo}
  for task in concurrent.futures.as_completed(jobs):
   name,ep=jobs[task];out=L/('analysis_'+name);q,v,s=task.result()
   for f,z in [('design',q),('coverage',v),('fixed',s)]:
    if z:pd.DataFrame(z).to_csv(out/(f+str(ENDS.index(ep))+'.csv'),index=False)
 for name in names:
  out=L/('analysis_'+name)
  for f in (['design','coverage','fixed'] if name=='R2' else ['design','coverage']):
   records=pd.concat([pd.read_csv(out/(f+str(i)+'.csv')) for i in range(len(ENDS))]);ensure(len(records)==(24 if f=='fixed' else {'design':24,'coverage':11}[f]*(1 if name=='R1_train' else 3))*len(ENDS),'incomplete record');records.to_csv(out/(f+'.csv'),index=False)
  store(out/'complete.json',{'utc':utc(),'cohort':name,'files':{p.name:sha(p) for p in out.iterdir() if p.is_file()}});print('verified complete',name,flush=True)
if __name__=='__main__':execute(sys.argv[2:],int(sys.argv[1]))
