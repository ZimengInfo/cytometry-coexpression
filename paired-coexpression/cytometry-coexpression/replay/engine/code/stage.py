"""Inventory; full archive CRC, projected linkage and name-only gate manifests, no reported values."""
from names import *
from collections import Counter,defaultdict
import sys

def export(n,b):
 c,d,tail=n.split('/');ensure(tail=='counts_percent_MFI.csv','table name');t=names_only(b);rec={}
 for s,u in t.groupby('sample'):
  k=key(s,'ungated');ensure(k[0]==c and k[-1]==d and k not in rec,'duplicate or off-platform key');rec[k]={'sample':s,'paths_ok':validate_paths(u['pop']),'row_ids':dict(zip(u['pop'],u.index.astype(int)+2)),'paths_n':len(u),'unique_paths':int(u['pop'].nunique())}
 return rec,sorted(set(t['pop']))
def join_status(*counts):
 for x,k in zip(counts,['fcs','table','pb','gs','h5'],strict=True):
  if x!=1:return ('missing_' if not x else 'ambiguous_')+k
 return 'ok'
def stage(dest):
 identities=check_files();t=meta();dest.mkdir(exist_ok=False);store(dest/'objects.json',identities);t.to_csv(dest/'keys.csv',index=False);want={(*z,d) for z in t[ID].itertuples(index=False,name=None) for d in INSTR};strata={};items=defaultdict(lambda:defaultdict(list));byarchive={};paths={};records={};overlap=[]
 for i,j in it.combinations(BATCHES,2):
  a=t[t.study==i];b=t[t.study==j];overlap.append([i,j,len(set(a.dID)&set(b.dID)),len(set(a.sID)&set(b.sID)),len(set(zip(a.dID,a.sID))&set(zip(b.dID,b.sID)))])
 for archive,f in originals().items():
  rows=list7(f);byarchive[archive]=rows;print(archive,len(rows),flush=True)
  if archive=='patientdata.7z':continue
  if archive=='GATINGSETS.7z':
   select=lambda n:'panel.manualcomp/' in n and n.split('/')[1] in BATCHES and n.split('/')[3] in INSTR
  else:select=lambda n:n.split('/')[0] in BATCHES and n.split('/')[1] in INSTR
  for n,b in take7(f,rows,select):
   ext=n.rsplit('.',1)[1];p=n.split('/');extra={};destfile=None
   if ext in ['gs','pb','h5']:
    k=gkey(n)
    if ext=='gs':extra={'version':parse_pb(b,'GatingSet').cytolib_verion}
    if ext=='h5':
     with h5py.File(io.BytesIO(b),'r') as h:extra={'data_shape':h['data'].shape}
    if ext=='pb':
     gh=parse_pb(b);rr=rects(gh);extra={'rectangles':len(rr),'indices_present':any(x.node.indices.nEvents or len(x.node.indices.iInd) or len(x.node.indices.bInd) for x in gh.tree.node)};destfile='_'.join(k)+'.pb'
   elif ext=='fcs':
    k=key(p[-1],'cd3');ensure([k[0],k[3],k[2]]==p[:3],'FCS mismatch');desc=header(b);ensure(len(desc[3])==(16 if k[0]!='FORT' and k[-1]=='lx' else 14) and (desc[1]=='CytoFLEX LX' if k[-1]=='lx' else bool(flowio.FlowData(io.BytesIO(b),only_text=True).text.get('@cytometerid'))),'device mismatch');extra={'header':desc};destfile='_'.join(k)+'.fcs'
   elif ext=='csv':
    rec,ps=export(n,b);paths[n]=ps;destfile='_'.join(p[:2])+'.csv';(dest/destfile).write_bytes(b);h=sha(b)
    for k,x in rec.items():items[k]['table'].append(dict(member=n,sha=h,file=destfile,**x))
    continue
   else:raise ValueError('unexpected member')
   if destfile:
    destfile=str(len(items[k][ext]))+'_'+destfile
    with (dest/destfile).open('xb') as out:out.write(b)
   items[k][ext].append(dict(member=n,sha=sha(b),file=destfile,**extra))
 index=[]
 for k in sorted(want|set(items)):
  m=items[k];s=join_status(*(len(m[x]) for x in ('fcs','table','pb','gs','h5'))) if k in want else 'unlinked';index.append({'key':list(k),'status':s,'members':dict(m)})
 store(dest/'members.json',byarchive);store(dest/'paths.json',paths);store(dest/'joins.json',index);store(dest/'inventory.json',{'timestamp':utc(),'overlap_raw_token_counts':overlap,'logical_key_columns':ID+['instrument'],'data_access':'identifiers, split, presentation, schema, gate templates and paths only; reported count not read','manifest':{s.name:sha(s) for s in dest.iterdir() if s.suffix in ('.json','.csv') and s.name in ('objects.json','joins.json','paths.json','members.json','keys.csv')}})
 print('study,join:',Counter((x['key'][0],x['status']) for x in index));print('rectangles and flags:',Counter((x['members']['pb'][0]['rectangles'],x['members']['pb'][0]['indices_present'],x['members']['gs'][0]['version'],x['members']['h5'][0]['data_shape']) for x in index if x['status']=='ok'));print('complete paths:',Counter((x['key'][0],x['members']['table'][0]['paths_ok']) for x in index if x['status']=='ok'));print('unions', {x:len(y) for x,y in paths.items()});print('raw label collisions, not identity',overlap)
if __name__=='__main__':stage(L/sys.argv[1])