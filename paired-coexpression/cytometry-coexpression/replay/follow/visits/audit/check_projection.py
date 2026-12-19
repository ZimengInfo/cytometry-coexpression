"""Map signed reported plots to author population rows and archived gate geometry.
Cross-check frozen event replay records without reprocessing event data.
"""
from source import *
from collections import Counter,defaultdict
from google.protobuf import descriptor_pb2,descriptor_pool,message_factory
from chronology import construct,roster,grid
CD3='/Singlets/CD45+/CD3+';PAR={p:f'{CD3}/{p}+' for p in ['CD4','CD8']}
AX={'CD27':'PC7-A','CD28':'ECD-A','CD57':'PB-A','PD1':'PC5.5-A','CD4':'APC-A','CD8':'AF700-A','CD3':'AA750-A'}
SIGNS=('++','+-','-+','--')
def quad(e):
    p,x,y=e;return [PAR[p]+f'/{p}+ {x}{a} {y}{b}' for a,b in SIGNS]
REQ=[CD3,*PAR.values()]+[p for e in EP for p in quad(e)]
need(len(set(REQ))==len(REQ)==27,'signed paths')

def message():
    f=L/'gs_descriptor.bin';need(sha(f) in (ANCHOR['descriptor'],ANCHOR['projection']),'gate wire identity')
    ps=descriptor_pb2.FileDescriptorSet.FromString(f.read_bytes());p=descriptor_pool.DescriptorPool();p.Add(ps.file[0]);return message_factory.GetMessageClass(p.FindMessageTypeByName('pb.GatingHierarchy'))
PB=message()

def paths(b):
    n=0;need(len(b)>2,'short template')
    for k,c in enumerate(b[:5]):
        n|=(c&127)<<(7*k)
        if c<128:break
    need(c<128 and len(b)==n+k+1,'length prefix');z=PB.FromString(b[k+1:]);need(not z.trans.tp and not z.comp.spillOver,'unexpected transform')
    out={};paths=[]
    for i,v in enumerate(z.tree.node):
        t=v.node.thisName;need(t and '/' not in t,'path label')
        if i==0:need(t=='root','template root');paths.append('');continue
        need(0<=v.parent<i,'invalid parent');u=paths[v.parent]+'/'+t;need(u not in out,'duplicate name');paths.append(u);out[u]=v.node.thisGate
    return out

def rectangles(gs):
    need(set(REQ)<=gs.keys(),'missing gate');out={}
    def rect(name,markers):
        g=gs[name];axes=g.pg.param;vertices=axes.vertices
        need(g.type==5 and g.isTransformed and not g.neg and not g.isGained and len(vertices)==2,'invalid rectangle')
        need(tuple(axes.params)==tuple(AX[v] for v in markers),'gate axis order')
        lo,hi=vertices;limits=((lo.x,hi.x),(lo.y,hi.y));need(all(a<=b for a,b in limits),'rectangle order');out[name]=limits;return limits
    for key in PAR.values():rect(key,['CD4','CD8'])
    for e in EP:
        found=[rect(q,e[1:]) for q in quad(e)]
        for j in [0,1]:
            pos={a[j][0] for s,a in zip(SIGNS,found) if s[j]=='+'};neg={a[j][1] for s,a in zip(SIGNS,found) if s[j]=='-'}
            need(pos==neg and len(pos)==1 and math.isfinite(next(iter(pos))),'quadrant cuts disagree')
            need(all((q[j][1]==math.inf if s[j]=='+' else q[j][0]==-math.inf) for s,q in zip(SIGNS,found)),'plot signs')
    return out

def counts(raw,e):
    labels=[CD3,PAR[e[0]],*quad(e)]
    need(all(re.fullmatch(r'[0-9]+',raw.get(path,'')) for path in labels),'noninteger or missing count')
    values=tuple(int(raw[path]) for path in labels);t,n,*q=values
    need(0<n<=t and all(0<=v<=n for v in q) and sum(q)==n,'closure or denominator')
    return values

def link(j):
    st,d,u,h=j['key'];x=j['members'];need(st in ('FORT','R1','R2') and h in INST and j['status']=='ok','unmatched join')
    need(all(len(x.get(k,[]))==1 for k in ('fcs','pb','gs','table','h5')),'non-unique source');m={k:v[0] for k,v in x.items()}
    need(re.fullmatch('d[0-9]{3}',d) and re.fullmatch('s[0-9]{3}',u),'study key')
    base=f'{st}_{d}_{u}_comp-manual_ungated_none_Inf_{h}_12-panel';n=base+'.fcs';t=m['table']
    need(t['member']==st+'/'+h+'/counts_percent_MFI.csv' and t['file']==f'{st}_{h}.csv' and t['sample']==n,'wrong count specimen')
    need(t['paths_ok']==[True]*6 and t['unique_paths']==t['paths_n']==len(t['row_ids'])==49 and set(REQ)<=t['row_ids'].keys(),'path metadata')
    need(m['fcs']['member']==f'{st}/{h}/{u}/'+n.replace('_ungated_','_cd3_'),'acquisition identifier')
    tag='gatingsets.panel.manualcomp' if st=='FORT' else 'gatingsets.compensation.panel.manualcomp'
    lbl=base if st=='FORT' else base.replace('_comp-manual_', '_raw_');stem=f'gatingsets/{st}/{tag}/{h}/{u}/{lbl}.flowWorkspace_gatingset/'
    need(m['pb']['member']==stem+'V1.pb' and m['h5']['member']==stem+'V1.h5' and m['gs']['member'].rsplit('/',1)[0]+'/'==stem and m['gs']['member'].endswith('.gs'),'wrong gate specimen')
    need(m['gs']['version']=='2.16.0' and m['pb']['rectangles']==26,'descriptor version')
    for k in ('pb','fcs'):
        item=m[k];need(item['file']==f'0_{st}_{d}_{u}_{h}.'+k and item['sha']==sha(I/item['file']),'opaque member hash')
    h0=m['fcs']['header'];need(set(AX.values())<=set(h0[3]) and len(h0[3])==len(set(h0[3])) and (h!='lx' or h0[1]=='CytoFLEX LX'),'archived detector linkage')
    return m

# Count-only parse of the six immutable, unquoted author tabulations. Ignore intensity fields.

def author(t):
    f=I/t['file'];need(t['sha']==sha(f)==ANCHOR['exports'][f.name],'original counts export')
    b=f.read_bytes();need(b.startswith(b'sample,pop,count,') and b'"' not in b,'report format')
    a=defaultdict(dict);selected=set(REQ)
    for i,r in enumerate(b.splitlines()[1:],2):
        s,p,c,_=r.split(b',',3);s=s.decode('ascii');p=p.decode('utf8');need(p not in a[s],'duplicate population')
        a[s][p]=(i,c.decode('ascii') if p in selected else None)
    need(all(len(r)==49 and set(r)>=selected for r in a.values()),'population coverage');return dict(a)

def lookup(a,t):
    r=a.get(t['sample']);need(r and {p:v[0] for p,v in r.items()}==t['row_ids'],'row or specimen identity')
    return {p:r[p][1] for p in REQ}

def replay(v,q):
    need(not q['row_issue'] and not q['event_issue'],'replay issue')
    need((int(q['CD3_FCS']),int(q['events_replayed']))==v[:2],'CD3 or parent replay')
    need(all(q[t]=='0' for t in ['parent_intersection','CD3_diff','parent_diff','diff_pp','diff_pn','diff_np','diff_nn','no_quad','multi_quad']),'replay differences')

def compare_margins(p,values,geom,ref):
    out=[]
    for m,j,k in [('CD27',('CD27','CD28'),('CD57','CD27')),('CD57',('CD57','CD27'),('CD57','PD1'))]:
        def point(pair):
            e=(p,*pair);x=pair.index(m);u=values[e];return u[2]+u[3+x],geom[quad(e)[0]][x][0]
        x1,c1=point(j);x2,c2=point(k);t=ref[m];z=int(t['event_mismatch']);d=x1-x2
        need((x1,x2,d)==tuple(int(t[name]) for name in ('x1','x2','difference')) and str(c1!=c2)==t['different_cuts'],'cross-plot replay disagrees')
        # On a fixed parent, distinct cutpoints induce nested positive sets on the same axis.
        need(z==abs(d) and (d==0 or (c1-c2)*d<0),'non-nested repeated marker')
        out.append(dict(parent=p,marker=m,different_cuts=int(c1!=c2),abs_difference=abs(d)))
    return out

def evidence(selections):
    for f in ['members.json','joins.json']:
        need(sha(I/f)==ANCHOR['index'][f],'metadata identity')
    join=load(I/'joins.json');d={tuple(j['key']):j for j in join};need(len(d)==len(join),'join duplicates')
    expected={(study(g),v['dID'],v['sID'],u) for g in selections for v in selections[g] for u in INST}
    need(set(d)==expected and len(d)==2*sum(map(len,selections.values())),'study and instrument identities')
    ref={};cache={};seen=defaultdict(set);rows={};flags=[];uniq=set()
    for st in ('FORT','R1','R2'):
        f=L/st/'audit.json';a=load(f)['output_hash'];tag=('' if st=='R2' else 'evidence.')+st+'.audit.json'
        need(all(sha(f.parent/k)==a[k] and textsha(f.parent/k)==ANCHOR['counts'][st][k] for k in ['all.csv','qc.csv','checks.csv']),'audit chain')
        ref[st]=[keyed(table(L/st/k),fields) for k,fields in [('all.csv',KEYS),('qc.csv',KEYS),('checks.csv',KEYS[:4]+['marker'])]]
    for g in SIZES:
        st=study(g);results,quality,repeated=ref[st]
        for x in selections[g]:
            v=(x['donor'],x['specimen']);need(v not in rows,'duplicate visit');rows[v]=[]
            for inst in INST:
                k=(st,x['dID'],x['sID'],inst);m=link(d[k]);t=m['table'];f=t['file'];base=(*v,inst);h=m['fcs']['header']
                need(h[0]=='custom' and len(h[3])==(16 if inst=='lx' and st!='FORT' else 14),'device provenance')
                need(m['fcs']['sha'] not in uniq,'reused acquisition');uniq.add(m['fcs']['sha'])
                if f not in cache:cache[f]=(author(t),t['sha'])
                a,authsha=cache[f];need(t['sample'] not in seen[f] and authsha==t['sha'],'duplicate sample or unexpected source');seen[f].add(t['sample'])
                raw=lookup(a,t);geom=rectangles(paths((I/m['pb']['file']).read_bytes()))
                cd4,cd8=(geom[PAR[p]] for p in ('CD4','CD8'))
                need(cd4[0][0]>=cd8[0][1] and cd8[1][0]>=cd4[1][1],'parent axes swapped')
                values={e:counts(raw,e) for e in EP};need(sum(int(raw[p]) for p in PAR.values())<=int(raw[CD3]),'parent sum')
                def match(r):need((r['tvt'],r['first'])==(split(g),str(x['first'])),'wrong visit or split')
                for e in EP:
                    key=(*base,*e);rec=dict(zip(SCHEMA,(*key,*map(str,values[e]))));q=quality.pop(key);match(q);replay(values[e],q)
                    need(rec==results.pop(key),'reported counts vs stored all-visit data');rows[v].append(rec)
                for p in PAR:
                    t0={mark:repeated.pop((*base,p,mark)) for mark in ['CD27','CD57']}
                    for r in t0.values():match(r)
                    for h0 in compare_margins(p,values,geom,t0):flags.append(dict(group=g,donor=v[0],specimen=v[1],instrument=inst,**h0))
    need(len(cache)==6 and all(seen[f]==set(a) for f,(a,_) in cache.items()),'unmatched report rows')
    need(not any(a for st in ref.values() for a in st),'unexhausted QC');return rows,flags

def prepare():
    need(sha(PVT/'selection.json')==ANCHOR['selection'],'cohort selection')
    x=construct();need(x==load(PVT/'selection.json') and emit(grid(x))==(PVT/'chronology.csv').read_bytes(),'visit reconstruction')
    rows,flags=evidence(x);groups={};coverage=[];differences=[]
    for g in SIZES:
        r=x[g];official=table(INPUT[g]);first=keyed(official,KEYS);t={'first':[y for y in r if y['first']]}
        if g in REPEAT:
            need(emit(roster(r))==(PVT/g/'roster.csv').read_bytes(),'roster drift')
            t['earliest']=[y for y in r if y['repeat'] and y['first']];t['latest']=[y for y in r if y['latest']]
            t['intermediate']=[y for y in r if not y['first'] and not y['latest']]
        groups[g]={}
        for scope,records in t.items():
            vs={(v['donor'],v['specimen']) for v in records};n=len(vs);donors={d for d,s in vs};projected=[z for v in sorted(vs) for z in rows[v]]
            need(set(keyed(projected,KEYS))=={(*v,i,*e) for v,i,e in itertools.product(vs,INST,EP)},'partial grid')
            if scope in ('first','earliest'):
                orig=[z for z in official if z['donor'] in donors];need(keyed(orig,KEYS)==keyed(projected,KEYS),'official first vs projected')
                if scope=='first':need(keyed(orig,KEYS)==first,'first coverage')
                groups[g][scope]=orig
            else:groups[g][scope]=projected
            if scope!='intermediate':need(len(donors)==n,'duplicate visit in scoring input')
            sub=[v for v in flags if v['group']==g and (v['donor'],v['specimen']) in vs];need(len(sub)==8*n,'incomplete plot comparisons')
            values=[z['abs_difference'] for z in sub];diff=[v for v in sub if v['abs_difference']];count=len(diff)
            coverage.append(dict(group=g,role=ROLE,scope=scope,donors=len(donors),visits=n,paired_visits=n,acquisitions=2*n,signed_plots=len(projected),
                    author_paths_matched=2*n*len(REQ),rectangles_verified=2*n*26,matched_frozen_replay_rows=len(projected),specimen_join_issues=0,parent_errors=0,
                    sign_or_axis_errors=0,closure_errors=0,report_vs_replay_errors=0,cross_plot_checks=len(sub),nonidentical_cutpoints=sum(z['different_cuts'] for z in sub),
                    unequal_positive_counts=count,abs_diff_one=values.count(1),abs_diff_over_one=sum(v>1 for v in values),donors_with_unequal_counts=len({v['donor'] for v in diff}),
                    unequal_at_identical_cut=sum(1 for v in diff if not v['different_cuts']),dropped_for_qc=0))
            for u,p,mark in itertools.product(INST,PAR,['CD27','CD57']):
                h=[v for v in sub if (v['instrument'],v['parent'],v['marker'])==(u,p,mark)];need(len(h)==n,'plot coverage')
                z=[v['abs_difference'] for v in h]
                differences.append(dict(group=g,role=ROLE,scope=scope,instrument=u,parent=p,marker=mark,comparisons=len(h),unequal_cutpoints=sum(v['different_cuts'] for v in h),unequal_counts=sum(t>0 for t in z),abs_diff_one=z.count(1),abs_diff_over_one=sum(t>1 for t in z),unequal_at_identical_cut=0))
        if g in REPEAT:
            y=groups[g];n,v=REPEAT[g];need(len(y['earliest'])==len(y['latest'])==n*12 and len(y['intermediate'])==12*(v-2*n),'repeat size')
            need({a['donor'] for a in y['earliest']}=={a['donor'] for a in y['latest']} and {a['specimen'] for a in y['earliest']}.isdisjoint({a['specimen'] for a in y['latest']}),'unpaired')
    return dict(groups=groups,flags=flags,coverage=coverage,differences=differences)

def products(a):
    dest={PVT/g/(s+'.csv'):emit(a['groups'][g][s]) for g in REPEAT for s in ['earliest','latest']}
    dest.update({PVT/'qc_summary.csv':emit(a['coverage']),PVT/'cross_plot.csv':emit(a['differences']),PVT/'local_flags.csv':emit(a['flags'])})
    return dest

def write_new():
    a=prepare();dest=products(a);need(not any(p.exists() for p in dest) and not (PVT/'count_receipts.json').exists(),'must use fresh products')
    for p,b in dest.items():fresh(p,b)
    receipt={p.relative_to(ROOT).as_posix():sha(p) for p in [*dest,*(PVT/g/'roster.csv' for g in REPEAT),PVT/'selection.json',PVT/'chronology.csv',Path(__file__).resolve(),ROOT/'audit/chronology.py']}
    fresh(PVT/'count_receipts.json',jbytes(receipt));print('Input receipt',sha(PVT/'count_receipts.json'));print(emit(a['coverage']).decode())

if __name__=='__main__':write_new()
