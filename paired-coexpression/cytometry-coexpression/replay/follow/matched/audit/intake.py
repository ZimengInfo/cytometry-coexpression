"""Stage 2C local gate. No event files, no changed inputs, no off-diagonal contrasts."""
from pathlib import Path
from collections import defaultdict,Counter
from datetime import date,datetime,timezone
from zipfile import ZipFile
import sys,hashlib,re,io,csv,json

ROOT=Path(__file__).resolve().parents[1]
B=ROOT.parent/'visits'
REF=ROOT.parent/'visits.zip'
LOCK=json.loads((ROOT.parent/'lock.json').read_bytes())
CTRL=ROOT/'supplied/control'
G={'R1_train':(16,41,240),'R1_validation':(24,70,552),'R1_test':(20,50,380)}
EP=[(p,a,b) for p in ('CD8','CD4') for a,b in [('CD27','CD28'),('CD57','CD27'),('CD57','PD1')]]
DEV=('navios','lx'); CUTS=(0,1,2,5); ROLE='secondary and exploratory'
CO='donor specimen instrument parent marker_A marker_B CD3_count parent_count pp pn np nn'.split()
RO='group donor specimen visit_ordinal date'.split()
def require(ok,diag):
    if not ok: raise ValueError(diag)

def now():return datetime.now(timezone.utc).isoformat(timespec='seconds')
def digest(raw):return hashlib.sha256(raw).hexdigest()
def sha(path):
    with path.open('rb') as fp:return hashlib.file_digest(fp,'sha256').hexdigest()

def rows(raw,fields=None):
    r=csv.DictReader(io.StringIO(raw.decode('utf-8-sig'),newline=''),strict=True)
    require(r.fieldnames and len(r.fieldnames)==len(set(r.fieldnames)) and (not fields or fields==r.fieldnames),'schema mismatch')
    out=list(r);require(out and all(None not in v and None not in v.values() for v in out),'empty/ragged table');return out

def encode(table):
    s=io.StringIO(newline='');w=csv.DictWriter(s,fieldnames=list(table[0]));w.writeheader()
    for r in table:
        require(list(r)==list(table[0]),'column mismatch');w.writerow(r)
    return s.getvalue().encode('utf-8')

def save(p,raw):
    require(p.resolve().is_relative_to(ROOT) and p.relative_to(ROOT).parts[0] in ('verified','private'),'not an output path')
    with p.open('xb') as f:f.write(raw)
    require(p.read_bytes()==raw,'output readback mismatch')

def store(name,table):save(ROOT/'verified'/name,encode(table))
def loadjson(p):return json.loads(p.read_text(encoding='utf-8'))
def dump(name,d):save(ROOT/'private'/name,(json.dumps(d,sort_keys=True,indent=1)+'\n').encode())
ANCHORS={B/'private'/k:v for k,v in LOCK['visit_inputs'].items()}
ANCHORS.update({B/k.split('/',1)[1]:v['sha256'] for k,v in LOCK['aggregates'].items() if k.startswith('visits/visits/')})
def guard():
    require(all(sha(p)==v for p,v in ANCHORS.items()),'original paired inputs or outputs changed')
    with ZipFile(REF) as z:
        for key,item in LOCK['aggregates'].items():
            if key.startswith('visits/'):
                k=key.split('/',1)[1];require(z.namelist().count(k)==1 and digest(z.read(k))==item['sha256'],'paired ZIP reference')
    return dict(stats={'frozen':len(ANCHORS)},checks={str(k):v for k,v in ANCHORS.items()},paired=sha(REF))

def extrema(group,roster):
    people=defaultdict(list);used=set();out={};gaps=0
    for v in roster:
        d,s=v['donor'],v['specimen'];t=date.fromisoformat(v['date']);o=int(v['visit_ordinal'])
        require(group==v['group'] and d and s and d==d.strip() and s==s.strip() and s not in used and t.isoformat()==v['date'],'ambiguous roster key')
        used.add(s);people[d].append((t,o,s))
    for d,v in people.items():
        v.sort();require(len(v)>=2 and all(a[0]<b[0] and a[1]<b[1] for a,b in zip(v,v[1:])),'ambiguous chronology')
        out[d]=v[0][2],v[-1][2];gaps+=v[-1][1]-v[0][1]+1!=len(v)
    return out,gaps

def validate_rows(table,expected):
    result={};sizes={};cd3={}
    for r in table:
        d,s,i,p,a,b=(r[k] for k in CO[:6]);key=(d,i,p,a,b)
        require(expected.get(d)==s and i in DEV and (p,a,b) in EP and key not in result,'unpaired keys')
        require(all(re.fullmatch('[0-9]+',r[k]) for k in CO[6:]),'invalid counts')
        z,n,q,u,v,h=(int(r[k]) for k in CO[6:]);require(z>=n>0 and q+u+v+h==n,'quadrant closure')
        require(sizes.setdefault((d,i,p),n)==n and cd3.setdefault((d,i),z)==z,'unstable denominator')
        result[key]=(n,q,u,v,h)
    require(set(result)=={(d,i,*e) for d in expected for i in DEV for e in EP},'incomplete endpoint grid')
    require(all(sizes[d,i,'CD4']+sizes[d,i,'CD8']<=cd3[d,i] for d,i in cd3),'parent nesting')
    return result

def paths(g):return tuple(B/'private'/g/f for f in ('earliest.csv','latest.csv','roster.csv'))

def inputs(g):
    first,last,roster=paths(g);n,v,c=G[g]
    for p in (first,last,roster):require(sha(p)==ANCHORS[p],'exact original triplet')
    visits=rows(roster.read_bytes(),RO);ends,skips=extrema(g,visits)
    require((len(ends),len(visits),n*(n-1))==(n,v,c),'incorrect roster totals')
    tables=[validate_rows(rows(f.read_bytes(),CO),{d:p[j] for d,p in ends.items()}) for j,f in enumerate((first,last))]
    return ends,visits,skips,tables

def marker_qc(table):
    by=defaultdict(list)
    for (d,i,p,a,b),(n,q,u,v,h) in table.items():
        by[d,i,p,a].append(q+u);by[d,i,p,b].append(q+v)
    require(all(len(values) in [1,2] for values in by.values()),'marker layout')
    return [abs(vals[0]-vals[1]) for vals in by.values() if len(vals)==2]

if __name__=='__main__':
    require(not any((ROOT/'results').iterdir()),'paired gate must precede all real controls')
    test=(ROOT/'logs/supplied_unit.log').read_text(encoding='utf-8');require('Ran 3 tests' in test and test.strip().endswith('OK'),'missing supplied pass')
    snap=guard();sys.path.insert(0,str(CTRL));import matched_control as mc
    require(all(Path(sys.modules[k].__file__).resolve()==CTRL/(k+'.py') for k in ('matched_control','paired_visits','review_checks')),'wrong code')
    require(tuple(mc.INST)==DEV and list(mc.TARGETS)==EP and tuple(mc.pv.DELTAS)==CUTS,'definition drift')
    seen_d=set();seen_s=set();log=[];qc=[];matches=[]
    with ZipFile(REF) as z:
        chron={r['group']:r for r in rows(z.read('qc/chronology.csv'))};ctx={(r['group'],r['scope']):r for r in rows(z.read('qc/qc_summary.csv'))}
        for g,(n,v,c) in G.items():
            ends,visits,skips,tables=inputs(g);s={r['specimen'] for r in visits}
            require(not (seen_d & ends.keys()) and not seen_s & s,'split contamination');seen_d.update(ends);seen_s.update(s)
            ch=chron[g];require(tuple(int(ch[k]) for k in 'repeat_donors observed_visits_of_repeat_donors first_is_official paired_observed_endpoints intermediate_observed_not_scored donors_with_skipped_ordinals nonmonotone_dates unlinked_visits wrong_split'.split())==(n,v,n,n,v-2*n,skips,0,0,0),'frozen chronology differs')
            for which,tab in zip(('earliest','latest'),tables):
                frozen=ctx[g,which];diffs=marker_qc(tab)
                require(all(int(frozen[k])==0 for k in 'specimen_join_issues parent_errors sign_or_axis_errors closure_errors report_vs_replay_errors unequal_at_identical_cut dropped_for_qc'.split()),'prior discrepancies unresolved')
                require(tuple(int(frozen[k]) for k in 'signed_plots matched_frozen_replay_rows cross_plot_checks unequal_positive_counts abs_diff_one abs_diff_over_one'.split())==(len(tab),len(tab),len(diffs),sum(x>0 for x in diffs),diffs.count(1),sum(x>1 for x in diffs)),'QC drift')
                qc.append(dict(group=g,role=ROLE,visit_role=which,repeat_donors=n,roster_visits=v,intermediate_not_scored=v-2*n,donors_with_skipped_ordinals=skips,paired_extrema=n,rows_checked=len(tab),frozen_replay_rows=int(frozen['matched_frozen_replay_rows']),cross_plot_checks=len(diffs),frozen_different_cuts=int(frozen['nonidentical_cutpoints']),different_positive_counts=sum(x>0 for x in diffs),absolute_difference_one=diffs.count(1),absolute_difference_over_one=sum(x>1 for x in diffs),frozen_discrepancies_at_identical_cut=0,join_or_denominator_or_closure_errors=0,excluded=0))
            # Only the original diagonal. No calls to matched_control.other_pairs here.
            reproduce=mc.pv.audit(g,*mc.pv.load(g,*paths(g)));mc.verify_paired(g,reproduce,REF)
            for name,size in [('changes.csv',24),('transfer.csv',48)]:
                key='visits/'+g+'/'+name;raw=encode(reproduce[name]);require(len(reproduce[name])==size and raw==z.read(key)==(B/key).read_bytes() and digest(raw)==LOCK['aggregates']['visits/'+key]['sha256'],'paired bytes differ')
                matches.append(dict(group=g,role=ROLE,table=name,rows=size,sha256=digest(raw),frozen_digest_match=1,original_output_match=1,zip_member_match=1,replayed_before_controls=1))
            print(g,'PASS original files, roster, counts, signed plots; both Stage 2B tables reproduced byte-for-byte before controls',n,v,skips)
    require(not any((ROOT/'results').iterdir()),'premature controls')
    store('visit_qc.csv',qc);store('paired_replay.csv',matches);dump('before.json',snap)
    dump('permitted.json',dict(at=now(),paired=matches,script=sha(Path(__file__)),unittest=sha(ROOT/'logs/supplied_unit.log'),snapshot=sha(ROOT/'private/before.json')))
    print('GLOBAL PASS 3 groups | protected trees (files, hashes, ZIPs):',snap['stats'])
