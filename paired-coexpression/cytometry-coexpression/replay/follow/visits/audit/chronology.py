"""Roster-only projection from author records and frozen keys. No longitudinal outcomes."""
from datetime import date
from collections import defaultdict
import subprocess
from source import *
COLUMNS=['group','donor','specimen','visit_ordinal','date']

def order(v):
    need(v and len({x['specimen'] for x in v})==len(v) and len({(x['donor'],x['group']) for x in v})==1,'roster keys or split')
    x=sorted(v,key=lambda t:int(t['visit_ordinal']));i=[int(r['visit_ordinal']) for r in x];dates=[date.fromisoformat(r['date']) for r in x]
    need(len(set(i))==len(i) and min(i)==1 and all(a<b for a,b in zip(dates,dates[1:])) and all(d.isoformat()==r['date'] for d,r in zip(dates,x)),'ambiguous specimen order')
    return x,(i[-1]-i[0]+1!=len(i))

def pmeta(st,first=False):
    need(st in ('FORT','R1','R2') and (not first or st=='R1'),'pheno subset')
    member='pheno/'+st+'_pheno'+('_first' if first else '')+'_processed.csv'
    b=subprocess.check_output([Z7,'x','-so','-bd','-bsp0','-spd',str(PM),member.replace('/',os.sep)])
    need([member,len(b),f'{zlib.crc32(b):08X}'] in load(I/'members.json')[PM.name],'phenotype receipt')
    c=csv.reader(io.StringIO(b.decode('utf-8-sig'),newline=''),strict=True);header=next(c);need(len(header)==len(set(header)),'duplicate pheno fields')
    fields=['study','dID','sID','tvt']+(['presentation_n'] if st!='FORT' else [])+(['DATE'] if st=='R1' else [])
    sel=[header.index(k) for k in fields];recs={}
    for row in c:
        need(len(row)==len(header),'bad projection');r={k:row[j] for k,j in zip(fields,sel)}
        need(r['study']==st and r['sID'] not in recs and all(r.values()),'non-unique or incomplete pheno identity');recs[r['sID']]=r
    return recs

def roster(data):return [{k:r[k] for k in COLUMNS} for r in data if r['repeat']]

def construct():
    first_visits();need(sha(PM)==FIXED[PM],'pheno hash');refs=keyed(table(I/'keys.csv'),['study','sID']);out={g:[] for g in SIZES}
    for st in ('FORT','R1','R2'):
        p=pmeta(st);official=pmeta(st,True) if st=='R1' else p
        need(official=={k:x for k,x in p.items() if x.get('presentation_n','1')=='1'},'author first selection')
        by=defaultdict(list)
        for sm,x in p.items():
            f=refs.pop((st,sm));d=x['dID'];tvt=x['tvt'];g='R1_'+tvt if st=='R1' else st;dn,sn=identity(st,d,sm)
            need(g in SIZES and split(g)==tvt and f['tvt']==tvt and f['dID']==d and f['presentation_n']==x.get('presentation_n','') and f['first']==str(sm in official),'frozen key mismatch')
            by[dn].append(dict(group=g,donor=dn,specimen=sn,visit_ordinal=x.get('presentation_n',''),date=x.get('DATE',''),first=sm in official,dID=d,sID=sm))
        for dn,v in sorted(by.items()):
            if st=='R1':o,missing=order(v)
            else:need(len(v)==1,'unexpected repeat');o,missing=v,False
            need(o[0]['first'] and sum(r['first'] for r in o)==1,'earliest not official first')
            for x in o:
                x.update(repeat=len(o)>1,latest=len(o)>1 and x is o[-1],gap_in_order=missing)
                out[x['group']].append(x)
    need(not refs,'unlinked frozen metadata')
    prior=ANCHOR['roster_summary']
    for g,x in out.items():
        need(len({y['donor'] for y in x})==SIZES[g] and len({y['specimen'] for y in x})==len(x),'group identity')
        need({(y['donor'],y['specimen']) for y in x if y['first']}=={(y['donor'],y['specimen']) for y in table(INPUT[g])},'first rows do not agree')
        if g in REPEAT:
            f=prior[split(g)];n,v=REPEAT[g];r=roster(x)
            need(n==len({y['donor'] for y in r})==sum(y['latest'] for y in x)==f['both_visits'] and v==len(r)==f['repeat_visits_all'],'unexpected roster size')
            need(sum(y['gap_in_order'] for y in x if y['first'])==f['ordinal_gaps'] and len(x)==f['visits'],'visit gap or count changed')
    return out

def grid(x):
    out=[]
    for k in REPEAT:
        d=x[k];m=roster(d);n,v=REPEAT[k];out.append(dict(group=k,role=ROLE,first_donors=SIZES[k],all_observed_visits=len(d),repeat_donors=n,observed_visits_of_repeat_donors=v,
            single_visit_donors=SIZES[k]-n,first_is_official=n,paired_observed_endpoints=n,intermediate_observed_not_scored=v-2*n,donors_with_skipped_ordinals=sum(t['gap_in_order'] for t in d if t['first']),
            nonmonotone_dates=0,unlinked_visits=0,wrong_split=0,earliest_rows=12*n,latest_rows=12*n))
    return out

if __name__=='__main__':
    x=construct();fresh(PVT/'selection.json',jbytes(x))
    for g in REPEAT:
        fresh(PVT/g/'roster.csv',emit(roster(x[g])))
    fresh(PVT/'chronology.csv',emit(grid(x)))
    for q in grid(x):print(q['group'],'repeat donors',q['repeat_donors'],'visits',q['observed_visits_of_repeat_donors'],'gapped ordinals',q['donors_with_skipped_ordinals'],'date conflicts',q['nonmonotone_dates'])
    print('Local selection seal',sha(PVT/'selection.json'))
