"""Check paired visit and donor influence outputs against Stage 2A.
Run python analysis/verify_paired.py from the project. No donor data needed.
"""
from pathlib import Path
from zipfile import ZipFile
from hashlib import sha256
import pandas as pd

GROUP=['FORT','R1_train','R1_validation','R1_test','R2']
SPLIT=GROUP[1:4]
NAMES=['Training','Validation','Test']
ID=['group','parent','marker_A','marker_B','delta_pp']
def check(ok,info):
    if not ok:
        raise ValueError(info)
def valid(z,num):
    hashes=[s.split(None,1) for s in z.read('SHA256SUMS.txt').decode().splitlines() if s]
    check(not z.testzip() and len(hashes)==num==len(z.namelist())-1 and
          {fn for h,fn in hashes}==set(z.namelist())-{'SHA256SUMS.txt'},'Unexpected manifest')
    for h,fn in hashes:
        check(sha256(z.read(fn)).hexdigest()==h,'Mismatch in '+fn)
def read(z,name):
    return pd.read_csv(z.open(name+'.csv'),keep_default_na=False,na_values=[''])
def one(df,**kw):
    for col,val in kw.items():
        df=df.loc[df[col]==val]
    check(len(df)==1,'Nonunique selection '+str(kw))
    return df.iloc[0]
def verify(pa,pb):
    with ZipFile(pa) as a,ZipFile(pb) as b:
        valid(a,2)
        valid(b,16)
        g=read(a,'comparisons/gap_decisions').query("precision=='exact'")
        x=read(a,'comparisons/transfer_agreement').query("precision=='exact'")
        changes=pd.concat([read(b,'visits/'+s+'/changes') for s in SPLIT],ignore_index=True)
        transfers=pd.concat([read(b,'visits/'+s+'/transfer') for s in SPLIT],ignore_index=True)
        inc=pd.concat([read(b,'influence/'+s+'_influence') for s in GROUP],ignore_index=True)
        parts=read(b,'summary/visit_partitions')
        shared=read(b,'summary/shared_influence')
        opp=read(b,'summary/opposing_pairs')
        gates=read(b,'qc/visit_gate_context')
        visit_agree=read(b,'summary/visit_agreement')
    check((len(g),len(x),len(changes),len(transfers),len(inc))==(120,240,72,144,720),'Row totals')
    check(not inc.duplicated(ID+['source','subset']).any(),'Repeated influence key')
    for df in [g,changes]:
        check(not df.duplicated(ID).any(),'Repeated group/target/cutoff')
    for df in [g,changes]:
        m=df['measured_above'] if df is g else df.measured
        n=df['all_pairs'] if df is g else df.donors
        check(((df.guaranteed<=df.sign_among_measured)&(df.sign_among_measured<=m)&(m<=n)).all(),'Nested counts')
        check((df.guaranteed+df.both_claim_opposite+df.navios_claim_only+df.lx_claim_only+df.neither_claims==n).all(),'Pair partition')
    cols=ID+['source']
    xx=x.set_index(cols)
    gg=g.set_index(ID)
    for r in inc.itertuples():
        k=tuple(getattr(r,c) for c in ID)
        y=xx.loc[k+(r.source,)]
        q=gg.loc[k]
        fields=['claims','agree_above','agree_not_above','other_reversals','other_ties']
        counts=[getattr(r,c) for c in fields]
        common,reverse=q.guaranteed,q.both_claim_opposite
        if r.subset=='all':
            expected=[y[c] for c in fields]
        elif r.subset=='both_opposite':
            expected=[reverse,0,0,reverse,0]
        else:
            check(r.subset=='source_only','Unexpected subset')
            expected=[q[r.source+'_claim_only'],y.agree_above-common,y.agree_not_above,y.other_reversals-reverse,y.other_ties]
        check(counts==expected and sum(counts[1:])==counts[0],'Transfer decomposition')
        check(r.loo_pairs==(r.donors-1)*(r.donors-2)//2 and
              r.loo_min_claims==r.claims-r.max_incident_claims and
              r.loo_min_other_reversals==r.other_reversals-r.max_incident_reversals,'Deletion identities')
    m=changes.merge(parts,on=ID,validate='one_to_one',suffixes=('','_p'))
    check(len(m)==len(parts)==72 and (m.measured==m.common_measured).all() and
        (m.measured+m.measured_opposing_above+m.measured_navios_only_above+
         m.measured_lx_only_above+m.measured_neither_above==m.donors).all() and
        (m.guaranteed==m.guaranteed_up+m.guaranteed_down).all() and
        (m.guaranteed==m.measured-m.common_measured_not_guaranteed).all() and
        (m.both_claim_opposite==m.opposing_guarantees).all(),'Visit partition')
    pd.testing.assert_frame_equal(transfers.sort_values(cols).reset_index(drop=True),
        visit_agree[transfers.columns].sort_values(cols).reset_index(drop=True),check_dtype=False)
    cv=changes.set_index(ID)
    for r in transfers.itertuples():
        q=cv.loc[tuple(getattr(r,c) for c in ID)]
        check(r.claimed+r.abstained==r.donors and
              r.claimed==r.same_direction_above_delta+r.same_direction_at_most_delta+r.tied+r.opposite and
              r.claimed==q.guaranteed+q.both_claim_opposite+q[r.source+'_claim_only'] and
              r.same_direction_above_delta>=q.guaranteed and r.opposite>=q.both_claim_opposite,'Visit transfer checks')
    for r in shared.itertuples():
        check(r.claims==r.incident_claims+r.retained_claims and r.above==r.incident_above+r.retained_above and
            r.same_sign_only==r.incident_short+r.retained_short and r.reversed==r.incident_reversed+r.retained_reversed,
            'Shared donor counts')
    o=one(opp,group='R2',parent='CD4',marker_A='CD27',delta_pp=0)
    check((o.opposing_pairs,o.distinct_incident,o.min_donors_covering_all,o.max_single_incident)==(62,38,17,11),'Conflicts')
    k=gates.query("parent=='CD4' and instrument=='navios' and marker_A=='CD27'")
    check(len(k)==3 and (k.paired_visits==k.parent_rectangle_changed).all(),'Gate check')
    print('Verified 2 + 16 selected files, 720 influence, 72 change and 144 transfer rows against aggregate controls.')

if __name__=='__main__':
    root=Path(__file__).resolve().parents[1]/"resources"
    verify(root/"Cytometry_Part_A_stage2A_aggregates.zip",root/"Cytometry_Stage2A_followup_Stage2B_aggregates.zip")
