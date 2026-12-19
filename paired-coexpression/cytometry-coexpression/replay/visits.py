"""Original influence, visit projection, and matched-control stages. No ID literals."""
from pathlib import Path
import csv, json, shutil, zipfile
from datetime import datetime, timezone
from controls import store, digest, fresh, require, load
from runtime import BASE, LOCK, R1, GROUPS, REFERENCE
from stages import archive, cp, collect, catalog, layout, exact

def triplet(d,g):
    require(g in R1,'repeat cohort')
    return [d/g/n for n in ('earliest.csv','latest.csv','roster.csv')]

def selected_reference(stage):
    if stage=='thresholds':return ['comparisons/gap_decisions.csv','comparisons/transfer_agreement.csv']
    require(stage=='visits','not a paired archive')
    return ['visits/'+s+'/'+n for s in R1 for n in ('changes.csv','transfer.csv')]

def reference(j,stage):
    """Require historical digests before passing a regenerated table downstream."""
    names=selected_reference(stage)
    for n in names:
        exact(j,stage,n,j.out/stage/n)
        if stage+'/'+n in REFERENCE:
            j.equal(stage,'control '+n,digest(j.out/stage/n),digest(j.ref/'inputs'/stage/n))
    if getattr(j,'archives',None):return j.archives[stage]
    target=j.follow/(stage+'_control.zip')
    archive(target,j.out/stage,names);return target

def visits(j,intermediate=False):
    r=j.follow/'visits'; kit=r/'supplied/scripts';ctrl=j.ref/'analysis/records';pvt=r/'private'
    cp(BASE/'frozen.json',j.follow/'lock.json')
    for n in ['review_checks','donor_influence','paired_visits','test_donor_influence','test_paired_visits']:cp(ctrl/(n+'.py'),kit/(n+'.py'))
    for n in ('test_donor_influence','test_paired_visits'):j.run(n,n+'.py',cwd=kit)
    ref=reference(j,'thresholds');fresh(r/'influence')
    for g in GROUPS:
        name='influence/'+g+'_influence.csv'
        j.run('influence_'+g,'donor_influence.py',g,j.work/layout(g)/'input_counts.csv',ref,r/name,cwd=kit)
        collect(j,'visits',name,r/name)
    if intermediate:
        for n in LOCK['visit_inputs']:cp(j.work/'paired'/n,pvt/n)
    else:
        j.run('rosters','audit/chronology.py',cwd=r)
        j.run('remeasure','audit/check_projection.py',cwd=r)
    for n,h in LOCK['visit_inputs'].items():j.equal('paired inputs',n,digest(pvt/n),h)
    for g in R1:
        j.run('paired_'+g,'paired_visits.py',g,*triplet(pvt,g),r/'visits'/g,cwd=kit)
        for n in ['changes.csv','transfer.csv']:
            key='visits/'+g+'/'+n;collect(j,'visits',key,r/key)
    if not intermediate:
        for code in ['independent','context_checks','gates','extras']:
            j.run('visits_'+code,'audit/'+code+'.py',cwd=r)
        for name in catalog('visits'):
            if name.startswith(('summary/','checks/','qc/')):
                f=Path(name).name;d=pvt if f in ('chronology.csv','qc_summary.csv','cross_plot.csv') else r/'verified'
                collect(j,'visits',name,d/f)
    for n,h in LOCK['visit_inputs'].items():j.equal('paired inputs after',n,digest(pvt/n),h)

def matched(j,intermediate=False):
    r=j.follow/'matched';kit=r/'supplied/control';ctrl=j.ref/'analysis/records';pvt=j.follow/'visits/private'
    for name in ['review_checks','paired_visits','matched_control','test_matched_control']:cp(ctrl/(name+'.py'),kit/(name+'.py'))
    for s in ['private','logs','results','verified']:fresh(r/s)
    j.run('test_matched','test_matched_control.py',cwd=kit);cp(j.logs/'test_matched.log',r/'logs/supplied_unit.log')
    prior=reference(j,'visits')
    if not intermediate:
        # Global pre-control gate: independently compare all six diagonals before any off-diagonal.
        bundled=j.follow/'visits.zip'
        if getattr(j,'archives',None):cp(prior,bundled)
        else:archive(bundled,j.out/'visits',catalog('visits'))
        j.run('paired_gate','audit/intake.py',cwd=r)
        for name in ['checks/paired_replay.csv','qc/visit_qc.csv']:collect(j,'matched',name,r/'verified'/Path(name).name)
    for g in R1:
        name=g+'_matched.csv'
        j.run('matched_'+g,'matched_control.py',g,*triplet(pvt,g),prior,r/'results'/name,cwd=kit)
        cp(j.logs/('matched_'+g+'.log'),r/'logs'/('run_'+g+'.log'));collect(j,'matched',name,r/'results'/name)
    if not intermediate:
        store(r/'private/cli_receipt.json',dict(at=datetime.now(timezone.utc).isoformat(timespec='seconds'),gate=digest(r/'private/permitted.json'),
            runners={p.name:digest(p) for p in kit.glob('*.py')},files={p.name:[p.stat().st_mtime_ns,digest(p)] for p in (r/'results').glob('*')}))
        for g in R1:
            j.run('verify_'+g,'audit/verify.py',g,cwd=r)
            for folder,suffix in [('checks','checks'),('comparisons','comparison'),('qc','partitions')]:
                n=g+'_'+suffix+'.csv';collect(j,'matched',folder+'/'+n,r/'verified'/n)
