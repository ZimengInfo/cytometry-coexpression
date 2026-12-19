"""Restore the original observed scale, key order, designs, masks and source-only fits."""
from pathlib import Path
import shutil, sys
from controls import digest, load, store, require, fresh, normal, fingerprint, copy_checked
from runtime import BASE, LOCK, GROUPS, R1, check_data

def layout(n):
    require(n in GROUPS,'unknown group')
    return 'fort_pilot' if n=='FORT' else 'local/run_'+n

def public(j,data,seven,descriptor):
    data=Path(data).resolve();check_data(data)
    binary=shutil.which(str(seven));require(binary,'7-Zip must be available')
    j.env['313'].update(PAIRED_7Z=str(Path(binary).absolute()),PAIRED_DATA=str(data))
    copy_checked(BASE/'engine',j.work)
    shutil.copyfile(BASE/'frozen.json',j.work/'frozen.json');fresh(j.local)
    raw=Path(descriptor).read_bytes()
    j.equal('public','full format descriptor',digest(raw),LOCK['descriptor'])
    (j.local/'gs_descriptor.bin').write_bytes(raw)
    store(j.local/'zenodo17094078.json',dict(id=LOCK['record'],metadata={'access_right':'open'},files=[dict(key=k,size=v['size'],checksum='md5:'+v['md5']) for k,v in LOCK['assets'].items()]))
    j.run('join','code/stage.py','input')
    for n,h in LOCK['index'].items():j.equal('join',n,digest(normal(j.local/'input'/n)),h)
    for c in ('FORT','R1','R2'):
        if c=='R2':
            j.run('fit','code/tree.py');j.run('quartiles','code/strong.py','prepare')
            t=load(j.local/'trees.json');q=load(j.local/'quartiles.json')
            for name,val in [('trees',t['trees']),('fit_keys',t['keys']),('cuts',q['cuts'])]:j.equal('training',name,fingerprint(val),LOCK[name])
            j.run('retrospective_lock','code/seal.py')
        j.run('project_'+c,'code/rows.py',c)
        for n,h in LOCK['counts'][c].items():j.equal('counts',c+'/'+n,digest(normal(j.local/c/n)),h)
        audit=load(j.local/c/'audit.json');j.equal('events',c,fingerprint(audit['event_shas']),LOCK['events'][c])
    j.run('gate_qc','post/export_qc.py',j.out/'primary')
    for n in ('inventory.csv','gate_and_join_QC.csv'):
        j.equal('gates',n,digest(j.out/'primary'/n),LOCK['reference']['primary/'+n])
    check_data(data)

def masks(j):
    for n in GROUPS:
        target=layout(n)
        if n=='FORT':
            for k in ['analyze','sensitivity','verify']:j.run(n+'_'+k,'fort_pilot/'+k+'.py',ver='312')
        else:j.run(n+'_replicate','fort_pilot/replicate.py','local/'+n.split('_')[0]+'/'+n+'_counts.csv',target,ver='312')
        j.run(n+'_contrast','fort_pilot/contrast.py',target,ver='312')
        for name,h in LOCK['pilots'][n].items():j.equal('pilots',n+'/'+name,digest(normal(j.work/target/name)),h)

def primary(j):
    for label,groups in [('development',GROUPS[:-1]),('retrospective',('R2',))]:
        j.run('designs_'+label,'code/pipeline.py',5,*groups)
        j.run('CCR7_'+label,'code/strong.py',3,*[g for g in groups if g!='R1_train'])
    j.equal('masks','fixed subsets',digest(j.local/'analysis_R2/subsets.npy'),LOCK['subsets'])
    j.run('independent_components','post/components.py',7)
    j.run('subset_check','post/subset_audit.py')
    j.run('rule_check','post/check_rules.py')
    j.run('primary','post/export_primary.py',j.out/'primary')
