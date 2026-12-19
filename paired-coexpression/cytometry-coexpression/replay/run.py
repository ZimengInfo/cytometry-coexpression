"""Offline, fail-closed launcher for two distinct reproduction scopes."""
import sys
sys.dont_write_bytecode = True
if __name__ == '__main__' and not sys.flags.safe_path:
    del sys.path[:1]  # script directory; prefer the documented -I launch
from pathlib import Path
import argparse
import re
import os
import shutil
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
# Run the trusted entry-point check by filename, with the project still off sys.path.
# In particular an unlisted local module cannot shadow a standard-library import.
import runpy
verify_code = runpy.run_path(str(HERE / 'verify_bundle.py'))['verify_code']
verify_code(ROOT)
sys.path.insert(0, str(HERE))
from controls import digest, require, store, verify_inputs
from runtime import BASE, LOCK, Job, REFERENCE, DISPLAY, check_data
import primary, reconcile, stages, visits


def parse(argv=None):
    parser=argparse.ArgumentParser(description=__doc__,allow_abbrev=False)
    cmd=parser.add_subparsers(dest='mode',required=True)
    for mode,meaning in [('public','record 17094078 stage 03-1 through the final exhibits'),
                         ('aggregate','generate all exhibits using only the bundled summaries and synthetic example')]:
        sub=cmd.add_parser(mode,help=meaning,description=meaning,allow_abbrev=False)
        sub.add_argument('--out',required=True,type=Path,help='new private directory outside inputs and source')
        sub.add_argument('--python312',required=True,type=Path,help='CPython 3.12.14 environment executable')
        if mode=='public':
            sub.add_argument('--archives',type=Path,help='optional five original historical controls')
            sub.add_argument('--data',required=True,type=Path,help='four unchanged Zenodo archives')
            sub.add_argument('--seven-zip',default='7z',help='trusted 7-Zip 24.09 binary')
            sub.add_argument('--descriptor',type=Path,required=True,help='local output of prepare_descriptor.py')
    return parser.parse_args(argv)


def protect(out,roots):
    target=Path(out).resolve()
    require(not target.exists() and not Path(out).is_symlink(),'use a new output directory')
    for p in [ROOT,*roots]:
        if p is not None:
            require(not target.is_relative_to(Path(p).resolve()),'never write inside input or source trees')


def binary_7z(name):
    binary=shutil.which(name)
    require(binary and Path(binary).suffix.lower() not in ('.cmd','.bat'),'trusted 7-Zip executable required')
    binary=str(Path(binary).absolute())
    identity=subprocess.check_output([binary,'i'],stdin=subprocess.DEVNULL).splitlines()
    require(any(re.search(rb'7-Zip 24\.09(?:\s|$)',line) for line in identity[:5]),'use 7-Zip 24.09')
    return binary


def job(a):
    archives=getattr(a,'archives',None)
    data=getattr(a,'data',None)
    protect(a.out,[archives,data,getattr(a,'descriptor',None),a.python312.parent,Path(sys.executable).parent])
    n=verify_code(ROOT)
    if archives:verify_inputs(archives,LOCK['source_archives'])
    if data:
        ndata=check_data(data)
        require(digest(a.descriptor)==LOCK['descriptor'],'unexpected external descriptor')
        binary=binary_7z(a.seven_zip)
    j=Job(a.out,a.python312)
    try:
        reconcile.attach(j,archives)
        report=dict(mode=a.mode,source_files=n,source_manifest=digest(BASE/'SOURCES.sha256'),
                    package_manifest=digest(ROOT/'MANIFEST.sha256'),record=LOCK['record'],
                    archives=bool(archives),mandatory_private_archives=0)
        if a.mode=='aggregate':
            report.update(reconcile.export(j))
            report.update(aggregates_recomputed=0,scope='render only, synthetic Figure 1')
        else:
            report.update(data_archives=ndata,seven_zip='24.09',scope='public stage 03-1 through exhibits',
                          descriptor='external original')
            primary.public(j,data,binary,a.descriptor)
            primary.masks(j)
            primary.primary(j)
            stages.prepare(j)
            stages.overlap(j)
            stages.thresholds(j)
            visits.visits(j)
            visits.matched(j)
            results=reconcile.check_members(j)
            direct=sum(r['key']!='whole-file digest' for r in results)
            j.equal('coverage','output count',len(results),86)
            j.equal('coverage','direct comparisons',direct,86 if archives else len(REFERENCE))
            report.update(aggregates_recomputed=len(results),direct_table_checks=direct,
                          digest_only_checks=len(results)-direct,analytical_discrepancies=0)
            report.update(reconcile.export(j,True))
            check_data(data)
            j.equal('after','descriptor',digest(a.descriptor),LOCK['descriptor'])
        verify_inputs(j.ref/'inputs',DISPLAY)
        if archives:verify_inputs(archives,LOCK['source_archives'])
        j.equal('after','source files',verify_code(ROOT),n)
        j.equal('after','manifest',digest(BASE/'SOURCES.sha256'),report['source_manifest'])
        j.equal('after','package',digest(ROOT/'MANIFEST.sha256'),report['package_manifest'])
        report['status']='PASS'
        store(j.root/'PASS.json',report)
        print('PASS:',report['scope'],'| recomputed:',report['aggregates_recomputed'],flush=True)
    except Exception as e:
        if not (j.root/'STOP.json').exists():
            store(j.root/'STOP.json',dict(stage=a.mode,exception=type(e).__name__,reason=str(e)))
        raise


if __name__=='__main__':
    if os.name=='posix':os.umask(0o077)
    job(parse())
