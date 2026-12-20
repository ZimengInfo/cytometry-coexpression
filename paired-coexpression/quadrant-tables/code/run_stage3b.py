"""Convenience launcher for a single existing analysis/local directory."""
import argparse
import json
import subprocess
import sys
from pathlib import Path

from core import SIZES,study_for

def run(root, job):
    root,job=root.resolve(),job.resolve()
    code=Path(__file__).resolve().parent
    if job==root or root in job.parents:
        raise SystemExit('Choose a fresh private job outside the prior analysis tree.')
    archive={'metadata':str(root/'input'),'descriptor':str(root/'gs_descriptor.bin'),
             'counts':{g:str(root/study_for(g)/(g+'_counts.csv')) for g in SIZES}}
    if not (root/'input').is_dir() or not (root/'gs_descriptor.bin').is_file() or not all(
            Path(p).is_file() for p in archive['counts'].values()):
        raise SystemExit('Standard input paths unavailable. See the package README.txt for custom locations.')
    if not any((root/'input').glob('0_*.pb')):
        raise SystemExit('No standard saved hierarchies. See the package README.txt for custom locations.')
    job.mkdir(parents=True,exist_ok=False)
    config=job/'archive.json'
    config.write_text(json.dumps(archive,indent=2),encoding='utf-8')
    private=job/'private'
    first=subprocess.run([sys.executable,'-B',str(code/'predict.py'),str(config),str(private)])
    if first.returncode:
        return first.returncode
    # Only after the prediction process exits is an event configuration created.
    events=job/'events.json'
    events.write_text(json.dumps({s:str(root/s/'events') for s in ('FORT','R1','R2')},
                                 indent=2),encoding='utf-8')
    return subprocess.run([sys.executable,'-B',str(code/'evaluate.py'),str(private),str(events)]).returncode

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--local',required=True,type=Path,help='Saved analysis/local directory')
    parser.add_argument('--job',required=True,type=Path,help='New private directory outside the saved analysis')
    args=parser.parse_args()
    sys.exit(run(args.local,args.job))
