"""Study rendering worker. Use the integrity-checked replay/run.py launcher."""
import sys
sys.dont_write_bytecode = True
if __name__ == '__main__' and not sys.flags.safe_path:
    del sys.path[:1]  # script directory; prefer the documented -I launch
import argparse
import hashlib
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parent
ARCHIVES = {
    'primary': 'Cytometry_Part_A_aggregates.zip',
    'overlap': 'Cytometry_overlap_stage1_aggregates.zip',
    'thresholds': 'Cytometry_Part_A_stage2A_aggregates.zip',
    'visits': 'Cytometry_Stage2A_followup_Stage2B_aggregates.zip',
    'matched': 'Cytometry_Stage2C_aggregates.zip',
}
TABLES = ('primary cohorts independence partitions split overlap components coverage '
          'subsets trend stage_coverage paired_gains mask_balance rounding transfer '
          'visit_grid visit_bounds visit_conflicts').split()
FIGURES = {'fig1_examples', 'fig2_records', 'fig3_matched', 'figS1_gaps',
           'figS2_strata', 'figS3_overlap', 'figS4_sensitivity'}


def digest(payload):
    return hashlib.sha256(payload).hexdigest()


def check_hashes(manifest, directory, expected, normal=False):
    lines = (ROOT / manifest).read_text(encoding='utf-8').splitlines()
    if len(lines) != expected:
        raise ValueError(f'Unexpected manifest length in {manifest}')
    seen = set()
    for row in lines:
        h, name = row.split('  ', 1)
        target = (directory / name).resolve()
        if not target.is_relative_to(directory) or target in seen:
            raise ValueError(f'Bad manifest entry {name}')
        seen.add(target)
        content = target.read_bytes()
        if normal:
            content = content.replace(b'\r\n', b'\n')
        if digest(content) != h:
            raise ValueError(f'Mismatch in {name}')
    return seen


def prepare(work, full, frozen):
    checked = check_hashes('INPUTS.sha256', ROOT, 16)
    src = ROOT / 'inputs'
    if checked != {p.resolve() for p in src.rglob('*') if p.is_file()}:
        raise ValueError('Unlisted input or a missing named file')
    shutil.copytree(ROOT / 'analysis', work / 'analysis', ignore=shutil.ignore_patterns('__pycache__'))
    dest = work / 'resources'
    dest.mkdir()
    check_hashes('PROTOCOL.sha256', ROOT, 1)
    # Rebuild the local readers' archive interface from the selected public-facing inputs.
    for token, name in ARCHIVES.items():
        hashes = []
        with zipfile.ZipFile(dest / name, 'w', compression=zipfile.ZIP_DEFLATED) as z:
            if full is None:
                files=sorted(p for p in (src/token).rglob('*') if p.is_file())
            else:
                files=sorted(full/k for k in frozen['reference'] if k.startswith(token+'/') and k in frozen['aggregates'])
            for path in files:
                key = path.relative_to(src if full is None else full).as_posix()
                member = key.split('/',1)[1]
                data = path.read_bytes()
                if full is not None and digest(data)!=frozen['aggregates'][key]['sha256']:
                    raise ValueError('Full result changed: '+key)
                z.writestr(member, data)
                hashes.append(f'{digest(data)}  {member}\n')
            if token == 'primary':
                for entry in ('PROTOCOL.md', 'PROTOCOL.sha256'):
                    z.writestr(entry, (ROOT / entry).read_bytes())
            if token in ('thresholds', 'visits', 'matched'):
                z.writestr('SHA256SUMS.txt', ''.join(hashes))


def run(work, *args):
    env = dict(os.environ, PYTHONUTF8='1', MPLBACKEND='Agg')
    subprocess.run([sys.executable, '-B', *args], cwd=work, env=env, check=True)


def export(work, target):
    for script in ('make_tables', 'make_figures', 'make_record_tables',
                   'make_visits_tables', 'make_matched_figure'):
        run(work, 'analysis/' + script + '.py')
    check_hashes('TABLES.sha256', work / 'tables', 18, normal=True)
    pdfs = list((work / 'figures').glob('*.pdf'))
    required = FIGURES
    if {p.stem for p in pdfs} != required or any(not p.read_bytes().startswith(b'%PDF-') for p in pdfs):
        raise ValueError('Unexpected set of figures')
    dest = work / 'export'
    (dest / 'tables').mkdir(parents=True)
    shutil.copytree(work / 'figures', dest / 'figures')
    nrows = 0
    for i, name in enumerate(TABLES):
        tex = (work / 'tables' / (name + '.tex')).read_text(encoding='utf-8')
        for key, val in [('ct', 'CD27+CD28+'), ('dc', 'CD57+CD27+'), ('dpd', 'CD57+PD-1+')]:
            tex = tex.replace('\\' + key + '{}', val)
        tex = re.sub(r'\\cd\{([48])\}', r'CD\1+', tex)
        tex = re.sub(r'(CD[0-9]+|PD-1)\+', r'\1\\textsuperscript{+}', tex)
        tex = tex.replace(r'PD-1\textsuperscript{+}', r'\mbox{PD-1\textsuperscript{+}}')
        tex = tex.replace(r'\;', '~')
        nrows += sum('&' in line for line in tex.splitlines())
        if name == 'coverage':
            entries = [line.rstrip('\\').split('&') for line in tex.splitlines() if '&' in line]
            totals = [sum(int(row[k].replace(',', '')) for row in entries) for k in (3, 4, 5)]
            if totals != [149760, 24, 23]:
                raise ValueError('Coverage totals disagree with Table S7')
            tex += '\\midrule\n\\textbf{Total}&&&' + '&'.join(f'{n:,}' for n in totals) + '\\\\' + '\n'
        label = '1' if i == 0 else 'S' + str(i)
        (dest / 'tables' / f'Table_{label}_{name}.tex').write_text(tex, encoding='utf-8')
    if nrows != 148:
        raise ValueError(f'Unexpected number of table rows {nrows}')
    shutil.copytree(dest, target)
    print(f'Saved {len(required)} figures and 18 table bodies ({nrows} data rows plus the S7 total) in {target}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--release-root', required=True, type=Path, help='Verified source tree')
    parser.add_argument('--output', type=Path, help='New directory for the PDF plots and LaTeX table rows')
    parser.add_argument('--full-results',type=Path,help='Already verified full job for additional QC')
    args = parser.parse_args()
    release = args.release_root.resolve()
    import runpy
    verifier = runpy.run_path(str(release / 'replay' / 'verify_bundle.py'))
    verifier['verify_code'](release)
    expected = release / verifier['STUDY']
    # Recomputed summaries must have the same bytes as the locked inputs by this point.
    # Check all study files, not just the copy of INPUTS.sha256 next to this worker.
    names = verifier['inventory'](expected)
    if verifier['inventory'](ROOT) != names or any(
            verifier['sha'](ROOT / n) != verifier['sha'](expected / n) for n in names):
        raise ValueError('Renderer and verified study differ')
    if args.output and args.output.resolve().is_relative_to(release):
        parser.error('Do not write in the release tree')
    if not __debug__ or os.getenv('PYTHONOPTIMIZE'):
        parser.error('Use Python with assertions enabled')
    if args.output and (args.output.exists() or args.output.resolve().is_relative_to(ROOT)):
        parser.error('Choose a fresh output directory outside the study tree')
    with tempfile.TemporaryDirectory(prefix='paired-cytometry-') as temp:
        work = Path(temp).resolve()
        import json
        frozen=json.loads((release/'replay/frozen.json').read_bytes())
        prepare(work, args.full_results.resolve() if args.full_results else None, frozen)
        if args.full_results:
            run(work,'analysis/verify_results.py','resources/'+ARCHIVES['primary'])
            run(work,'analysis/verify_stage1.py','resources/'+ARCHIVES['primary'],'resources/'+ARCHIVES['overlap'])
            for task in ('verify_paired','verify_matched','test_overlap'):
                run(work,'analysis/'+task+'.py')
            run(work, '-m','unittest','discover','-s','analysis/records')
        run(work, 'analysis/test_compare_counts.py')
        if args.output:
            export(work, args.output.resolve())
    print('PASS. Display inputs and count examples checked. No raw events were processed.')


if __name__ == '__main__':
    main()
