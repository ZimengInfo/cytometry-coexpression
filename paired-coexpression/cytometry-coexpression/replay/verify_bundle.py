"""Offline integrity and frozen-receipt checks. Run with -I -B on trusted release bytes."""
import sys
sys.dont_write_bytecode = True
if __name__ == '__main__' and not sys.flags.safe_path:
    del sys.path[:1]  # script directory; prefer the documented -I launch
import csv
import hashlib
import json
import re
import stat
from decimal import Decimal
from pathlib import Path

# Digest of the complete inner list, not the digest of the outer archive.
SOURCE_ID = 'f763eaafc182e7aad4a5adf4ecb31e58a0c3a404afeee0a690c99a8c3e82af48'
FROZEN_ID = '78d86cb12812c98aba78429cd835243a4e4b897f147f375684546aca4f1af147'
TABLE_ID = '3664a89b7c634b444d363807f11244d38ea63d18b3b343b9d5740dbbc7c05074'
STUDY = 'studies/paired-coexpression'


def check(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def read_list(path):
    expected = {}
    for line in path.read_text(encoding='ascii').splitlines():
        h, name = line.split('  ', 1)
        check(re.fullmatch('[0-9a-f]{64}', h) and name not in expected, 'Malformed or duplicate entry')
        check(name in ('.gitignore', '.gitattributes') or all(
            re.fullmatch('[a-zA-Z0-9_][a-zA-Z0-9._-]*', x) and not x.endswith('.')
            and x.split('.')[0].upper() not in ('CON','AUX','PRN','NUL')
            and not re.fullmatch(r'(COM|LPT)\d', x.split('.')[0], re.I)
            for x in name.split('/')), 'Non-relative or unsafe name')
        expected[name] = h
    check(expected and len({n.casefold() for n in expected}) == len(expected), 'Empty list or name collision')
    return expected


def ordinary(p):
    st = p.lstat()
    check(not stat.S_ISLNK(st.st_mode) and not getattr(st, 'st_file_attributes', 0) & stat.FILE_ATTRIBUTE_REPARSE_POINT,
          'Link or reparse point: ' + p.name)
    if stat.S_ISDIR(st.st_mode):
        return False
    check(stat.S_ISREG(st.st_mode) and st.st_nlink == 1, 'Non-regular or hard-linked file: ' + p.name)
    return True


def inventory(root,allow_git=False):
    check(not ordinary(root), 'Not a directory')
    todo = [root]
    files = set()
    dirs = set()
    while todo:
        here = todo.pop()
        for p in here.iterdir():
            name = p.relative_to(root).as_posix()
            if ordinary(p):
                files.add(name)
            elif not (allow_git and name == '.git'):  # local Git metadata is not release content
                dirs.add(name)
                todo.append(p)
    check(dirs == {q.as_posix() for n in files for q in Path(n).parents if q != Path('.')},
          'Unexpected empty directory')
    return files


def verify_manifest(root):
    actual = inventory(root,allow_git=True)
    check('MANIFEST.sha256' in actual, 'Missing package manifest')
    actual.remove('MANIFEST.sha256')
    expected = read_list(root / 'MANIFEST.sha256')
    check(set(expected) == actual, 'Unexpected or missing files; use a fresh extraction')
    for name in sorted(actual):
        check(sha(root / name) == expected[name], 'Changed file: ' + name)
    return len(expected)


def verify_code(root):
    # All other shipped files, including the launcher, settings, study, code, and pins,
    # are locked separately from this verifier and the two manifest files themselves.
    n = verify_manifest(root)
    lock = root / 'replay/SOURCES.sha256'
    check(sha(lock) == SOURCE_ID, 'Source manifest identity')
    inner = read_list(lock)
    outer = read_list(root / 'MANIFEST.sha256')
    for name in ('replay/verify_bundle.py','replay/SOURCES.sha256'):
        check(name in outer, 'Missing bootstrap file')
        del outer[name]
    check(inner == outer, 'Package vs source manifest')
    study = root / STUDY
    frozen = root / 'replay/frozen.json'
    check(sha(frozen) == FROZEN_ID and sha(study/'TABLES.sha256') == TABLE_ID, 'Historical lock identity')
    spec = json.loads(frozen.read_bytes())
    refs = {k:v for k,v in spec['reference'].items() if k in spec['aggregates']}
    check(len(refs) == 50 and all(spec['aggregates'][k]['sha256'] == h for k,h in refs.items()),
          'Direct reference grid')
    check(spec['plan'] == spec['reference']['primary/analysis_plan.txt'] and
          spec['reference'].keys() - refs.keys() == {'primary/analysis_plan.txt',
             'primary/version_and_hashes.txt'}, 'Historical provenance')
    names = read_list(study/'INPUTS.sha256')
    check(len(names)==16 and names == {
        k.removeprefix(STUDY+'/'):h for k,h in inner.items() if k.startswith(STUDY+'/inputs/')},
        'Required study inputs')
    check(sum(h==refs.get(k.removeprefix('inputs/')) for k,h in names.items())==12,'Direct coverage')
    check(len(read_list(study/'TABLES.sha256')) == 18, 'Table grid')
    check(read_list(study/'PROTOCOL.sha256') == {'PROTOCOL.md':sha(study/'PROTOCOL.md')}, 'Public protocol')
    receipt_check(root/'replay')
    return n


def records(root, name):
    with (root / 'checks' / name).open(encoding='utf-8', newline='') as f:
        rows = list(csv.DictReader(f, strict=True))
    check(rows and all(None not in row and None not in row.values() for row in rows), 'Invalid CSV')
    return rows


def receipt_check(root):
    locked = json.loads((root / 'frozen.json').read_bytes())['aggregates']
    rows = records(root, 'aggregate_checks.csv')
    check(len(rows) == len(locked) == 86 and {r['table'] for r in rows} == set(locked), 'Coverage')
    n = cells = tables = 0
    for r in rows:
        item = locked[r['table']]
        check(r['status'] == 'PASS' and r['byte_match'] == 'True' and r['sha256'] == item['sha256']
              and int(r['rows']) == item['rows'], 'File comparison')
        if r['table'].endswith('.csv'):
            check(Decimal(r['max_abs']) == 0 and r['key'] not in ('', 'whole-file digest'), 'Key or value')
            check(int(r['cells']) == int(r['fields']) * int(r['rows']) == sum(int(r[k]) for k in
                  ['integer_literals', 'decimal_literals', 'empty', 'other']), 'Cell coverage')
            tables += 1
            n += int(r['rows'])
            cells += int(r['cells'])
        else:
            check(r['table'].endswith('.json') and r['key'] == 'JSON fields', 'Unclassified report')
    artifacts = records(root, 'exports.csv')
    check(len({r['artifact'] for r in artifacts}) == len(artifacts) == 24 and
          sum(r['artifact'].endswith('.pdf') for r in artifacts) == 6 and
          sum(r['artifact'].endswith('.tex') for r in artifacts) == 18 and
          all(r['status'] == 'PASS' and r['saved_sha256'] == r['rebuilt_sha256'] for r in artifacts),
          'Exhibit comparison')
    return tables, n, cells, len(artifacts)


if __name__ == '__main__':
    base = Path(__file__).resolve().parent
    print('Package files verified (excluding outer manifest):', verify_code(base.parent))
    tables, n, cells, exhibits = receipt_check(base)
    print(f'12 complete references and 4 display extracts. 86 frozen outputs. Historical checks: {tables} CSVs, {n} rows, {cells} cells, {exhibits} exhibits.')
    print('PASS: integrity and historical report consistency only. No data were reanalyzed.')
