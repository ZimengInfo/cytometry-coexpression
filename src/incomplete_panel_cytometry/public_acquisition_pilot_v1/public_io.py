"""Read-only public archive intake. No inferred patient identities or compensation."""
from __future__ import annotations
import csv, hashlib, json, os, re, shutil, stat, tempfile, zipfile
from pathlib import Path, PurePosixPath
from typing import Any
import numpy as np

PUBLIC_URL = 'https://zenodo.org/records/7883291/files/Imputation%20Manuscript%20Data.zip?download=1'
PUBLIC_MD5 = '2e70a3d36c92bfe4b7d43ae25214c84d'


def file_hash(path: Path, algorithm: str = 'sha256') -> str:
    h = hashlib.new(algorithm)
    with Path(path).open('rb') as f:
        for chunk in iter(lambda: f.read(8 * 1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def safe_member(name: str) -> bool:
    p = PurePosixPath(name.replace('\\', '/'))
    return bool(name) and not p.is_absolute() and '..' not in p.parts and not re.match(r'^[A-Za-z]:', name)


def classify_member(name: str) -> str:
    low = name.lower()
    if not low.endswith('.fcs'):
        return 'other'
    # Exclusions precede candidate recognition. Filename alone never constitutes approval.
    if any(t in low for t in ['_exprs', 'infinicyt', 'cytofmerge', 'cytobackbone', 'cycombine', '_merged', 'aggregate']):
        return 'derived_or_combined_do_not_train'
    if re.search(r'_ff[12]\.fcs$', low):
        return 'published_pseudotube_do_not_treat_as_independent_sample'
    if low.endswith('_gt.fcs'):
        return 'candidate_author_transformed_ground_truth_requires_audit'
    return 'other_fcs_requires_audit'


def inventory_archive(archive: Path, output: Path, expected_md5: str | None = PUBLIC_MD5,
                      verify_crc: bool = True) -> dict[str, Any]:
    output.mkdir(parents=True, exist_ok=False)
    md5, sha = file_hash(archive, 'md5'), file_hash(archive)
    if expected_md5 and md5 != expected_md5:
        raise ValueError('Archive MD5 does not match published record; do not proceed.')
    rows, seen = [], set()
    with zipfile.ZipFile(archive) as z:
        for info in z.infolist():
            if info.filename in seen:
                raise ValueError(f'Duplicate archive member: {info.filename}')
            seen.add(info.filename)
            if not safe_member(info.filename):
                raise ValueError('Unsafe archive member path')
            if stat.S_ISLNK(info.external_attr >> 16):
                raise ValueError('Archive symlinks are not accepted')
            rows.append(dict(member=info.filename, size=info.file_size, compressed_size=info.compress_size,
                             crc32=f'{info.CRC:08x}', role=classify_member(info.filename)))
        bad = z.testzip() if verify_crc else None
        if bad:
            raise ValueError(f'ZIP CRC failure: {bad}')
    with (output/'inventory.csv').open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=['member','size','compressed_size','crc32','role'])
        w.writeheader(); w.writerows(rows)
    report = dict(status='inventory_only_not_dataset_approval', md5=md5, sha256=sha,
                  archive_bytes=archive.stat().st_size, entries=len(rows), crc_checked=verify_crc,
                  candidates=[r['member'] for r in rows if r['role'].startswith('candidate_')])
    (output/'audit.json').write_text(json.dumps(report, indent=2), encoding='utf-8')
    return report


def inspect_fcs(path: Path, *, factory=None) -> dict[str, Any]:
    """Metadata only. Real FlowIO backend is optional until local dependency installation."""
    if factory is None:
        from flowio import FlowData
        factory = FlowData
    fd = factory(str(path), only_text=True)
    if int(fd.text.get('nextdata', '0')) != 0:
        raise ValueError('Multi-dataset FCS requires separate audit; no implicit first-dataset choice.')
    channels = [dict(parameter_number=i+1, pnn=n, pns=fd.pns_labels[i])
                for i,n in enumerate(fd.pnn_labels)]
    return dict(events=int(fd.event_count), parameters=int(fd.channel_count), channels=channels,
                datatype=fd.text.get('datatype'), cytometer=fd.text.get('cyt'),
                filename_keyword=fd.text.get('fil'), sha256=file_hash(path),
                has_spillover_metadata=any(k in fd.text for k in ['spill','spillover']),
                compensation_state='not_inferable_from_presence_of_matrix_alone')


def validate_approved_manifest(m: dict) -> None:
    if m.get('status') != 'approved_after_file_metadata_audit':
        raise ValueError('Manifest is not approved after actual file/metadata audit.')
    if m.get('identity_unit') != 'patient' or not str(m.get('identity_evidence','')).strip():
        raise ValueError('Document patient linkage; a filename is not automatically a patient.')
    if m.get('transform_state') != 'author_compensated_arcsinh_gt':
        raise ValueError('Only verified author-compensated/arcsinh GT is supported in this version.')
    if len(m.get('samples', [])) < 2:
        raise ValueError('Need independently mapped samples; empty manifests are not executable.')
    ids=set(); hashes=set()
    for s in m['samples']:
        for key in ['sample_id','patient_id','member','sha256','marker_to_pnn','preprocessing_evidence']:
            if not s.get(key): raise ValueError(f'Missing manifest field: {key}')
        if s['sample_id'] in ids: raise ValueError('Duplicate sample identifier')
        if s['sha256'] in hashes: raise ValueError('Same physical FCS registered twice')
        ids.add(s['sample_id']); hashes.add(s['sha256'])
        if not re.fullmatch(r'[A-Za-z0-9_-]+',s['sample_id']): raise ValueError('Unsafe sample identifier')
        if not safe_member(s['member']) or not s['member'].lower().endswith('_gt.fcs'):
            raise ValueError('Expected specifically reviewed author GT, not an imputed/aggregate file.')
        if not classify_member(s['member']).startswith('candidate_'): raise ValueError('Derived input rejected')
        mapping=s['marker_to_pnn']
        if len(set(mapping.values())) != len(mapping): raise ValueError('Two markers mapped to one channel')
        if any(re.search(r'original.?id|dataset|imp_state|fsom|time|fsc|ssc',str(v),re.I)
               for v in mapping.values()): raise ValueError('Identifier/scatter/derived channel in marker mapping')


def convert_gt(path: Path, marker_to_pnn: dict[str,str], *, factory=None) -> tuple[np.ndarray,list[str]]:
    if factory is None:
        from flowio import FlowData
        factory=FlowData
    fd=factory(str(path))
    if int(fd.text.get('nextdata','0')) != 0: raise ValueError('Multiple FCS datasets')
    if fd.text.get('datatype','').upper() not in {'F','D'}:
        raise ValueError('Expected floating-point author GT; integer representation requires review')
    names=list(fd.pnn_labels)
    if len(set(names)) != len(names): raise ValueError('Duplicate PnN labels')
    x=np.asarray(fd.as_array(preprocess=False),dtype=np.float64)
    if x.shape != (fd.event_count, fd.channel_count) or not np.isfinite(x).all():
        raise ValueError('Shape or nonfinite FCS data issue; no silent filtering')
    selected=[]
    for marker,pnn in marker_to_pnn.items():
        if pnn not in names: raise ValueError(f'Explicit channel {pnn} missing')
        idx=names.index(pnn); pno=idx+1
        gain=float(fd.text.get(f'p{pno}g','1'))
        decades=[float(v) for v in fd.text.get(f'p{pno}e','0,0').split(',')]
        if gain != 1 or decades != [0.,0.]:
            raise ValueError('Stored GT scaling is nontrivial; require independently verified decoding')
        selected.append(idx)
    # Values are already transformed according to audited upstream provenance.
    return x[:,selected], list(marker_to_pnn)


def prepare_npz(archive: Path, approved_path: Path, output: Path) -> dict:
    manifest=json.loads(approved_path.read_text(encoding='utf-8'))
    validate_approved_manifest(manifest)
    if file_hash(archive,'md5') != PUBLIC_MD5: raise ValueError('Unexpected public archive')
    output.mkdir(parents=True,exist_ok=False)
    prepared=dict(dataset_id=manifest['dataset_id'],status='prepared_verified_gt',
                  identity_unit='patient',identity_evidence=manifest['identity_evidence'],
                  input_manifest_sha256=file_hash(approved_path),transform_state=manifest['transform_state'],samples=[])
    with zipfile.ZipFile(archive) as z:
        for s in manifest['samples']:
            with tempfile.TemporaryDirectory() as td:
                fcs=Path(td)/'sample_gt.fcs'
                with z.open(s['member']) as fi,fcs.open('wb') as fo: shutil.copyfileobj(fi,fo)
                if file_hash(fcs)!=s['sha256']:raise ValueError('FCS hash disagrees with approved manifest')
                x,markers=convert_gt(fcs,s['marker_to_pnn'])
                dst=output/(s['sample_id']+'.npz')
                np.savez_compressed(dst,X=x,markers=np.array(markers),row_id=np.arange(len(x),dtype=np.int64))
                prepared['samples'].append(dict(sample_id=s['sample_id'],patient_id=s['patient_id'],
                    path=dst.name,sha256=file_hash(dst),events=len(x),specimen_type=s.get('specimen_type','unknown')))
    (output/'prepared_manifest.json').write_text(json.dumps(prepared,indent=2),encoding='utf-8')
    return prepared
