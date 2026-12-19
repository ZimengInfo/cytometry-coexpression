"""Data-free tests of the portability boundary. The full run adds study-specific gates."""
import sys
sys.dont_write_bytecode = True
if __name__ == '__main__' and not sys.flags.safe_path:
    del sys.path[:1]  # script directory; prefer the documented -I launch
import unittest, tempfile, zipfile, hashlib
from pathlib import Path
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
# Run the trusted entry-point check by filename, with the project still off sys.path.
# In particular an unlisted local module cannot shadow a standard-library import.
import runpy
verify_code = runpy.run_path(str(HERE / 'verify_bundle.py'))['verify_code']
verify_code(ROOT)
sys.path.insert(0, str(HERE))
from controls import fresh, digest, hashes, verify_inputs, safe_unpack, normal, fingerprint
from prepare_descriptor import SCHEMA, DESCRIPTOR

class Safety(unittest.TestCase):
    def setUp(self):
        t=tempfile.TemporaryDirectory(); self.addCleanup(t.cleanup);self.p=Path(t.name)
    def test_no_overwrite(self):
        with self.assertRaises(FileExistsError): fresh(self.p)
    def test_zip_escape(self):
        for name in ['../bad','/bad','b:\\bad','../x/y','.//bad','AUX','x/../bad']:
            z=self.p/'a.zip'
            with zipfile.ZipFile(z,'w') as h:h.writestr(name,'q')
            with self.assertRaises(ValueError):safe_unpack(z,self.p/'out',digest(z))
            self.assertFalse((self.p/'out').exists())
    def test_pass_then_mutate(self):
        f=self.p/'a.csv'; f.write_bytes(b'abc\r\n'); receipt=hashes(self.p)
        verify_inputs(self.p,receipt);f.write_bytes(b'abc\n')
        self.assertEqual(normal(f),b'abc\n')
        with self.assertRaises(ValueError):verify_inputs(self.p,receipt)
    def test_canonical(self):
        self.assertEqual(fingerprint({'z':1,'q':True}),fingerprint({'q':True,'z':1}))
        self.assertNotEqual(fingerprint([1,2]),fingerprint([2,1]))
    def test_schema(self):
        from runtime import LOCK
        self.assertEqual((SCHEMA,DESCRIPTOR),(LOCK['schema'],LOCK['descriptor']))
    def test_trace(self):
        from runtime import Trace
        t=Trace(self.p);t.equal('gate','a',1,1)
        with self.assertRaisesRegex(ValueError,'mismatch'):t.equal('gate','b',2,3)
        self.assertTrue((self.p/'STOP.json').is_file())
        with self.assertRaises(Exception):t.equal('gate','c',4,5)
        self.assertNotIn('"c"',(self.p/'STOP.json').read_text())
    def test_inputs(self):
        from runtime import check_data
        with self.assertRaises(Exception):check_data(self.p)
    def test_counts(self):
        from primary import layout
        self.assertEqual(layout('FORT'),'fort_pilot')
        self.assertEqual(layout('R1_train'),'local/run_R1_train')
        with self.assertRaises(ValueError):layout('other')
    def test_aggregate_selection(self):
        from stages import archive, row_count
        f=self.p/'a.csv';f.write_bytes(b'one,two\r\n1,2\r\n')
        self.assertEqual(row_count(f),1)
        out=self.p/'subset.zip';archive(out,self.p,['a.csv'])
        with zipfile.ZipFile(out) as z:self.assertEqual(z.namelist(),['a.csv'])
        with self.assertRaises(FileExistsError):archive(out,self.p,['a.csv'])
    def test_frozen_policy(self):
        from stages import catalog
        from runtime import LOCK
        a=set(catalog('overlap'));self.assertEqual(len(a),15)
        self.assertTrue(all('overlap/'+n in LOCK['aggregates'] for n in a))
        with self.assertRaises(ValueError):catalog('../elsewhere')
    def test_frozen_grid(self):
        from visits import triplet, selected_reference
        self.assertEqual([p.name for p in triplet(self.p,'R1_test')],['earliest.csv','latest.csv','roster.csv'])
        with self.assertRaises(ValueError):triplet(self.p,'R2')
        self.assertEqual(len(selected_reference('visits')),6)
        self.assertEqual(len(selected_reference('thresholds')),2)
    def test_report_inputs(self):
        from runtime import DISPLAY, REFERENCE, LOCK
        from summary_inputs import SUBSETS
        self.assertEqual(set(DISPLAY)-set(REFERENCE),set(SUBSETS))
        self.assertNotIn('fort_example.csv',LOCK['reference'])
    def test_unique_keys_and_numbers(self):
        from reconcile import keyed, compare_csv
        a=b'group,x,y,z\nA,2,0.001,\nB,3,3.2,ok\n'
        b=b'group,x,y,z\nB,3,3.2,ok\nA,2,0.001,\n'
        self.assertEqual(compare_csv(a,b,['group'])['rows'],2)
        for c in [b.replace(b'B,',b'A,'), b.replace(b',2,',b',4,'),b.replace(b'0.001',b'0.00100001'),b.replace(b'0.001,',b'0.001,0'),b.replace(b'ok',b'nan')]:
            with self.assertRaises(ValueError):compare_csv(a,c,['group'])
    def test_ledger_keys(self):
        from reconcile import KEYS
        self.assertTrue('delete_any_k' in KEYS and 'arm' in KEYS)
    def test_cli_modes(self):
        from run import parse
        from contextlib import redirect_stderr
        from io import StringIO
        args=['--out',str(self.p/'new'),'--python312','py312']
        self.assertEqual(parse(['aggregate',*args]).mode,'aggregate')
        self.assertEqual(parse(['public','--data','X','--descriptor','Y',*args]).mode,'public')
        with redirect_stderr(StringIO()):
            for tail in [['public'],['saved'],['aggregate','--archives','X'],['public','--data','X'],['aggregate','--data','X'],['public','--data','X','--descriptor','Y','--review','Z']]:
                with self.assertRaises(SystemExit):parse([*tail,*args])
    def test_guarded_output(self):
        from run import protect
        from runtime import BASE
        src=self.p/'in';src.mkdir()
        for dst in (self.p, src/'nested',BASE/'outputs',BASE.parent/'studies'/'out',self.p/'in/../in/child'):
            with self.assertRaises(ValueError): protect(dst,[src])
        protect(self.p/'new',[src])
        self.assertFalse((self.p/'new').exists())
    def test_software_manifest(self):
        from verify_bundle import verify_code
        from runtime import BASE
        clone=self.clone()
        self.assertEqual(verify_code(clone),verify_code(BASE.parent))
        target=clone/'replay/engine/code/masks.py'
        target.write_bytes(target.read_bytes()+b'# mutation\n')
        with self.assertRaises(ValueError):verify_code(clone)
        lock=clone/'replay/SOURCES.sha256'
        lock.write_bytes(lock.read_bytes()*2)
        with self.assertRaises(ValueError):verify_code(clone)

    def clone(self):
        from runtime import BASE
        import shutil
        dest=self.p/'copy with space'
        shutil.copytree(BASE.parent,dest,ignore=shutil.ignore_patterns('.git'))
        return dest

    def test_launcher_is_read_only_by_default(self):
        import os, subprocess
        clone=self.clone()
        env=os.environ.copy()
        for n in ['PYTHONDONTWRITEBYTECODE','PYTHONPYCACHEPREFIX']:env.pop(n,None)
        before=hashes(clone)
        for name in ['run.py','test_replay.py']:
            subprocess.run([sys.executable,'-I','replay/'+name,'--help'],cwd=clone,env=env,
                           check=True,capture_output=True)
        self.assertFalse(list(clone.rglob('*.pyc')))
        self.assertEqual(before,hashes(clone))

    def test_check_before_local_imports(self):
        import subprocess
        clone=self.clone()
        marker=clone/'executed'
        (clone/'replay/controls.py').write_bytes(b'open("executed", "w").close()\n')
        p=subprocess.run([sys.executable,'-I','-B','replay/run.py','--help'],cwd=clone,capture_output=True)
        self.assertNotEqual(p.returncode,0)
        self.assertIn(b'Changed file: replay/controls.py',p.stderr)
        self.assertFalse(marker.exists())

    def test_no_module_shadow_before_verification(self):
        import subprocess
        clone=self.clone()
        (clone/'replay/csv.py').write_bytes(b'open("unverified", "w").close()\n')
        for name in ('run.py','test_replay.py'):
            p=subprocess.run([sys.executable,'-I','-B','replay/'+name,'--help'],cwd=clone,capture_output=True)
            self.assertNotEqual(p.returncode,0)
            self.assertIn(b'Unexpected or missing files',p.stderr)
            self.assertFalse((clone/'unverified').exists())

    def test_resealed_outer_list_is_insufficient(self):
        from verify_bundle import verify_code, verify_manifest
        clone=self.clone()
        f=clone/'studies/paired-coexpression/analysis/make_figures.py'
        old=digest(f);f.write_bytes(f.read_bytes()+b'# altered\n')
        inner=clone/'replay/SOURCES.sha256'
        prior=digest(inner)
        inner.write_bytes(inner.read_bytes().replace(old.encode(),digest(f).encode()))
        outer=clone/'MANIFEST.sha256'
        outer.write_bytes(outer.read_bytes().replace(old.encode(),digest(f).encode()).replace(prior.encode(),digest(inner).encode()))
        self.assertGreater(verify_manifest(clone),0)
        with self.assertRaisesRegex(ValueError,'Source manifest identity'):verify_code(clone)

    def test_locked_assets_and_study(self):
        from verify_bundle import verify_code
        from runtime import REFERENCE,LOCK
        self.assertEqual((len(REFERENCE),len(LOCK['aggregates'])),(12,86))
        self.assertEqual(set(LOCK['assets']),{'CORE.03-1-gatedCD3.7z','FORT.03-1-gatedCD3.7z','GATINGSETS.7z','patientdata.7z'})
        clone=self.clone()
        for name in ['replay/frozen.json','replay/requirements-313.txt','replay/requirements-312.txt',
                     'replay/checks/exports.csv','studies/paired-coexpression/PROTOCOL.md',
                     'studies/paired-coexpression/inputs/primary/summary.csv']:
            p=clone/name
            data=p.read_bytes();p.write_bytes(data+b' ')
            with self.assertRaises(ValueError):verify_code(clone)
            p.unlink()
            with self.assertRaises(ValueError):verify_code(clone)
            p.write_bytes(data)
        x=clone/'studies/paired-coexpression/inputs/fort_example.csv'
        self.assertFalse(x.exists());x.write_bytes(b'unlisted')
        with self.assertRaises(ValueError):verify_code(clone)

    def test_optional_control_identity(self):
        from runtime import LOCK
        from reconcile import attach
        for name in LOCK['source_archives']:(self.p/name).write_bytes(b'bad')
        with self.assertRaises(ValueError):attach(None,self.p)

    def test_exact_external_inputs(self):
        from runtime import check_data, LOCK
        from controls import verify_inputs
        from unittest.mock import patch
        ARCHIVE='FORT.03-1-gatedCD3.7z'
        from stages import check_saved_directory
        assets={k:{'size':1,'sha256':digest(b'x')} for k in LOCK['assets']}
        with patch.dict(LOCK,assets=assets):
            (self.p/ARCHIVE).write_bytes(b'x')
            with self.assertRaises(ValueError):check_data(self.p)
            for name in assets:(self.p/name).write_bytes(b'x')
            check_data(self.p)
            other=self.p/'unrelated.zip';other.write_bytes(b'x')
            with self.assertRaises(ValueError):check_data(self.p)
            other.unlink()
            (self.p/'patientdata.7z').write_bytes(b'y')
            with self.assertRaises(ValueError):check_data(self.p)
            for name in assets:(self.p/name).unlink()
        archive=self.p/'controls';archive.mkdir()
        fake={name:digest(b'x') for name in LOCK['source_archives']}
        for name in fake:(archive/name).write_bytes(b'x')
        verify_inputs(archive,fake)
        (archive/'unknown.zip').write_bytes(b'x')
        with self.assertRaises(ValueError):verify_inputs(archive,fake)
        saved=self.p/'saved';saved.mkdir()
        for group in ('FORT','R1_train','R1_validation','R1_test','R2'):
            (saved/group).mkdir()
            for name in ('input_counts.csv','bridge_bounds.csv.gz'):(saved/group/name).write_bytes(b'x')
        for name in LOCK['visit_inputs']:(saved/name).write_bytes(b'x')
        with self.assertRaisesRegex(ValueError,'changed repeat input'):check_saved_directory(saved)
        with patch.dict(LOCK,visit_inputs={n:digest(b'x') for n in LOCK['visit_inputs']}):
            check_saved_directory(saved)
            (saved/'R1_test/unlisted.csv').write_bytes(b'x')
            with self.assertRaisesRegex(ValueError,'saved input file grid'):check_saved_directory(saved)

    def test_no_local_selection(self):
        self.assertFalse((HERE/'illustration.py').exists())
        self.assertFalse((HERE/'schema.py').exists())

    def test_runtime_safety(self):
        from runtime import require_runtime,make_env
        from run import binary_7z
        with self.assertRaises(ValueError):require_runtime(sys.executable,make_env(),'312')
        with self.assertRaises(ValueError):binary_7z(str(self.p/'missing'))

    def test_missing_result_stops(self):
        from types import SimpleNamespace
        from reconcile import check_members
        for subset in (False,True):
            with self.assertRaisesRegex(ValueError,'regenerated set'):
                check_members(SimpleNamespace(out=self.p),subset)

    def test_release_manifest(self):
        from verify_bundle import verify_manifest
        tree=self.p/'portable';tree.mkdir();x=tree/'one.txt';x.write_bytes(b'verify')
        line=digest(x)+'  one.txt\n';manifest=tree/'MANIFEST.sha256'
        manifest.write_text(line,encoding='ascii')
        self.assertEqual(verify_manifest(tree),1)
        x.write_bytes(b'changed')
        with self.assertRaises(ValueError):verify_manifest(tree)
        x.write_bytes(b'verify')
        for bad in [line+line, line.replace('one.txt','../one.txt'),line.replace('one.txt','MANIFEST.sha256')]:
            manifest.write_text(bad,encoding='ascii')
            with self.assertRaises(ValueError):verify_manifest(tree)
        manifest.write_text(line,encoding='ascii');(tree/'extra').write_bytes(b'unexpected')
        with self.assertRaises(ValueError):verify_manifest(tree)
    def test_runtime_lock_transitive(self):
        from importlib import metadata
        from runtime import BASE
        pins=dict(x.split('==') for x in (BASE/'requirements-313.txt').read_text().splitlines() if x)
        self.assertEqual(pins.get('cloudpickle'),metadata.version('cloudpickle'))
if __name__=='__main__': unittest.main()
