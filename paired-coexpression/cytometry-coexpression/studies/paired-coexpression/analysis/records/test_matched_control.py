"""Synthetic fixtures only. Run python -B -m unittest -v test_matched_control."""
import csv
from fractions import Fraction as F
import hashlib
import io
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
from zipfile import ZipFile

import matched_control as mc
from review_checks import FIELDS


def sharp(q):
    return F(1), F(q, 100), F(q, 100)


def records(counts):
    return {(d, inst, *ep): sharp(q) for d,q in enumerate(counts)
            for inst in mc.INST for ep in mc.TARGETS}


def dump(rows):
    stream = io.StringIO(newline='')
    w = csv.DictWriter(stream, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
    return stream.getvalue().encode()


class MatchedTest(unittest.TestCase):
    def test_every_off_diagonal_in_both_orders(self):
        # First [10,20,30], last [15,20,25]. Off-diagonal differences
        # +10,+15,-5,+5,-15,-10. Diagonal is +5,0,-5.
        rows = mc.other_pairs('R1_train', range(3), records([10,20,30]), records([15,20,25]))
        self.assertEqual(len(rows),24)
        for x in rows:
            r = mc.summarize(x, 'different_donors', 3)
            strict = r['delta_pp'] == 5
            self.assertEqual((r['donors'], r['eligible']), (3,6))
            self.assertEqual((r['measured'], r['guaranteed'], r['sign_among_measured']),
                             (4,4,4) if strict else (6,6,6))
            self.assertEqual(r['guaranteed_latest_higher'], 2 if strict else 3)
            self.assertEqual(r['guaranteed_earliest_higher'], 2 if strict else 3)
            self.assertEqual(r['mean_d_pp'], 12.5 if strict else 10.0)
            self.assertEqual(r['mean_d_minus_g_pp'], 0.0)

    def test_distinct_minima_negative_gap_and_no_denominator(self):
        first = records([30,40,50])
        last = records([36,34,50])
        ep = mc.TARGETS[0]
        # First donor: measured +6 / +10, LX latest bounds [25,40].
        # d = 6, g = -5. Second donor has a sharp -6, d = g = 6.
        last[(0,'lx',*ep)] = (F(85,100),F(40,100),F(40,100))
        # At another endpoint both instruments force opposite signs.
        last[(0,'lx',*mc.TARGETS[1])] = sharp(10)
        rows = mc.pv.audit('R1_train',range(3),first,last)['changes.csv']
        mc.add_gap_means(range(3),first,last,rows)
        r = mc.summarize(rows[3],'same_donor',3)
        self.assertEqual((r['mean_d_pp'],r['mean_g_pp'],r['mean_d_minus_g_pp']),(6,0.5,5.5))
        self.assertEqual((r['measured'],r['guaranteed'],r['navios_claim_only']), (2,1,1))
        self.assertEqual((r['sign_of_measured_pct'],r['guaranteed_of_measured_pct']),(50,50))
        self.assertEqual(rows[4]['both_claim_opposite'],1)
        q = records([30,40,50])
        rows = mc.pv.audit('R1_train',range(3),q,q)['changes.csv']
        r = mc.summarize(mc.add_gap_means(range(3),q,q,rows)[0],'same_donor',3)
        for key in ('mean_d_pp','mean_g_pp','mean_d_minus_g_pp',
                    'sign_of_measured_pct','guaranteed_of_measured_pct'):
            self.assertEqual(r[key],'')
        self.assertEqual(r['measured_of_all_pct'],0)

    def test_synthetic_end_to_end_and_frozen_checks(self):
        group = 'R1_train'
        with TemporaryDirectory(dir=Path(__file__).parent) as temp:
            first, last, roster, source, out = [Path(temp)/n for n in
                ('first.csv','last.csv','roster.csv','synthetic.zip','output.csv')]
            ids = ['SYNTHETIC-%02d'%i for i in range(16)]
            with roster.open('w',newline='') as f:
                w = csv.writer(f)
                w.writerow(['group','donor','specimen','visit_ordinal'])
                for i,who in enumerate(ids):
                    for idx in ([3,2,1] if i<9 else [3,1]):
                        w.writerow([group,who,who+'-'+str(idx),idx])
            for path,suffix in [(first,'-1'),(last,'-3')]:
                with path.open('w',newline='') as f:
                    w = csv.writer(f)
                    w.writerow(FIELDS)
                    for i,who in enumerate(ids):
                        for inst in mc.INST:
                            for ep in mc.TARGETS:
                                q = 10+4*i
                                w.writerow([who,who+suffix,inst,*ep,200,100,q,100-q,0,0])
            paired = mc.pv.audit(group,*mc.pv.load(group,first,last,roster))
            hashes = {}
            with ZipFile(source,'w') as z:
                for name,rows in paired.items():
                    blob = dump(rows)
                    hashes[name] = hashlib.sha256(blob).hexdigest()
                    z.writestr('visits/'+group+'/'+name,blob)
            args = group, first, last, roster, source, out
            with self.assertRaises(ValueError):
                mc.run(*args)
            self.assertFalse(out.exists())
            with patch.dict(mc.FROZEN,{group:hashes}):
                paired['transfer.csv'][0]['tied'] += 1
                with self.assertRaisesRegex(ValueError,'Paired replay differs'):
                    mc.verify_paired(group,paired,source)
                self.assertEqual(mc.run(*args), 48)
                with out.open(newline='') as f:
                    rows = list(csv.DictReader(f))
                self.assertEqual({r['eligible'] for r in rows}, {'16','240'})
                self.assertEqual(rows[0]['measured'],'0')
                self.assertEqual(rows[1]['guaranteed'],'240')
                self.assertNotIn('SYNTHETIC',out.read_text())
                with self.assertRaises(FileExistsError):
                    mc.run(*args)


if __name__ == '__main__':
    unittest.main()
