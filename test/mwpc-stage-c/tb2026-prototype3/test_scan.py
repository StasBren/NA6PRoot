from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from xml.etree import ElementTree
import scan


class Checks(unittest.TestCase):
    def test_matched_scan(self):
        self.assertEqual(scan.GRID, [1600,1650,1700,1750,1800,1825,1850,1875,1900,1925,1950])
        self.assertEqual(scan.ratio_error([(1,0),(3,12)])[0], 3)
        with self.assertRaises(ValueError):
            scan.ratio_error([(0,0)])

    def test_log(self):
        rows = [['run','HV [V]','VMMthr - baseline [mV]','gain [mV/fC]','Beam state','note','MPV','Gain'],
                ['Silver chamber (chamber0)'], [1,1800,35,3,'On','','Masks'],
                [2,1800,35,3,'On','',100,6656], ['New chamber (chamber1)'],
                [3,1800,70,6,'On','tripped',200,None]]
        a,b = scan.extract(rows)
        self.assertEqual((a['chamber'],b['chamber']), (0,1))
        self.assertEqual(a['cut_fC'], b['cut_fC'])
        self.assertAlmostEqual(a['inferred_gain'], b['inferred_gain'])
        self.assertEqual(b['flags'], 'trip')
        rows[3][-1] = 333
        with self.assertRaises(ValueError):
            scan.extract(rows)

    @staticmethod
    def generate(cmd, cwd, **kwargs):
        args = list(cmd[1:])
        while args and args[0].startswith('--'):
            args = args[2:]
        key = int(args[0])
        n = 0 if key == 11 else 2
        scan.write(cwd/'track.csv',[dict(seed=key,x0_cm=0,clusters=n,primaries=n,outside=0,in_wire=0)])
        scan.write(cwd/'primaries.csv',[dict(i=i,x_cm=0,y_cm=.1,z_cm=0,t_ns=0)
                   for i in range(n)], ['i','x_cm','y_cm','z_cm','t_ns'])
        fields = 'hv i rng births ni ne endpoints collected attached other plus minus'.split()+scan.ANGLES+['plane']
        rows = []
        for h in args[1:]:
            for i in range(n):
                r = dict.fromkeys(fields,0)
                k = int(h)//100*i
                r.update(i=i,hv=h,births=k,ni=k,endpoints=k+1,collected=k,
                         attached=1,plus=k,a27=k)
                rows.append(r)
        scan.write(cwd/'avalanches.csv',rows,fields)

    def test_log_as_excel_floats(self):
        # openpyxl returns numeric cells as floats in the real workbook
        rows = [['run','HV [V]','VMMthr - baseline [mV]','Ch0 Current [nA]','gain [mV/fC]','Beam state',
                 'note','MPV','Gain'],
                [None,'Silver chamber (chamber0)'], [88.0,1700.0,40.0,300.0,3.0,'On ','',363.0,24161.28],
                [None,'New chamber (chamber1)'], [114.0,1700.0,35.0,0.0,3.0,'On ','',330.0,21964.8]]
        a,b = scan.extract(rows)
        self.assertEqual((a['run'],a['chamber'],a['hv'],b['run'],b['chamber']), (88,0,1700,114,1))
        self.assertEqual(a['chamber_current_logged'], '300.0')
        self.assertEqual(a['flags'], '')

    def test_driver(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)/'run'
            args = (Path(__file__),root,2,[1600,1800],10)
            with patch('scan.subprocess.run',side_effect=self.generate) as call:
                scan.execute(*args)
                scan.execute(*args)
                self.assertEqual(call.call_count,2)
            a,b = scan.read(root/'results'/'summary.csv')
            self.assertEqual(float(a['ion_gain']),8.)
            self.assertEqual(float(b['ion_gain']),9.)
            self.assertEqual(float(a['primaries_mean']),1.)
            self.assertEqual(float(a['zero_birth_fraction']),.5)
            self.assertEqual(int(a['plane']),0)
            self.assertEqual(int(a['seed_births_max']),16)
            call_args = call.call_args_list[0][0][0]
            self.assertEqual(call_args[1:5], ['--pressure','760.0','--temperature','293.15'])
            self.assertEqual(len(scan.read(root/'results'/'events.csv')),4)
            ElementTree.parse(root/'results'/'gain.svg')
            with self.assertRaises(ValueError):
                scan.execute(Path(__file__),root,1,[1600],10)
            f = root/'track_10'/'avalanches.csv'
            f.write_text(f.read_text().splitlines()[0]+'\n')
            with self.assertRaises(ValueError):
                scan.validate(f.parent,10,[1600,1800])
            with self.assertRaises(ValueError):
                scan.execute(*args)

    def test_parallel_matches_serial(self):
        with tempfile.TemporaryDirectory() as temp:
            out = []
            for jobs in (1, 3):
                root = Path(temp)/('run%d' % jobs)
                with patch('scan.subprocess.run', side_effect=self.generate):
                    scan.execute(Path(__file__), root, 4, [1600, 1800], 10, jobs=jobs)
                out.append((root/'results'/'summary.csv').read_text())
            self.assertEqual(out[0], out[1])

    def test_failure_never_publishes(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)/'run'
            with patch('scan.subprocess.run',side_effect=RuntimeError('failed event')):
                with self.assertRaises(RuntimeError):
                    scan.execute(Path(__file__),root,1,[1600],10)
            self.assertFalse((root/'results').exists())
            self.assertFalse((root/'track_10').exists())


if __name__ == '__main__':
    unittest.main()
