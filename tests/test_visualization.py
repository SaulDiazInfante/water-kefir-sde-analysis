import csv
import importlib.util
import subprocess
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
spec = importlib.util.spec_from_file_location('plot_results', ROOT / 'visualization/plot_results.py')
plot = importlib.util.module_from_spec(spec)
spec.loader.exec_module(plot)


class AnalysisIntegrationTests(unittest.TestCase):
    def test_csv_and_figure_from_analysis(self):
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            target = work / 'data/raw'
            target.mkdir(parents=True)
            (target / 'waterKefirTrialsReferece.csv').write_bytes(
                (ROOT / 'data/raw/waterKefirTrialsReferece.csv').read_bytes())
            subprocess.run([str(ROOT / 'three_real_ferme'), '6'], cwd=work,
                           check=True, capture_output=True, text=True)
            run_dirs = list((work / 'outputs').glob('run_*'))
            self.assertEqual(len(run_dirs), 1)
            run = run_dirs[0]
            with (run / 'analysis_results.csv').open(newline='') as stream:
                rows = list(csv.DictReader(stream))
            self.assertEqual(len(rows), 45)
            self.assertEqual({r['model'] for r in rows}, {'gompertz', 'logistic', 'von_bertalanffy'})
            self.assertAlmostEqual(float(rows[1]['time_hours']), 6)
            self.assertAlmostEqual(float(rows[0]['trial_1']), 14.0047)
            self.assertAlmostEqual(float(rows[0]['observed_mean']), (14.0047+14.86993+14.1038)/3)
            summary = {r['model']: r for r in rows if float(r['time_hours']) == 6}
            samples = {key: [] for key in summary}
            count = 0
            with (run / 'simulation_paths.csv').open(newline='') as stream:
                for path in csv.DictReader(stream):
                    count += 1
                    if int(path['step']) == 1:
                        self.assertAlmostEqual(float(path['time_hours']), 6)
                        samples[path['model']].append(float(path['biomass_g_per_l']))
            self.assertEqual(count, 3 * 10000 * 15)
            for key, values in samples.items():
                self.assertEqual(len(values), 10000)
                values.sort()
                self.assertAlmostEqual(float(summary[key]['predicted_mean']), sum(values)/len(values), places=10)
                self.assertAlmostEqual(float(summary[key]['lower_95']), values[249], places=10)
                self.assertAlmostEqual(float(summary[key]['upper_95']), values[9749], places=10)
            with (run / 'run_metadata.csv').open(newline='') as stream:
                metadata = {r['key']: r['value'].strip() for r in csv.DictReader(stream)}
            self.assertEqual(metadata['simulation_count_per_model'], '10000')
            self.assertEqual(metadata['seed_vector_value'], '20261209')
            self.assertEqual(float(metadata['observation_interval_hours']), 6)
            self.assertFalse(list(work.glob('*.txt')))
            subprocess.run([str(ROOT / 'three_real_ferme'), '6'], cwd=work,
                           check=True, capture_output=True, text=True)
            self.assertEqual(len(list((work / 'outputs').glob('run_*'))), 2)
            self.assertTrue((run / 'analysis_results.csv').is_file())
            grouped = plot.read_results(run / 'analysis_results.csv')
            svg = plot.render(grouped)
            root = ET.fromstring(svg)
            for label in ('Gompertz', 'Logistic', 'von Bertalanffy', 'Empirical mean'):
                self.assertIn(label, svg)
            self.assertEqual(len(root.findall('.//{http://www.w3.org/2000/svg}polygon')), 3)
            self.assertEqual(sum(r.get('fill') == 'none' for r in root.findall('.//{http://www.w3.org/2000/svg}rect')), 1)

    def test_missing_columns_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'bad.csv'
            path.write_text('model,time_hours\ngompertz,0\n')
            with self.assertRaisesRegex(ValueError, 'missing required columns'):
                plot.read_results(path)


if __name__ == '__main__':
    unittest.main()
