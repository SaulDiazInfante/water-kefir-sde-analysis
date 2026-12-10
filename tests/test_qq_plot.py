import math
import sys
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'visualization'))
import qq_plot


class InnovationTests(unittest.TestCase):
    def test_known_transitions_and_boundary_exclusion(self):
        rate, sigma, dt = 0.1, 0.2, 2.0
        rows = [dict(time_hours=t, trial_1=v, trial_2=v, trial_3=v,
                     rate_per_hour=rate, diffusion_per_sqrt_hour=sigma)
                for t, v in [(0, 0.5), (dt, 0.75), (2*dt, 1.0)]]
        grouped = {key: rows for _, key, _, _, _ in qq_plot.MODELS}
        records = qq_plot.innovations(grouped)
        by_model = {key: [r for r in records if r['model'] == key] for key in grouped}
        self.assertEqual([len(by_model[k]) for k in grouped], [6, 6, 3])
        phi = math.exp(-rate*dt)
        var = sigma**2*(1-phi**2)/(2*rate)
        expected_g = (math.log(.75)-phi*math.log(.5)+sigma**2*(1-phi)/(2*rate))/math.sqrt(var)
        expected_l = (math.log(.75/.5)-(rate*(1-.5)-sigma**2/2)*dt)/(sigma*math.sqrt(dt))
        expected_v = -(math.log((1-.75)/(1-.5))+(rate+sigma**2/2)*dt)/(sigma*math.sqrt(dt))
        for key, expected in [('gompertz', expected_g), ('logistic', expected_l), ('von_bertalanffy', expected_v)]:
            self.assertAlmostEqual(by_model[key][0]['innovation'], expected)
        root = ET.fromstring(qq_plot.render(records))
        self.assertEqual(len(root.findall('.//{http://www.w3.org/2000/svg}circle')), len(records))

    def test_zero_diffusion_rejected(self):
        rows = [dict(time_hours=0, trial_1=1, trial_2=1, trial_3=1,
                     rate_per_hour=0.1, diffusion_per_sqrt_hour=0)]
        grouped = {key: rows for _, key, _, _, _ in qq_plot.MODELS}
        with self.assertRaisesRegex(ValueError, 'Invalid or inconsistent'):
            qq_plot.innovations(grouped)
