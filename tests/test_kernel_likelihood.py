import math
import sys
import unittest
from pathlib import Path

try:
    import numpy as np
except ImportError:
    np = None
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'studies'))
if np is not None:
    import kernel_likelihood as kl


@unittest.skipIf(np is None, 'numpy is not installed')
class KernelLikelihoodTest(unittest.TestCase):
    def test_transitions_normalize_and_compose(self):
        u, dx = np.linspace(-3, 2, 2001, retstep=True)
        for model in kl.MODELS:
            half = kl.transition(model, u, u, 0.4, 0.1, 0.5)*dx
            row = kl.transition(model, [-0.6], u, 0.4, 0.1, 0.5)*dx
            self.assertAlmostEqual(row.sum(), 1, places=8)
            if model != 'logistic':  # exact kernels satisfy Chapman-Kolmogorov
                full = kl.transition(model, [-0.6], u, 0.4, 0.1, 1.0)*dx
                np.testing.assert_allclose(row @ half, full, atol=1e-10)

    def test_small_diffusion_logistic_follows_the_ode(self):
        u, dx = np.linspace(-1.5, 0.2, 8001, retstep=True)
        row = kl.transition('logistic', [math.log(0.3)], u, 0.5, 0.004, 1.0)*dx
        self.assertAlmostEqual(float(row[0] @ np.exp(u)), 1/(1+(0.7/0.3)*math.exp(-0.5)), places=4)

    def test_splitting_is_second_order_and_grid_is_resolved(self):
        _, obs = kl.load()
        at = lambda resolution, log2: kl.log_likelihood(
            'logistic', obs, 0.54, 0.035, 48.3, 1.0, resolution, log2)
        coarse, middle, fine = at(2, 1), at(2, 2), at(2, 3)
        self.assertAlmostEqual((coarse-middle)/(middle-fine), 4, delta=0.5)
        self.assertAlmostEqual(at(3, 2), middle, places=5)


if __name__ == '__main__':
    unittest.main()
