#!/usr/bin/env python3
"""Independent check of compare_models: the same likelihood by transition-kernel quadrature.

The latent state is u = log(M/K) (Gompertz, logistic) or u = log(1 - M/K) (von Bertalanffy).
Densities live on a uniform grid and are propagated with a transition-density matrix:
exact Gaussian transitions for Gompertz and von Bertalanffy, and for logistic a Strang
splitting (exact noise-free flow for half a substep, Gaussian noise, half flow).
Unlike the Chang-Cooper/backward-Euler filter this adds no numerical diffusion.
Needs numpy. Time is in observation intervals inside the likelihood.
"""
import argparse
import csv
import math
from pathlib import Path

import numpy as np

MODELS = ('gompertz', 'logistic', 'von_bertalanffy')
DATA = Path(__file__).resolve().parents[1] / 'data/raw/waterKefirTrialsReferece.csv'
LOWER = np.log([1e-4, 3e-3])          # rate, diffusion: same search bounds as compare_models
UPPER = np.log([3.0, 0.5])
STARTS = ([0.25, 0.045, 49.0], [0.7, 0.1, 55.0], [0.15, 0.02, 68.0])


def load():
    with open(DATA) as handle:
        rows = np.array([[float(v) for v in row] for row in list(csv.reader(handle))[1:]])
    return rows[1, 0] - rows[0, 0], rows[:, 1:].T


def transition(model, start, end, rate, sigma, h):
    """Density at `end` (columns) after time h from `start` (rows)."""
    start = np.asarray(start)[:, None]
    jacobian = 1.0
    if model == 'gompertz':
        decay = math.exp(-rate*h)
        mean = decay*start - sigma**2*(1-decay)/(2*rate)
        variance = sigma**2*(1-decay**2)/(2*rate)
        target = end
    elif model == 'von_bertalanffy':
        mean = start - (rate + sigma**2/2)*h
        variance, target = sigma**2*h, end
    else:
        # du = (a - r e^u) dt has e^-u(t) = e^{-at} e^-u(0) + r (1-e^{-at})/a.
        a = rate - sigma**2/2
        decay = math.exp(-a*h/2)
        shift = rate*(1-decay)/a if abs(a) > 1e-12 else rate*h/2
        mean = -np.log(decay*np.exp(-start) + shift)
        inverse = (np.exp(-end) - shift)/decay
        valid = inverse > 0
        safe = np.where(valid, inverse, 1.0)
        target = -np.log(safe)
        jacobian = np.where(valid, np.exp(-end)/(decay*safe), 0.0)
        variance = sigma**2*h
    return jacobian*np.exp(-(target-mean)**2/(2*variance))/math.sqrt(2*math.pi*variance)


def log_likelihood(model, obs, rate, sigma, capacity, sd, resolution=2.0, log2_substeps=3,
                   predicted=None):
    """resolution = grid points per standard deviation of the narrowest transition or measurement density."""
    first = obs[:, 0]/capacity
    if model == 'von_bertalanffy':
        if first.max() >= 1:
            return -math.inf
        u0 = np.log1p(-first)
        spread = 8*sigma*math.sqrt(obs.shape[1]-1)
        low = max(u0.min() - (rate+sigma**2/2)*(obs.shape[1]-1) - spread, -20.0)
        high = u0.max() + spread
    else:
        u0 = np.log(first)
        # Generous margins: several stationary standard deviations either side.
        spread = 8*sigma/math.sqrt(2*rate) if rate > sigma**2 else 8*sigma*math.sqrt(14)
        low, high = u0.min() - spread, max(u0.max(), 0.0) + spread
    substeps = 2**log2_substeps if model == 'logistic' else 1
    h = 1.0/substeps
    width = sigma*math.sqrt(h)
    if model == 'gompertz':
        width *= math.sqrt((1-math.exp(-2*rate))/(2*rate))
    # The grid must also resolve the measurement density; |dM/du| is at most about K or max(obs).
    width = min(width, sd/max(capacity, obs.max()))
    n = math.ceil((high-low)*resolution/width) + 1
    if n > 8000:
        raise ValueError(f'grid of {n} points is too large')
    u, dx = np.linspace(low, high, n, retstep=True)
    step = transition(model, u, u, rate, sigma, h)*dx
    first_step = transition(model, u0, u, rate, sigma, h)*dx
    for _ in range(substeps-1):
        first_step = first_step @ step
    full = step
    if model == 'logistic':
        for _ in range(log2_substeps):
            full = full @ full
    biomass = capacity*(1-np.exp(u)) if model == 'von_bertalanffy' else capacity*np.exp(u)
    total = 0.0
    mass = first_step
    for i in range(1, obs.shape[1]):
        if i > 1:
            mass = mass @ full
        if predicted is not None:
            predicted[:, i-1] = mass @ biomass/mass.sum(axis=1)
        weight = np.exp(-0.5*((obs[:, i:i+1]-biomass)/sd)**2)/(sd*math.sqrt(2*math.pi))
        mass = mass*weight
        norm = mass.sum(axis=1)
        if not np.all(norm > 0):
            return -math.inf
        total += np.log(norm).sum()
        mass = mass/norm[:, None]
    return float(total)


def nelder_mead(cost, start, size=0.12, tolerance=1e-4, limit=400):
    points = [np.array(start)] + [np.array(start) + size*np.eye(3)[i] for i in range(3)]
    values = [cost(p) for p in points]
    for _ in range(limit):
        order = np.argsort(values)
        points, values = [points[i] for i in order], [values[i] for i in order]
        if max(np.abs(p-points[0]).max() for p in points) < tolerance:
            return points[0], values[0], True
        center = sum(points[:3])/3
        trial = 2*center - points[3]
        value = cost(trial)
        if value < values[0]:
            far = 3*center - 2*points[3]
            far_value = cost(far)
            if far_value < value:
                trial, value = far, far_value
        elif value >= values[2]:
            near = (center + (trial if value < values[3] else points[3]))/2
            near_value = cost(near)
            if near_value >= min(value, values[3]):
                points = [points[0]] + [(p+points[0])/2 for p in points[1:]]
                values = [values[0]] + [cost(p) for p in points[1:]]
                continue
            trial, value = near, near_value
        points[3], values[3] = trial, value
    return points[0], values[0], False


def fit(model, obs, sd, starts=STARTS, **grid):
    low = np.append(LOWER, math.log(obs[:, 0].max() + 1e-3))
    high = np.append(UPPER, math.log(250.0))

    def cost(p):
        # Outside the bounds, evaluate at the bound with a penalty.
        q = np.clip(p, low, high)
        return -log_likelihood(model, obs, *np.exp(q), sd, **grid) + 100*np.abs(p-q).sum()

    results = [nelder_mead(cost, np.log(s)) for s in starts]
    best = min(results, key=lambda r: r[1])
    q = np.clip(best[0], low, high)
    interior = bool(np.all(q-low > 1e-3) and np.all(high-q > 1e-3))
    status = 'iteration_limit' if not best[2] else 'interior' if interior else 'search_bound'
    return np.exp(q), -best[1], status, [-r[1] for r in results]


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('model', choices=MODELS)
    parser.add_argument('measurement_sd', type=float)
    parser.add_argument('--at', nargs=3, type=float, metavar=('CAPACITY', 'RATE', 'DIFFUSION'),
                        help='evaluate fixed parameters (g/L, per hour, per sqrt hour)')
    parser.add_argument('--start', nargs=3, type=float, metavar=('CAPACITY', 'RATE', 'DIFFUSION'),
                        help='fit from this single start instead of the three compare_models starts')
    parser.add_argument('--log2-substeps', type=int, default=3,
                        help='logistic splitting substeps per interval, as a power of two (default 3)')
    args = parser.parse_args()
    delta, obs = load()
    if args.at:
        capacity, rate, sigma = args.at
        p = (rate*delta, sigma*math.sqrt(delta), capacity)
        for resolution, log2 in ((1.5, 3), (2, 3), (3, 3), (2, 2), (2, 4)):
            value = log_likelihood(args.model, obs, *p, args.measurement_sd, resolution, log2)
            print(f'{args.model},{args.measurement_sd},{resolution},{2**log2},{value:.6f}')
        return
    starts = STARTS
    if args.start:
        starts = ([args.start[1]*delta, args.start[2]*math.sqrt(delta), args.start[0]],)
    p, value, status, all_starts = fit(args.model, obs, args.measurement_sd, starts,
                                       log2_substeps=args.log2_substeps)
    predicted = np.empty((obs.shape[0], obs.shape[1]-1))
    log_likelihood(args.model, obs, *p, args.measurement_sd,
                   log2_substeps=args.log2_substeps, predicted=predicted)
    fine = log_likelihood(args.model, obs, *p, args.measurement_sd, 3,
                          args.log2_substeps+1)
    y = obs[:, 1:]
    r2 = 1 - ((y-predicted)**2).sum()/((y-y.mean())**2).sum()
    print('model,measurement_sd_g_per_l,capacity_g_per_l,rate_per_hour,diffusion_per_sqrt_hour,'
          'conditional_log_likelihood,refined_log_likelihood,approximate_aic,r_squared,fit_status,'
          'start_spread')
    print(f'{args.model},{args.measurement_sd},{p[2]:.5f},{p[0]/delta:.7f},'
          f'{p[1]/math.sqrt(delta):.7f},{value:.5f},{fine:.5f},{6-2*value:.4f},{r2:.6f},{status},'
          f'{max(all_starts)-min(all_starts):.2e}')


if __name__ == '__main__':
    main()
