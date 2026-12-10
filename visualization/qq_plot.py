#!/usr/bin/env python3
"""Normal Q–Q plots of model-implied standardized transition innovations."""
import argparse
import csv
import math
from pathlib import Path
from statistics import NormalDist

from plot_results import MODELS, read_results


def innovations(grouped):
    """Use averaged fitted parameters and the same boundary exclusion as fitting."""
    scale = max(row[f'trial_{j}'] for row in grouped['gompertz'] for j in range(1, 4))
    records = []
    for _, model, _, _, _ in MODELS:
        rows = grouped[model]
        rate, sigma = rows[0]['rate_per_hour'], rows[0]['diffusion_per_sqrt_hour']
        if sigma <= 0 or not all(r['rate_per_hour'] == rate and r['diffusion_per_sqrt_hour'] == sigma for r in rows):
            raise ValueError(f'Invalid or inconsistent fitted parameters for {model}')
        for trial in range(1, 4):
            field = f'trial_{trial}'
            for previous, current in zip(rows, rows[1:]):
                x, z = previous[field] / scale, current[field] / scale
                dt = current['time_hours'] - previous['time_hours']
                if x <= 0 or z <= 0 or dt <= 0:
                    raise ValueError('Innovations require positive observations and time intervals')
                if model == 'von_bertalanffy':
                    # The normalized maximum is a boundary, excluded from fitting.
                    if x >= 1.0 or z >= 1.0:
                        continue
                    value = -(math.log((1-z)/(1-x)) + (rate+0.5*sigma**2)*dt)/(sigma*math.sqrt(dt))
                elif model == 'logistic':
                    value = (math.log(z/x) - (rate*(1-x)-0.5*sigma**2)*dt)/(sigma*math.sqrt(dt))
                else:
                    if rate <= 0:
                        raise ValueError('Gompertz rate must be positive')
                    phi = math.exp(-rate*dt)
                    variance = sigma**2 * (-math.expm1(-2*rate*dt))/(2*rate)
                    value = (math.log(z)-phi*math.log(x)+sigma**2*(-math.expm1(-rate*dt))/(2*rate))/math.sqrt(variance)
                if not math.isfinite(value):
                    raise ValueError('Non-finite standardized innovation')
                records.append({'model': model, 'trial': trial, 'start_time_hours': previous['time_hours'],
                                'end_time_hours': current['time_hours'], 'innovation': value})
    return records


def write_innovations(path, records):
    with path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=('model', 'trial', 'start_time_hours', 'end_time_hours', 'innovation'))
        writer.writeheader()
        writer.writerows(records)


def render(records):
    normal = NormalDist()
    groups = {key: sorted(r['innovation'] for r in records if r['model'] == key) for _, key, _, _, _ in MODELS}
    if any(len(v) < 2 for v in groups.values()):
        raise ValueError('At least two innovations per model are required')
    quantiles = {key: [normal.inv_cdf((i + 0.5)/len(vals)) for i in range(len(vals))] for key, vals in groups.items()}
    bounds = [v for vals in groups.values() for v in vals] + [v for vals in quantiles.values() for v in vals]
    low, high = math.floor(min(-3, min(bounds))), math.ceil(max(3, max(bounds)))
    width, height, top, bottom = 720, 290, 55, 218
    panel_width, gap, left = 190, 35, 65
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}pt" height="{height}pt" viewBox="0 0 {width} {height}">',
           '<rect width="100%" height="100%" fill="white"/>',
           '<g font-family="DejaVu Serif,serif" fill="#111" font-size="10">',
           '<text x="360" y="19" text-anchor="middle" font-size="12">Normal Q–Q plots of standardized innovations</text>',
           '<text x="16" y="136" transform="rotate(-90 16 136)" text-anchor="middle" font-size="11">Empirical innovation quantile</text>']
    for panel, (name, key, color, _, _) in enumerate(MODELS):
        l = left + panel*(panel_width+gap)
        def x(v): return l+(v-low)/(high-low)*panel_width
        def y(v): return bottom-(v-low)/(high-low)*(bottom-top)
        out.append(f'<text x="{l+panel_width/2}" y="43" text-anchor="middle" font-weight="bold">{name} (n={len(groups[key])})</text>')
        out.append(f'<path d="M {x(low):.2f} {y(low):.2f} L {x(high):.2f} {y(high):.2f}" stroke="#b33" stroke-width="1" stroke-dasharray="5 3"/>')
        for theoretical, observed in zip(quantiles[key], groups[key]):
            out.append(f'<circle cx="{x(theoretical):.2f}" cy="{y(observed):.2f}" r="2.3" fill="white" stroke="{color}" stroke-width="1"/>')
        out.append(f'<rect x="{l}" y="{top}" width="{panel_width}" height="{bottom-top}" fill="none" stroke="#111" stroke-width="0.7"/>')
        for tick in range(low, high+1):
            if tick % 2: continue
            out.append(f'<text x="{x(tick):.2f}" y="{bottom+15}" text-anchor="middle">{tick}</text>')
            if panel == 0:
                out.append(f'<text x="{l-7}" y="{y(tick)+3:.2f}" text-anchor="end">{tick}</text>')
    out += ['<text x="360" y="259" text-anchor="middle" font-size="11">Standard normal quantile</text>',
            '<text x="360" y="278" text-anchor="middle" font-size="9">Dashed line: standard normal reference (y = x)</text>', '</g></svg>']
    return '\n'.join(out) + '\n'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, default=Path('outputs/analysis_results.csv'))
    parser.add_argument('--output', type=Path, default=Path('outputs/qq_innovations.svg'))
    parser.add_argument('--csv', type=Path, default=Path('outputs/innovations.csv'))
    args = parser.parse_args()
    try:
        records = innovations(read_results(args.input))
        svg = render(records)
        write_innovations(args.csv, records)
        args.output.write_text(svg, encoding='utf-8')
    except (OSError, ValueError, TypeError, KeyError) as exc:
        parser.exit(1, f'Cannot create Q–Q plot: {exc}\n')
    print(f'Wrote {args.csv} and {args.output}')


if __name__ == '__main__':
    main()
