#!/usr/bin/env python3
"""Plot the analysis CSV as a shared-axis, publication-oriented SVG."""
import argparse
import csv
import math
from pathlib import Path

MODELS = (("Gompertz", "gompertz", "#0072B2", "circle", ""),
          ("Logistic", "logistic", "#D55E00", "square", "6 3"),
          ("von Bertalanffy", "von_bertalanffy", "#009E73", "triangle", "2 3"))
FIELDS = ("time_hours", "trial_1", "trial_2", "trial_3", "observed_mean",
          "predicted_mean", "lower_95", "upper_95", "rate_per_hour", "diffusion_per_sqrt_hour")


def read_results(path):
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream)
        if not reader.fieldnames or not set(FIELDS + ("model",)).issubset(reader.fieldnames):
            raise ValueError("Analysis CSV is missing required columns")
        grouped = {key: [] for _, key, _, _, _ in MODELS}
        for row in reader:
            key = row["model"]
            if key not in grouped:
                raise ValueError(f"Unknown model: {key}")
            values = {name: float(row[name]) for name in FIELDS}
            if not all(math.isfinite(v) for v in values.values()):
                raise ValueError("Analysis CSV contains non-finite values")
            if values["lower_95"] > values["upper_95"]:
                raise ValueError("Inverted prediction interval")
            grouped[key].append(values)
    reference = grouped["gompertz"]
    if len(reference) < 2:
        raise ValueError("At least two observations per model are required")
    for key, rows in grouped.items():
        if len(rows) != len(reference):
            raise ValueError(f"Incorrect number of rows for {key}")
        for i, row in enumerate(rows):
            if i and row["time_hours"] <= rows[i-1]["time_hours"]:
                raise ValueError("Times must be strictly increasing")
            if any(row[n] != reference[i][n] for n in FIELDS[:5]):
                raise ValueError("Model rows must share times and observations")
    return grouped


def marker(shape, x, y, color):
    if shape == "circle":
        return f'<circle cx="{x:.2f}" cy="{y:.2f}" r="3.1" fill="white" stroke="{color}" stroke-width="1.4"/>'
    if shape == "square":
        return f'<rect x="{x-3.1:.2f}" y="{y-3.1:.2f}" width="6.2" height="6.2" fill="white" stroke="{color}" stroke-width="1.4"/>'
    return f'<path d="M {x:.2f} {y-3.8:.2f} l 3.7 6.5 h -7.4 Z" fill="white" stroke="{color}" stroke-width="1.4"/>'


def render(grouped):
    width, height = 720, 480
    left, right, top, bottom = 72, 695, 42, 365
    reference = grouped["gompertz"]
    times = [r["time_hours"] for r in reference]
    values = [r[n] for rows in grouped.values() for r in rows for n in ("lower_95", "upper_95")]
    values += [r[n] for r in reference for n in ("trial_1", "trial_2", "trial_3")]
    step = 10 if max(values)-min(values) < 100 else 20
    ymin = math.floor(min(0, min(values))/step)*step
    ymax = math.ceil(max(values)/step)*step
    if ymin == ymax:
        ymax += step
    def x(t): return left + (right-left)*(t-times[0])/(times[-1]-times[0])
    def y(v): return bottom - (bottom-top)*(v-ymin)/(ymax-ymin)
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}pt" height="{height}pt" viewBox="0 0 {width} {height}">',
           '<rect width="100%" height="100%" fill="white"/>',
           '<g font-family="DejaVu Serif,serif" fill="#111" font-size="11">',
           '<text x="360" y="20" text-anchor="middle" font-size="12">Water kefir growth: observed and simulated trajectories</text>']
    for tick in range(int(ymin), int(ymax)+1, step):
        yy = y(tick)
        out.append(f'<path d="M {left} {yy:.2f} H {right}" stroke="#e6e6e6" stroke-width="0.5"/>')
        out.append(f'<text x="{left-8}" y="{yy+4:.2f}" text-anchor="end">{tick}</text>')
    for name, key, color, shape, dash in MODELS:
        rows = grouped[key]
        points = [(x(r["time_hours"]), y(r["upper_95"])) for r in rows]
        points += [(x(r["time_hours"]), y(r["lower_95"])) for r in reversed(rows)]
        out.append(f'<polygon points="{" ".join(f"{a:.2f},{b:.2f}" for a,b in points)}" fill="{color}" fill-opacity="0.10"/>')
    for name, key, color, shape, dash in MODELS:
        rows = grouped[key]
        points = " ".join(f'{x(r["time_hours"]):.2f},{y(r["predicted_mean"]):.2f}' for r in rows)
        out.append(f'<polyline points="{points}" fill="none" stroke="{color}" stroke-width="1.8" stroke-dasharray="{dash}"/>')
        for r in rows:
            out.append(marker(shape, x(r["time_hours"]), y(r["predicted_mean"]), color))
    points = " ".join(f'{x(r["time_hours"]):.2f},{y(r["observed_mean"]):.2f}' for r in reference)
    out.append(f'<polyline points="{points}" fill="none" stroke="#222" stroke-width="1" stroke-dasharray="1 3"/>')
    for row in reference:
        xx = x(row["time_hours"])
        for field in ("trial_1", "trial_2", "trial_3"):
            out.append(f'<circle cx="{xx:.2f}" cy="{y(row[field]):.2f}" r="2.3" fill="white" stroke="#555" stroke-width="0.7"/>')
        yy = y(row["observed_mean"])
        out.append(f'<path d="M {xx-2.5:.2f} {yy:.2f} h 5 M {xx:.2f} {yy-2.5:.2f} v 5" stroke="#111"/>')
    out.append(f'<rect x="{left}" y="{top}" width="{right-left}" height="{bottom-top}" fill="none" stroke="#111" stroke-width="0.8"/>')
    for j in range(5):
        t = times[0] + (times[-1]-times[0])*j/4
        out.append(f'<text x="{x(t):.2f}" y="{bottom+17}" text-anchor="middle">{t:g}</text>')
    out.extend([f'<text x="{(left+right)/2}" y="{bottom+39}" text-anchor="middle" font-size="12">Time since first observation (h)</text>',
                '<text x="18" y="205" transform="rotate(-90 18 205)" text-anchor="middle" font-size="12">Wet biomass (g/L)</text>'])
    for i, (name, key, color, shape, dash) in enumerate(MODELS):
        lx = 84 + i*205
        out.append(f'<path d="M {lx} 429 h 22" stroke="{color}" stroke-width="1.8" stroke-dasharray="{dash}"/>')
        out.append(marker(shape, lx+11, 429, color))
        out.append(f'<text x="{lx+29}" y="433">{name}</text>')
    out.extend(['<circle cx="107" cy="454" r="2.3" fill="white" stroke="#555"/>',
                '<text x="117" y="458">Individual observations</text>',
                '<path d="M 300 454 h 18 M 309 451 v 6" stroke="#111" stroke-dasharray="1 3"/>',
                '<text x="325" y="458">Empirical mean</text>',
                '<text x="485" y="458">Shading: pointwise 95% intervals</text>', '</g></svg>'])
    return "\n".join(out) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, default=Path('outputs/analysis_results.csv'))
    parser.add_argument('--output', type=Path, default=Path('outputs/fermentation_models.svg'))
    args = parser.parse_args()
    try:
        args.output.write_text(render(read_results(args.input)), encoding='utf-8')
    except (OSError, ValueError, TypeError, KeyError) as exc:
        parser.exit(1, f'Cannot create plot: {exc}\n')
    print(f'Wrote {args.output}')


if __name__ == '__main__':
    main()
