#!/usr/bin/env python3
"""Create a new analysis run with figures, or render figures for an existing run."""
import argparse
import re
import subprocess
import sys
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run_dir', nargs='?', type=Path, help='existing run directory to render')
    parser.add_argument('--delta', type=float, help='interval in hours for a new analysis run')
    args = parser.parse_args()
    if args.run_dir and args.delta is not None:
        parser.error('--delta applies only to a new analysis run')
    try:
        if args.run_dir is None:
            command = ['./three_real_ferme'] + ([str(args.delta)] if args.delta is not None else [])
            result = subprocess.run(command, check=True, text=True, stdout=subprocess.PIPE)
            print(result.stdout, end='', flush=True)
            match = re.search(r'^Output directory: (outputs/run_[0-9_]+)$', result.stdout, re.MULTILINE)
            if not match:
                raise ValueError('analysis did not report its run directory')
            run_dir = Path(match.group(1))
        else:
            run_dir = args.run_dir
        input_file = run_dir / 'analysis_results.csv'
        if not input_file.is_file():
            raise ValueError(f'missing analysis CSV: {input_file}')
        subprocess.run([sys.executable, 'visualization/plot_results.py', '--input', str(input_file),
                        '--output', str(run_dir / 'fermentation_models.svg')], check=True)
        subprocess.run([sys.executable, 'visualization/qq_plot.py', '--input', str(input_file),
                        '--output', str(run_dir / 'qq_innovations.svg'),
                        '--csv', str(run_dir / 'innovations.csv')], check=True)
        for name in ('fermentation_models', 'qq_innovations'):
            svg = run_dir / f'{name}.svg'
            subprocess.run(['rsvg-convert', '-f', 'pdf', '-o', str(run_dir / f'{name}.pdf'), str(svg)], check=True)
            subprocess.run(['rsvg-convert', '--dpi-x', '300', '--dpi-y', '300', '-f', 'png',
                            '-o', str(run_dir / f'{name}.png'), str(svg)], check=True)
        print(f'Figures and diagnostics saved in {run_dir}')
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        parser.exit(1, f'Run failed: {exc}\n')


if __name__ == '__main__':
    main()
