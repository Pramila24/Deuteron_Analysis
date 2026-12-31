#!/usr/bin/env python3
"""Plot relative normalization uncertainties from merged nominal Em=50 inputs.

Fractions are used internally; plots and summary CSV columns use percent.
No cross-section or average-kinematics files are modified. Absolute uncertainty
for a matching cross-section selection is abs(sigma) * relative_total.
See README.md for the uncertainty prescriptions and input limitations.
"""
import argparse
import csv
import json
import re
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
SETTINGS = (120, 580, 800, 900)
LABELS = {
    'htrk': 'HMS tracking', 'etrk': 'SHMS tracking',
    'tgtBoil': 'Target boiling', 'pT': 'Proton transmission',
    'tLT': 'Live time', 'Qtot': 'BCM1 charge',
}
# Preserve the existing script's numerical assumptions; these are configurable.
BOILING_SLOPE = -4.85e-4
BOILING_SLOPE_ERR = 2.95e-5


def load_report(path):
    with Path(path).open() as stream:
        rows = list(csv.DictReader(stream))
    keys = ('run', 'hTrkEff', 'hTrkEff_err', 'eTrkEff', 'eTrkEff_err',
            'avg_current', 'avg_current_err', 'charge', 'tgtBoil_factor',
            'tLT', 'tLT_err', 'ptrig1_rate')
    data = {key: np.asarray([float(row[key]) for row in rows]) for key in keys}
    if not len(data['run']) or len(set(data['run'])) != len(data['run']):
        raise ValueError(f'{path}: empty or duplicate run list')
    for key, values in data.items():
        if len(values) != len(data['run']) or not np.all(np.isfinite(values)):
            raise ValueError(f'{path}: invalid {key}')
        if np.any(values < 0):
            raise ValueError(f'{path}: negative {key}')
    if np.any(data['run'] != np.floor(data['run'])):
        raise ValueError(f'{path}: noninteger run number')
    for key in ('hTrkEff', 'eTrkEff', 'tLT', 'tgtBoil_factor'):
        if np.any((data[key] <= 0) | (data[key] > 1)):
            raise ValueError(f'{path}: {key} must be a fraction in (0, 1]')
    if np.any(data['charge'] <= 0) or np.any(data['avg_current'] <= 0):
        raise ValueError(f'{path}: charge and current must be positive')
    return data


def tracking_relative(eff, error, runs, method='mean', zero_policy='error'):
    """Return relative correction error and explicitly excluded run numbers."""
    valid = error > 0
    excluded = runs[~valid].astype(int).tolist()
    if excluded and zero_policy == 'error':
        raise ValueError(f'Zero tracking uncertainties for runs {excluded}. '
                         'Resolve inputs or explicitly use --zero-error-policy exclude '
                         'for provisional results.')
    if not np.any(valid):
        raise ValueError('No positive tracking uncertainties remain')
    eff, error = eff[valid], error[valid]
    if method == 'mean':
        relative = np.mean(error / eff)
    else:
        # Inverse-variance average of correction f=1/eff, assuming independent errors.
        f = 1 / eff
        df = error / eff**2
        weights = 1 / df**2
        relative = np.sqrt(1 / weights.sum()) / np.average(f, weights=weights)
    return float(relative), excluded


def calculate(data, args):
    components, excluded = {}, {}
    for name, key in (('htrk', 'hTrkEff'), ('etrk', 'eTrkEff')):
        components[name], excluded[name] = tracking_relative(
            data[key], data[key + '_err'], data['run'],
            args.tracking_average, args.zero_error_policy)
    current = data['avg_current']
    survival = 1 + BOILING_SLOPE * current
    if np.any(survival <= 0) or not np.allclose(
            survival, data['tgtBoil_factor'], rtol=1e-7, atol=1e-10):
        raise ValueError('Input target boiling factors do not match 1 + slope * BCM1 current')
    # f=1/survival: df/dm=-I/survival^2, df/dI=-m/survival^2.
    # df/f = sqrt((I*dm)^2 + (m*dI)^2)/survival.
    boil_relative = np.hypot(current * BOILING_SLOPE_ERR,
                             BOILING_SLOPE * data['avg_current_err']) / survival
    # Preserve the original summary's mean; do not shrink a shared slope error by sqrt(N).
    components['tgtBoil'] = float(np.mean(boil_relative))
    components['pT'] = args.proton_transmission_error / args.proton_transmission
    if args.livetime_method == 'rate':
        # Original summary prescription: rate in kHz times a 100 ns window.
        lt_relative = data['ptrig1_rate'] * 1000 * 100e-9
    elif args.livetime_method == 'report':
        lt_relative = data['tLT_err'] / data['tLT']
    else:
        lt_relative = np.full(len(current), 0.05)
    components['tLT'] = float(np.mean(lt_relative))
    components['Qtot'] = args.charge_relative_error
    total = float(np.linalg.norm(list(components.values())))
    return components, total, excluded



def load_plot_bins(pm, bin_dir, angles):
    """Read only angle/momentum bin centers, not cross sections or acceptance."""
    suffix = '' if pm == 120 else '_set4'
    path = bin_dir / f'pm{pm}_fsi_norad_JRA_avgkin{suffix}.txt'
    with path.open() as stream:
        header = next((line for line in stream if line.startswith('#!')), None)
    if header is None:
        raise ValueError(f'{path}: missing LT column header')
    columns = {name: int(index) for name, index in
               re.findall(r'(\w+)\[[^,]+,(\d+)\]', header)}
    values = np.loadtxt(path, comments='#', ndmin=2,
                        usecols=(columns['xb'], columns['yb']))
    bins = {}
    for angle in angles:
        momenta = values[np.isclose(values[:, 0], angle, rtol=0, atol=1e-6), 1]
        momenta = np.unique(momenta[np.isfinite(momenta) & (momenta >= 0)])
        if not len(momenta):
            print(f'Skipping pm{pm}, theta_nq={angle:g} degrees: no momentum bins available.')
            continue
        bins[angle] = momenta
    return path.resolve(), bins


def plot_relative_vs_pm(pm, components, total, excluded, bins, output_dir):
    """style y=0 +/- relative error at each momentum bin center."""
    series = [('Total syst', total, 'black'),
              ('Target boiling syst', components['tgtBoil'], 'red'),
              ('Proton absorption syst', components['pT'], 'blue'),
              ('SHMS tracking eff. syst', components['etrk'], 'purple'),
              ('HMS tracking eff. syst', components['htrk'], 'limegreen'),
              ('Live time syst', components['tLT'], 'magenta'),
              ('BCM1 charge syst', components['Qtot'], 'orange')]
    paths = []
    for angle, momenta in bins.items():
        fig, ax = plt.subplots(figsize=(8, 6), constrained_layout=True)
        for label, relative, color in series:
            ax.errorbar(momenta, np.zeros_like(momenta),
                        yerr=np.full_like(momenta, 100 * relative),
                        fmt='o', markersize=6, capsize=4, elinewidth=2.0, capthick=2.2,
                        color=color, label=label)
        ax.axhline(0, color='gray', linewidth=0.6, zorder=0)
        ax.set_xlabel(r'$P_m$ [GeV/c]')
        ax.set_ylabel('Relative error [%]')
        title = f'pm{pm}, nominal Em=50 — ' + r'$\theta_{nq}$' + f' = {angle:g}°'
        if any(excluded.values()):
            title += '\n zero-error tracking runs excluded'
        ax.set_title(title, fontsize=12)
        ax.set_ylim(-125 * total, 125 * total)
        ax.margins(x=0.06)
        ax.grid(axis='y', alpha=0.2)
        ax.legend(fontsize='small', loc='upper left', bbox_to_anchor=(1.01, 1))
        # fig.supxlabel('Reference bin coordinates only',
        #               fontsize=8)
        angle_tag = f'{angle:g}'.replace('.', 'p')
        stem = f'pm{pm}_rel_err_syst_thnq_{angle_tag}'
        for extension in ('png', 'pdf'):
            path = output_dir / f'{stem}.{extension}'
            fig.savefig(path, dpi=180)
            paths.append(str(path))
        plt.close(fig)
    return paths


def save_results(results, args, plot_bins=None):
    out = args.output_dir.resolve()
    out.mkdir(parents=True, exist_ok=True)
    metadata = {
        'input_dir': str(args.input_dir.resolve()),
        'tracking_average': args.tracking_average,
        'zero_error_policy': args.zero_error_policy,
        'livetime_method': args.livetime_method,
        'proton_transmission': args.proton_transmission,
        'proton_transmission_absolute_error': args.proton_transmission_error,
        'charge_relative_error': args.charge_relative_error,
        'boiling_slope': BOILING_SLOPE, 'boiling_slope_error': BOILING_SLOPE_ERR,
        'notes': ['BCM1 current reconstructed from rounded CSV values.',
                  'HMS tracking imported from legacy master; applicability requires confirmation.',
                  'Components combined in quadrature; inter-component correlations not modeled.',
                  'No cross sections used; kinematics tables supply reference plot coordinates only.'],
        'plot_style': args.plot_style,
        'theta_nq_degrees': args.theta_nq,
        'settings': {},
    }
    summary = []
    for pm, data, components, total, excluded in results:
        provisional = any(excluded.values())
        status = 'provisional: zero-error runs excluded from tracking' if provisional else 'no zero-error exclusions'
        metadata['settings'][str(pm)] = {
            'runs': data['run'].astype(int).tolist(), 'excluded_tracking_runs': excluded,
            'relative_components': components, 'relative_total': total, 'status': status,
        }
        row = {'pm_setting': pm, 'run_count': len(data['run']), 'status': status}
        row.update({key + '_percent': value * 100 for key, value in components.items()})
        row['total_percent'] = total * 100
        summary.append(row)
        if args.plot_style in ('bar', 'both'):
            labels = list(LABELS.values()) + ['Total']
            values = [100 * components[key] for key in LABELS] + [100 * total]
            fig, ax = plt.subplots(figsize=(10, 5), constrained_layout=True)
            bars = ax.bar(labels, values, color=['limegreen', 'purple', 'red', 'blue', 'magenta', 'orange', 'black'])
            ax.bar_label(bars, fmt='%.3f', padding=3)
            ax.set_ylim(0, max(values) * 1.22)
            ax.set_ylabel('Relative uncertainty [%]')
            ax.set_title(f'Normalization uncertainties: pm{pm}, nominal Em=50\n'
                         + ('PROVISIONAL — zero-error tracking runs excluded' if provisional
                            else f'{len(data["run"])} runs'))
            ax.tick_params(axis='x', labelrotation=20)
            ax.grid(axis='y', alpha=0.25)
            ax.set_axisbelow(True)
            for extension in ('png', 'pdf'):
                fig.savefig(out / f'pm{pm}_norm_systematics.{extension}', dpi=180)
            plt.close(fig)
        if args.plot_style in ('gema', 'both'):
            source, bins = plot_bins[pm]
            paths = plot_relative_vs_pm(pm, components, total, excluded, bins, out)
            metadata['settings'][str(pm)]['plot_bins'] = {
                'source': str(source), 'usage': 'reference coordinates only; not a data-validity mask',
                'momenta_GeV': {str(angle): momenta.tolist() for angle, momenta in bins.items()},
                'skipped_angles_degrees': [angle for angle in args.theta_nq if angle not in bins],
                'plots': paths,
            }
        print(f'pm{pm}: total = {total * 100:.4f}% ({status})')
        if provisional:
            print(f'  Tracking exclusions: {excluded}')
    with (out / 'normalization_summary.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(summary[0]))
        writer.writeheader()
        writer.writerows(summary)
    (out / 'normalization_metadata.json').write_text(json.dumps(metadata, indent=2) + '\n')
    print(f'Saved plots, summary and calculation metadata to {out}')


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--settings', nargs='+', type=int, choices=SETTINGS, default=list(SETTINGS))
    parser.add_argument('--input-dir', type=Path, default=HERE / 'inputs_nominal_Em_50')
    parser.add_argument('--output-dir', type=Path, default=HERE)
    parser.add_argument('--plot-style', choices=('bar', 'gema', 'both'), default='both')
    parser.add_argument('--theta-nq', nargs='+', type=float, default=[35.],
                        help='Angle bin centers in degrees for Gema-style plots.')
    parser.add_argument('--bin-dir', type=Path,
                        default=HERE.parent / 'bc_diagnostics/avg_kinematics/avg_kinematics_output',
                        help='Reference bin coordinates only; no cross-section values used.')
    parser.add_argument('--zero-error-policy', choices=('error', 'exclude'), default='error',
                        help='Default: stop. Exclude makes explicitly provisional tracking estimates.')
    parser.add_argument('--tracking-average', choices=('mean', 'weighted'), default='mean',
                        help='Mean preserves old printed summary; weighted assumes independent correction errors.')
    parser.add_argument('--livetime-method', choices=('rate', 'report', 'fixed'), default='rate',
                        help='rate: original 100 ns estimate; report: EDTM error/fraction; fixed: 5%%.')
    parser.add_argument('--proton-transmission', type=float, default=0.952)
    parser.add_argument('--proton-transmission-error', type=float, default=1.25 / 100,
                        help='Absolute fraction error; legacy default is 0.000125, not 0.0125.')
    parser.add_argument('--charge-relative-error', type=float, default=0.02)
    args = parser.parse_args(argv)
    if not all(np.isfinite(a) and 0 <= a <= 180 for a in args.theta_nq):
        parser.error('Angles must be finite and between 0 and 180 degrees')
    values = (args.proton_transmission, args.proton_transmission_error, args.charge_relative_error)
    if not all(np.isfinite(value) for value in values) or not 0 < args.proton_transmission <= 1:
        parser.error('Transmission must be in (0,1] and all uncertainty parameters finite')
    if args.proton_transmission_error < 0 or args.charge_relative_error < 0:
        parser.error('Uncertainties cannot be negative')
    return args


def main(argv=None):
    args = parse_args(argv)
    results = []
    # Validate and calculate every selected setting before writing any outputs.
    for pm in dict.fromkeys(args.settings):
        data = load_report(args.input_dir / f'pm{pm}_norm_inputs.csv')
        components, total, excluded = calculate(data, args)
        results.append((pm, data, components, total, excluded))
    plot_bins = {}
    if args.plot_style in ('gema', 'both'):
        for pm, *_ in results:
            plot_bins[pm] = load_plot_bins(pm, args.bin_dir, args.theta_nq)
    save_results(results, args, plot_bins)


if __name__ == '__main__':
    try:
        main()
    except (ValueError, FileNotFoundError, KeyError) as error:
        raise SystemExit(f'Error: {error}') from error
