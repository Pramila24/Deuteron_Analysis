#!/usr/bin/env python3
"""Merge nominal Em=50 study inputs with run-matched legacy HMS tracking."""
import csv
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
WORKSPACE = HERE.parents[3]
STUDY = WORKSPACE / 'bc_corr_new_cuts/analysis_modular/outputs/multi_cut_study/nominal_Em_50/cuts_study_Q2_3-4/Em_n_cointime_asitis/cross_sections'
MASTER = WORKSPACE / 'Cross_section_Deuteron/cross_sections/analysis_statistics_master.txt'
OUTPUT = HERE / 'inputs_nominal_Em_50'
FIELDS = ['run', 'hTrkEff', 'hTrkEff_err', 'eTrkEff', 'eTrkEff_err',
          'avg_current', 'avg_current_err', 'charge', 'charge_err',
          'tgtBoil_factor', 'tgtBoil_factor_err', 'tLT', 'tLT_err', 'ptrig1_rate']


def read_rows(path, delimiter=',', run_key='Run Number'):
    with path.open() as stream:
        rows = list(csv.DictReader(stream, delimiter=delimiter))
    result = {}
    for row in rows:
        run = int(row[run_key])
        if run in result:
            raise ValueError(f'Duplicate run {run}: {path}')
        result[run] = row
    return result


def number(row, key):
    value = float(row[key])
    if not math.isfinite(value):
        raise ValueError(f'Nonfinite {key}: {row}')
    return value


def main():
    master = read_rows(MASTER, '\t', 'RunNumber')
    tables = []
    for setting in (120, 580, 800, 900):
        source = STUDY / f'pm{setting}_Q2_3-4/analysis_statistics_masters_all.csv'
        data = read_rows(source)
        merged = []
        for run, row in data.items():
            old = master[run]  # Fail rather than silently drop unmatched runs.
            if row['Analysis Type'] != 'data' or old['AnalysisType'] != 'data':
                raise ValueError(f'Non-data row for {run}')
            q1 = number(row, 'BCM1 Charge (mC)')
            q4 = number(row, 'BCM4A Charge (mC)')
            i4 = number(row, 'BCM4A Current (uA)')
            if min(q1, q4, i4) <= 0:
                raise ValueError(f'Nonpositive charge/current for {run}')
            current = i4 * q1 / q4
            slope, slope_err = -4.85e-4, 2.95e-5
            current_err = 0.02 * current
            factor = 1 + slope * current
            result = dict(zip(FIELDS, [
                run, number(old, 'HMS_Eff'), number(old, 'HMS_Eff_Err'),
                number(row, 'SHMS Efficiency'), number(row, 'SHMS Eff Error'),
                current, current_err, q1, 0.02 * q1,
                factor, math.hypot(current * slope_err, slope * current_err),
                number(row, 'Live Time (s)'), number(row, 'Live Time Error (s)'),
                number(row, 'SHMS TRIG1 Rate (kHz)')]))
            for key in ('hTrkEff', 'eTrkEff', 'tLT', 'tgtBoil_factor'):
                if not 0 < result[key] <= 1:
                    raise ValueError(f'Invalid {key} for {run}')
            for key in ('hTrkEff_err', 'eTrkEff_err', 'tLT_err'):
                if result[key] < 0:
                    raise ValueError(f'Negative {key} for {run}')
            result['quality_flags'] = ';'.join(
                f'zero_{key}' for key in ('hTrkEff_err', 'eTrkEff_err') if result[key] == 0)
            merged.append(result)
        tables.append((setting, merged))
    OUTPUT.mkdir(exist_ok=True)
    for setting, rows in tables:
        stem = OUTPUT / f'pm{setting}_norm_inputs'
        with stem.with_suffix('.csv').open('w', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=FIELDS + ['quality_flags'])
            writer.writeheader()
            writer.writerows(rows)
        with stem.with_suffix('.dat').open('w') as stream:
            stream.write('# Run-matched normalization inputs; see README.md for provenance and limitations.\n')
            stream.write('# avg_current: BCM1 uA (derived); charge: BCM1 mC; ptrig1_rate: kHz.\n')
            stream.write('#! ' + '/ '.join(f'{key}[{"i" if key == "run" else "f"},{i}]' for i, key in enumerate(FIELDS)) + '/\n')
            for row in rows:
                stream.write(' '.join(str(row[key]) for key in FIELDS) + '\n')
        flagged = [r['run'] for r in rows if r['quality_flags']]
        print(f'pm{setting}: {len(rows)} runs; zero-uncertainty runs: {flagged}')


if __name__ == '__main__':
    main()
