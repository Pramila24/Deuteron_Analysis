# Normalization systematics

`norm_systematics.py` reads `inputs_nominal_Em_50/pm*_norm_inputs.csv` and
writes per-setting PNG/PDF component plots, `normalization_summary.csv`, and
`normalization_metadata.json` directly in `norm_systematics/` (beside the script). Paths are relative
to the script, so it can run from any working directory. Metadata records exact
runs, exclusions, assumptions and fractional results; summary values are percent.

From this directory:

```bash
# Strict calculation for the two settings with positive tracking errors:
python3 -s norm_systematics.py --settings 120 580

# All settings, explicitly excluding zero-error tracking entries:
python3 -s norm_systematics.py --zero-error-policy exclude
```

Without arguments all four settings are requested, and zero tracking errors
cause an error before any files are written. The exclusion option produces
provisional pm800/pm900 results, labeled in both plots and metadata. Exclusions
apply separately to each tracking component, not to current, charge or live time.
No missing error is interpreted as a perfectly measured efficiency. If all
tracking errors for a component are zero, calculation stops even in exclude mode.

The `-s` flag uses the installed system NumPy/Matplotlib without user-site
packages. On the checked host, the default user NumPy 2.0.2 is incompatible with
system Matplotlib; system NumPy 1.23.5 and Matplotlib 3.4.3 work. No packages were
installed or changed. The plotting script no longer depends on LT.

## Prescriptions

Defaults preserve the previous script's **printed relative summary** convention,
while using those same relative components consistently for the quadrature total:

- Tracking: arithmetic mean of absolute efficiency error / efficiency.
  `--tracking-average weighted` instead uses the inverse-variance average of
  correction f=1/efficiency and its propagated error. This alternative assumes
  independent errors; it is not automatically valid for common systematics.
- Target boiling: mean per-run relative correction uncertainty, using
  survival=1+m*I, m=-4.85e-4 and dm=2.95e-5. For f=1/survival,
  df/dm=-I/survival^2 and df/dI=-m/survival^2. BCM1 current and its assumed 2%
  error come from the merged inputs. Shared slope uncertainty is not reduced
  by an inverse-variance average across runs.
- Live time: mean SHMS TRIG1 rate times 100 ns (kHz converted to Hz), preserving
  the old returned relative estimate. `--livetime-method report` uses the mean
  EDTM error/fraction; `--livetime-method fixed` uses a common 5% instead.
  These are alternative prescriptions, not three independent contributions.
- Proton transmission: retain 0.952 +/- 0.000125 (absolute fraction), i.e.
  0.0125 percentage points. The original comment quoted different numbers;
  this value still requires physics confirmation. Override with
  `--proton-transmission` and `--proton-transmission-error` if appropriate.
- BCM1 charge: retain a common 2% uncertainty, configurable through
  `--charge-relative-error`. It is not reduced with run count.
- Total: square root of the sum of squared relative components. Cross-component
  correlations are not modeled. In particular, current and charge calibration
  may share uncertainties; this remains a modeling limitation.

These conventions are explicit analysis assumptions, not a new calibration.
Legacy HMS tracking applicability and the rounded live-time inputs still need
confirmation. See `inputs_nominal_Em_50/README.md` for input provenance.

## Cross sections

No matching bin-centered cross-section tables were found inside nominal_Em_50.
Relative normalization calculations do not require cross sections or average
kinematics. Gema-style plots now read only xb/yb reference coordinates from the
Em_n_cointime_mod average-kinematics files; cross-section values are not used.
No source tables are modified. A normalization uncertainty is constant
across bins for a given run selection; the component bar chart shows that result.
For cross sections with exactly the matching selection, the absolute uncertainty
would be abs(sigma)*relative_total. Per-bin systematics export is not performed.

The previous implementation is preserved as
`norm_systematics.py.before_csv_update`. Its helper API has been replaced by
`load_report`, `tracking_relative`, `calculate`, and `save_results`.

## Gema-style plots

The default `--plot-style both` saves the existing component bar charts and
`pm*_rel_err_syst_thnq_35.png/.pdf`. Like Gema's attached code, the latter draw
each component as y=0 with symmetric percentage error bars versus Pm, with a
black total and bright component colors: red (boiling), blue (proton absorption),
cyan (SHMS tracking), grey (HMS tracking), lime green (live time), and magenta
(BCM1 charge). Error bars and caps are 2.2 points thick. Constant error sizes across
momentum bins reflect a setting-wide normalization uncertainty.

```bash
python3 -s norm_systematics.py --zero-error-policy exclude --plot-style gema --theta-nq 35
# Request multiple angle bins (unavailable angles are skipped per setting):
python3 -s norm_systematics.py --zero-error-policy exclude --plot-style gema --theta-nq 35 45
```

`--bin-dir` selects the reference average-kinematics directory; filenames use
pm120 without a set suffix and pm580/800/900 with set4. Each setting's own xb/yb
rows are selected at the requested angle, sorted, and deduplicated. Missing
angles are skipped for that setting, with a console message and a record in
`skipped_angles_degrees` in the output metadata. If no requested angles exist
for a setting, it produces no Gema-style plots; other settings still proceed. Metadata records coordinates and sources.
These tables have a different run selection from nominal_Em_50: coordinates
provide a reference plotting grid, not a validated acceptance/data mask. The
plots state this limitation. No statistical error bars or absolute cross-section
uncertainties are inferred from those files.

This change copies Gema's plotting convention, not her weighted-average
prescriptions, database constants, or run/set assignments. Your current
calculations and provisional zero-error labels remain in effect.
