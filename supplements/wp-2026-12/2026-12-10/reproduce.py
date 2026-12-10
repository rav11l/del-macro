"""Reproduce the WP-12 forecast and yield-curve extension."""

import argparse
from dataclasses import replace
from itertools import combinations
from math import comb
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from urllib.request import urlopen

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
PIN = 'a75033de2879766387896374bf5d7b936b09733c'
UPSTREAM_FILES = (
    'models.py', 'run.py', 'data/cbr_monthly.csv', 'data/cpi_monthly.csv',
    'data/gdp_quarterly.csv', 'results/backtest_predictions.csv',
)
HORIZONS = (1, 4, 5, 8)
TENORS = ('3m', '1y', '2y', '5y', '10y')
HIGH_SETTINGS = {'neutral': 8.5, 'inflation_weight': .75, 'gap_method': 'half_trend'}


def fetch_source(destination):
    for name in UPSTREAM_FILES:
        file = destination / name
        file.parent.mkdir(parents=True, exist_ok=True)
        url = f'https://raw.githubusercontent.com/rav11l/del-macro/{PIN}/{name}'
        with urlopen(url, timeout=25) as response:
            file.write_bytes(response.read())


def scenarios(original, models, diagnosis, panel, seasonal):
    records = []
    current = panel.index[-1]
    factors = list(HIGH_SETTINGS)
    subsets = [frozenset(s) for size in range(len(factors) + 1)
               for s in combinations(factors, size)]
    forecast = {}
    for origin in panel.loc['2017Q4':].index:
        past = panel.loc[:origin]
        for subset in subsets if origin == current else (subsets[0], subsets[-1]):
            settings = replace(diagnosis.BASE, **{key: HIGH_SETTINGS[key] for key in subset})
            state = diagnosis.initial_state(past, settings.gap_method)
            path = diagnosis.simulate(models, state, settings, 8, diagnosis.GAMMA)
            values = original.as_yoy(past.raw_q_log_ann.to_numpy(), path[:, 1], origin, seasonal)
            if origin == current:
                forecast[subset] = values
            if subset in (subsets[0], subsets[-1]):
                model = 'QPM-A' if not subset else 'QPM-A joint'
                records.extend((origin, origin + h, model, h, value,
                                panel.yoy.get(origin + h, np.nan))
                               for h, value in enumerate(values, 1))
    frame = pd.DataFrame(records, columns=['origin', 'target', 'model', 'h', 'forecast', 'actual'])
    frame['error'] = frame.forecast - frame.actual
    # Exact attribution across all orders of the three parameter changes.
    shapley = []
    for factor in factors:
        pieces = [(forecast[s | {factor}] - forecast[s]) / (len(factors) * comb(len(factors)-1, len(s)))
                  for s in subsets if factor not in s]
        shapley.append(np.sum(pieces, axis=0))
    attribution = pd.DataFrame(dict(zip(factors, shapley)))
    attribution['baseline_yoy_pct'] = forecast[subsets[0]]
    attribution['joint_yoy_pct'] = forecast[subsets[-1]]
    np.testing.assert_allclose(attribution[factors].sum(axis=1),
                               attribution.joint_yoy_pct - attribution.baseline_yoy_pct, atol=1e-12)
    attribution.insert(0, 'target', pd.period_range(current + 1, periods=8, freq='Q'))
    combination_paths = pd.DataFrame({'+'.join(sorted(s)) or 'baseline': forecast[s] for s in subsets})
    combination_paths.insert(0, 'target', attribution.target)
    return frame, attribution, combination_paths


def path_comparison(original, models, panel, seasonal):
    current = panel.index[-1]
    year_end = pd.Period('2027Q4', freq='Q')
    forecasts, history, arima, var = original.estimate_at(panel, seasonal, len(panel)-1, 8)
    quarter_paths = {
        'ARIMA': models.arima_path(history[:, 1], arima, 8),
        'VAR': models.var_path(history, var, 8)[:, 1],
        'DSGE': models.dsge_path(history[-1], 8)[:, 1],
        'QPM-A': models.qpm_path(history[-1], 8)[:, 1],
        'QPM-L': models.qpm_path(history[-1], 8, gamma=0.)[:, 1],
    }
    quarters = pd.period_range(current + 1, periods=8, freq='Q')
    window = (quarters > year_end - 4) & (quarters <= year_end)
    target_position = quarters.get_loc(year_end)
    result = []
    for model, path in quarter_paths.items():
        if model == 'QPM-A':
            continue
        base_yoy = forecasts['QPM-A'][target_position]
        model_yoy = forecasts[model][target_position]
        # Allocate the exact compound change in proportion to log-CPI increments.
        log_terms = (path[window] - quarter_paths['QPM-A'][window]) / 400
        log_difference = log_terms.sum()
        scale = 100 + base_yoy if log_difference == 0 else (model_yoy - base_yoy) / log_difference
        contributions = scale * log_terms
        np.testing.assert_allclose(contributions.sum(), model_yoy - base_yoy, atol=1e-10)
        result.extend((model, quarter, term, model_yoy, base_yoy)
                      for quarter, term in zip(quarters[window], contributions))
    columns = ['comparison_model', 'contributing_quarter', 'contribution_pp',
               'model_2027q4_yoy_pct', 'qpm_a_2027q4_yoy_pct']
    return pd.DataFrame(result, columns=columns)


def fifth_quarter(original, panel, seasonal, source_predictions):
    """Put the December 2027 forecast on its own historical horizon."""
    h = 5
    rows = []
    for position in range(panel.index.get_loc('2020Q4'), len(panel)-h):
        origin = panel.index[position]
        target = origin + h
        actual = panel.yoy.loc[target]
        forecasts, *_ = original.estimate_at(panel, seasonal, position, h)
        rows.extend((origin, target, model, h, actual, values[-1], values[-1]-actual)
                    for model, values in forecasts.items())
    added = pd.DataFrame(rows, columns=source_predictions.columns)
    return pd.concat([source_predictions, added], ignore_index=True)


def backtest(forecasts, published):
    published = published.copy()
    for column in ('origin', 'target'):
        published[column] = pd.PeriodIndex(published[column], freq='Q')
    baseline = forecasts[forecasts.model.eq('QPM-A')].copy()
    known = baseline.dropna(subset=['error'])
    corrected = baseline.copy()
    corrected['model'] = 'QPM-A half-bias correction'
    offsets = []
    for row in baseline.itertuples():
        history = known[(known.h == row.h) & (known.target <= row.origin)]
        shift = -.5 * history.error.mean() if len(history) >= 4 else 0.
        offsets.append((shift, len(history)))
    corrected[['applied_correction_pp', 'known_errors_n']] = offsets
    corrected['forecast'] += corrected.applied_correction_pp
    corrected['error'] = corrected.forecast - corrected.actual
    test = pd.concat([forecasts, corrected], ignore_index=True)
    test = test[test.h.isin(HORIZONS) & (test.origin >= pd.Period('2020Q4', freq='Q'))].dropna(subset=['actual'])
    keys = ['origin', 'target', 'model', 'h']
    check = published.merge(test, on=keys, validate='one_to_one')
    assert check.groupby('h').size().to_dict() == {1: 23, 4: 20, 5: 19, 8: 16}
    np.testing.assert_allclose(check.forecast_x, check.forecast_y, atol=1e-8, rtol=0)
    test = pd.concat([published[~published.model.eq('QPM-A')], test], ignore_index=True)
    common = test.pivot(index=['h', 'origin', 'target'], columns='model', values='error')
    assert common.notna().all().all()
    assert common.groupby(level='h').size().to_dict() == {1: 23, 4: 20, 5: 19, 8: 16}
    scores = (test.groupby(['h', 'model']).error.agg(
        n='count', rmse_pp=lambda x: np.sqrt(np.mean(x*x)), mae_pp=lambda x: x.abs().mean(), bias_pp='mean')
        .reset_index())
    sensitivity = []
    new_models = ['QPM-A joint', 'QPM-A half-bias correction']
    for h in HORIZONS:
        errors = common.loc[h].sort_index()
        for model in new_models:
            delta = errors[model].abs() - errors['QPM-A'].abs()
            n = len(delta)
            centered = delta - delta.mean()
            dist = abs(np.subtract.outer(delta.index.get_level_values('origin').asi8,
                                         delta.index.get_level_values('origin').asi8))
            weights = np.maximum(0., 1 - dist / h)
            se = float(np.sqrt(max(0., centered.to_numpy() @ weights @ centered.to_numpy() / (n * (n-1)))))
            keep = errors.index.get_level_values('target').year != 2022
            exclude = errors.loc[keep, [model, 'QPM-A']]
            sensitivity.append((h, model, n, delta.mean(), delta.mean()-1.96*se, delta.mean()+1.96*se,
                                int(keep.sum()), *np.sqrt(exclude.pow(2).mean())))
    columns = ['h', 'model', 'n', 'delta_mae_pp', 'hac_low95_pp', 'hac_high95_pp',
               'n_without_targets_2022', 'rmse_without_targets_2022_pp', 'baseline_rmse_without_targets_2022_pp']
    latest = corrected[corrected.origin.eq(corrected.origin.max())].copy()
    return test, scores, pd.DataFrame(sensitivity, columns=columns), latest


def yield_curve(original, rates):
    events = pd.read_csv(ROOT / 'data' / 'event_yield_changes.csv')
    assert len(events) == 50
    tenor_columns = [f'ofz_{tenor}_change_pp' for tenor in TENORS]
    shared = events[tenor_columns].notna().all(axis=1)
    assert shared.sum() == 48 and events[tenor_columns].notna().eq(shared, axis=0).all().all()
    decision_month = events.decision_date.str.slice(0, 7)
    coverage = []
    for abbreviation in ('1m', '3m'):
        rois_column = f'roisfix_{abbreviation}_change_pp'
        pair = events[['ofz_3m_change_pp', rois_column]].dropna()
        coverage.append((abbreviation, len(pair), pair.corr().iloc[0,1],
                         int((np.sign(pair.iloc[:,0]) == np.sign(pair.iloc[:,1])).sum())))
    reference = original.DATA
    forecasts = []
    omissions = []
    try:
        with TemporaryDirectory() as temp:
            original.DATA = Path(temp)
            def fit(column, keep):
                events.loc[keep, ['decision_date', column]].rename(columns={column:'shock_pp'}).to_csv(
                    original.DATA / 'ofz_events.csv', index=False)
                return original.event_regressions(rates)

            for tenor, column in zip(TENORS, tenor_columns):
                full = fit(column, pd.Series(True, index=events.index))
                forecasts.append(full.assign(tenor=tenor))
                for month in decision_month.unique():
                    trimmed = fit(column, decision_month.ne(month))
                    affected = trimmed.event_months.eq(full.event_months - 1)
                    omissions.append(trimmed[affected].assign(tenor=tenor, omitted_month=month))
    finally:
        original.DATA = reference
    estimates = pd.concat(forecasts, ignore_index=True)
    np.testing.assert_allclose(estimates.loc[estimates.tenor.eq('3m'), 'sum_effects'],
                               [1.9383550354, .1924687222, -4.8685601419], atol=1e-8, rtol=0)
    assert estimates.groupby('tenor').event_months.apply(list).apply(lambda x: x == [44, 42, 38]).all()
    jackknife = pd.concat(omissions, ignore_index=True)
    jackknife['contains_zero'] = jackknife.approx_low95.le(0) & jackknife.approx_high95.ge(0)
    robust = (jackknife.groupby(['tenor', 'months_ahead']).agg(
        omitted_n=('omitted_month', 'size'), min_sum_pp=('sum_effects','min'),
        max_sum_pp=('sum_effects','max'), intervals_include_zero_n=('contains_zero','sum')).reset_index())
    assert robust.omitted_n.eq(robust.months_ahead.map({3:44,6:42,12:38})).all()
    coverage_columns = ['roisfix_tenor', 'common_decisions', 'pearson_daily_change', 'matching_sign_n']
    return estimates, jackknife, robust, pd.DataFrame(coverage, columns=coverage_columns)


def build(source, output):
    sys.path.insert(0, str(ROOT / 'data'))
    sys.path.insert(0, str(source))
    import models
    import published_diagnose as diagnosis
    import run as original

    panel, seasonal, rates, _ = original.load_quarters()
    published = pd.read_csv(source / 'results' / 'backtest_predictions.csv')
    source_predictions = fifth_quarter(original, panel, seasonal, published)
    forecast, attribution, combinations_table = scenarios(original, models, diagnosis, panel, seasonal)
    results = [attribution, combinations_table, path_comparison(original, models, panel, seasonal),
               *backtest(forecast, source_predictions), *yield_curve(original, rates)]
    filenames = (
        'qpm_attribution', 'qpm_combinations', 'model_spread_quarters', 'backtest_forecasts',
        'backtest_metrics', 'paired_loss_sensitivity', 'latest_bias_corrected_path',
        'ofz_estimates', 'ofz_omit_one_month', 'ofz_robustness', 'roisfix_coverage',
    )
    output.mkdir(parents=True, exist_ok=True)
    for name, table in zip(filenames, results, strict=True):
        table.to_csv(output / f'{name}.csv', index=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--wp12', type=Path, help='Path to an existing copy of the frozen WP-12')
    parser.add_argument('--output', type=Path, default=ROOT / 'results')
    args = parser.parse_args()
    if args.wp12:
        build(args.wp12.resolve(), args.output)
    else:
        with TemporaryDirectory() as temp:
            fetch_source(Path(temp))
            build(Path(temp), args.output)


if __name__ == '__main__':
    main()
