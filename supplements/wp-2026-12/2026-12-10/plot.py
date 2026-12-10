"""Draw the forecast and backtest comparison from the replication tables."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
DATA = ROOT / 'results'
INK = '#172334'
CREAM = '#F5F1E8'
WINE = '#6E1E2B'
GOLD = '#946E30'
GRAY = '#6D6C65'


def main():
    qpm = pd.read_csv(DATA / 'qpm_attribution.csv').set_index('target')
    corrected = pd.read_csv(DATA / 'latest_bias_corrected_path.csv').set_index('target')
    forecasts = pd.read_csv(DATA / 'model_spread_quarters.csv').groupby('comparison_model').first()
    scores = pd.read_csv(DATA / 'backtest_metrics.csv').query('h == 5').set_index('model')
    labels = ['КПМ, базовая', 'КПМ, три изменения', 'КПМ, поправка на смещение', 'DSGE', 'VAR', 'ARIMA']
    models = ['QPM-A', 'QPM-A joint', 'QPM-A half-bias correction', 'DSGE', 'VAR', 'ARIMA']
    point = '2027Q4'
    values = [qpm.loc[point, 'baseline_yoy_pct'], qpm.loc[point, 'joint_yoy_pct'],
              corrected.loc[point, 'forecast'], *forecasts.loc[models[3:], 'model_2027q4_yoy_pct']]
    errors = scores.loc[models, 'rmse_pp']
    colors = [INK, GOLD, WINE, GRAY, INK, GRAY]
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'text.color': INK,
                         'xtick.color': GRAY, 'ytick.color': INK, 'axes.labelcolor': INK})
    figure, axes = plt.subplots(1, 2, sharey=True, figsize=(12, 5.3), facecolor=CREAM)
    figure.subplots_adjust(left=.31, right=.955, bottom=.17, top=.76, wspace=.21)
    figure.text(.055, .94, 'Digital Economy Lab · WP-2026-12', fontsize=11, color=GOLD, weight='bold')
    figure.text(.055, .85, 'Прогноз инфляции и его историческая ошибка', fontsize=19, weight='bold')
    y = np.arange(len(labels))
    for ax, data, title in zip(axes, [values, errors],
                              ['Декабрь 2027, % г/г', 'RMSE, п. п. · 19 прогнозов']):
        ax.set_facecolor(CREAM)
        ax.barh(y, data, color=colors, height=.55)
        ax.set_title(title, loc='left', fontsize=12, weight='bold', pad=12)
        ax.set_xlim(0, 9.1)
        ax.set_xticks([0, 2, 4, 6, 8])
        ax.grid(axis='x', color='#DDD5C7', linewidth=.8)
        ax.set_axisbelow(True)
        ax.tick_params(axis='both', length=0, pad=7)
        for spine in ax.spines.values():
            spine.set_visible(False)
        for position, value in enumerate(data):
            ax.text(value+.15, position, f'{value:.2f}'.replace('.', ','), va='center', fontsize=11)
    axes[0].set_yticks(y, labels)
    axes[0].invert_yaxis()
    figure.text(.055, .055, 'Горизонт — пять кварталов. Исходная точка прогноза — III квартал 2026 года.',
                fontsize=10, color=GRAY)
    figure.savefig(ROOT / 'forecast_comparison.png', dpi=150, facecolor=CREAM)


if __name__ == '__main__':
    main()
