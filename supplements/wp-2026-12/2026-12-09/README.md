# Дополнения к WP-2026-12 · DEL Macro
## Supplements to WP-2026-12 · version 1.0.0 · 9 December 2026

Равиль Ахтямов / Ravil Akhtyamov · Digital Economy Lab · [ORCID 0000-0002-0783-8573](https://orcid.org/0000-0002-0783-8573)

| Материал / Supplement | Публичные страницы / Published notes | Файлы / Files |
| --- | --- | --- |
| Расширенный календарь решений / Expanded monetary policy calendar | [RU](https://digitaleconomylab.ru/del-macro?lang=ru#wp12-expanded-calendar) · [EN](https://digitaleconomylab.ru/del-macro?lang=en#wp12-expanded-calendar) | [Реестр 50 решений](data/mp_decisions_events.csv) · [Локальные проекции](results/calendar_projections.csv) |
| Четыре версии КПМ / Four QPM variants | [RU](https://digitaleconomylab.ru/del-macro?lang=ru#wp12-qpm-pilot) · [EN](https://digitaleconomylab.ru/del-macro?lang=en#wp12-qpm-pilot) | [Ошибки](results/pilot_forecast_metrics.csv) · [Траектории](results/pilot_forecast_paths.csv) · [Парные сценарии](results/pilot_paired_scenarios.csv) |
| Диагностика прогноза / QPM forecast diagnosis | [RU](https://digitaleconomylab.ru/del-macro?lang=ru#wp12-qpm-diagnosis) · [EN](https://digitaleconomylab.ru/del-macro?lang=en#wp12-qpm-diagnosis) | [Записка, PDF](DEL-Macro-QPM-Diagnosis-2026-12-09.pdf) · [График](figures/qpm_forecast_paths.png) · [Ошибки](results/qpm_metrics.csv) |

Основная работа / Parent working paper: [WP-2026-12, edition 1.2.0](https://doi.org/10.5281/zenodo.24859258).

## Данные и методика

- Реестр расширен с 34 до 50 решений за март 2021 - октябрь 2026 года. Для 48 решений доступно дневное изменение трёхмесячной доходности ОФЗ, для девяти — пары ROISfix. Основная таблица содержит исходную проверку, расширенную выборку и две проверки чувствительности с исключением отдельных событий. Дневное движение ОФЗ может отражать несколько новостей.
- В пилоте выпуклость и затухание остатка меняются по отдельности. В таблицах есть результаты для ρ = 0; 0,25; 0,5; 0,75. Парные сценарии ставки ±1 п. п. для исходных разрывов выпуска −2%, 0% и +2% приведены для ρ = 0 и 0,5. Шаг 0 обозначает квартал шока.
- В диагностике по отдельности меняются нейтральная ставка, вес текущей инфляции в ожиданиях и начальный разрыв выпуска. Сравниваются фиксированные сценарии и последовательный выбор параметров по уже известным ошибкам. Исторические горизонты перекрываются. Используется пересмотренный ВВП, как в исходной WP-12. Прогноз на IV квартал 2027 года отсчитывается на пять кварталов от III квартала 2026 года. Годовая ошибка измерена на горизонте четырёх кварталов.
- Файлы `qpm_*.csv` содержат метрики, индивидуальные прогнозы, проверки по подпериодам и последовательный выбор параметров. `forecast` — годовая инфляция в процентах, `error` — прогноз минус факт в п. п.; пустое значение означает отсутствие данных.

Первоисточники: [календарь](https://www.cbr.ru/dkp/cal_mp/), [кривая ОФЗ](https://www.cbr.ru/hd_base/zcyc_params/), [RUONIA](https://www.cbr.ru/hd_base/ruonia/dynamics/) и [ROISfix](https://www.cbr.ru/archive/db/roisfix/) Банка России. Диапазон нейтральной ставки для сценариев — [Банк России, ОНДКП 2027-2029, приложение 6](https://www.cbr.ru/Content/Document/File/197907/on_2027(2028-2029).pdf#page=187).

## Replication / Воспроизведение

Python 3.12, NumPy and pandas. To fetch the pinned upstream files and rebuild all tables:

```sh
python -m pip install -r requirements.txt
python reproduce.py --output ./recomputed
```

An offline run can reuse an existing checkout of the [frozen WP-12 source](https://github.com/rav11l/del-macro/tree/a75033de2879766387896374bf5d7b936b09733c).

```sh
python reproduce.py --wp12 /path/to/wp12-checkout --output ./recomputed
```

The runner verifies the published baseline OFZ estimates and 59 historical QPM forecasts before producing the supplement. The archive contains the calculated tables. See `SHA256SUMS` for file integrity and [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) for reuse with attribution. Third-party sources retain their own terms.
