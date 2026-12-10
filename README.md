# WP-2026-12. Одинаково ли ставка разгоняет и замедляет инфляцию?

Равиль Ахтямов. Digital Economy Lab. 05.12.2026.

| Язык / Language | Статья и спецификации / Paper and specifications | Серия / Series |
| --- | --- | --- |
| Русский | [Читать на сайте](https://digitaleconomylab.ru/wp-2026-12?lang=ru) · [Скачать PDF](https://zenodo.org/records/24859258/files/WP-2026-12-RU.pdf?download=1) | [DEL Macro](https://digitaleconomylab.ru/del-macro?lang=ru) |
| English | [Read the paper](https://digitaleconomylab.ru/wp-2026-12?lang=en) · [Download PDF](https://zenodo.org/records/24859258/files/WP-2026-12-EN.pdf?download=1) | [DEL Macro](https://digitaleconomylab.ru/del-macro?lang=en) |

Python 3.12. Распакуйте архив, выполните python -m pip install -r requirements.txt, затем python run.py и python oil_fx.py. Базовый запуск работает на вложенном срезе без сети. Данные моделей и расчётные выходы в data/ и results/. Квартальное окно с 2014Q1 по 2026Q3; последний наблюдаемый ВВП 2026Q2. Рыночная проверка использует доступный ИПЦ по октябрь 2026. Параметры и все оговорки — в разделе спецификаций WP.

Источники рядов и методические материалы:
Инфляция и ключевая ставка — https://www.cbr.ru/hd_base/infl/
Месячный ИПЦ Росстата, зафиксированная таблица Roschart — https://roschart.ru/en/dataset/ipc-mes-10-2026-indeksy-potrebitelskih-cen-na-tovary-i-uslug
Реальный ВВП с сезонной корректировкой, таблица Roschart по данным Росстата — https://roschart.ru/dataset/vvp-kvartal-s-1995-2026-valovoy-vnutrenniy-produkt
Бескупонная кривая Банка России — https://www.cbr.ru/hd_base/zcyc_params/
Открытый проект DEL по данным СберИндекса и событиям ДКП — https://github.com/rav11l/sberindex-regions
Официальный курс рубля — https://www.cbr.ru/currency_base/dynamics/
Brent, источник EIA, ряд MCOILBRENTEU — https://fred.stlouisfed.org/data/MCOILBRENTEU
Курс Тимура Магжанова по DSGE, МГУ — https://www.econ.msu.ru/students/mag/curricula/eco/andan/news/News.20260202183811_1561/
Учебные модели Магжанова для MATLAB и Dynare — https://github.com/magzhanov/Finance-4-main/tree/95194a05a5d8de998d34be56fe6033eee41134fd/DSGE

## Воспроизведение

Из корня репозитория выполните в Python 3.12:

```sh
python -m pip install -r requirements.txt
python run.py
python oil_fx.py
python forecast_sensitivity.py
```

Результаты сохраняются в `results/`. Базовая дата прогноза — 2026Q3. Столбцы с годовыми темпами квартальной инфляции и показателями год к году описаны в статье. Оценки ARIMA и VAR подбираются на исторических данных. Параметры DSGE и КПМ калиброваны. Для Dynare приложен файл `del_nk.mod`.

## Редакция 1.2.0 · Edition 1.2.0

В годовом тесте поочерёдно исключена каждая из 20 дат прогноза. Асимметричная КПМ имеет минимальную RMSE в 17 случаях, DSGE — при исключении любого из первых трёх кварталов 2021 года. Таблица с ошибками всех шести спецификаций — [forecast_sensitivity_h4.csv](results/forecast_sensitivity_h4.csv). Обе языковые версии обсуждают диагностические ожидания у Колесник, Магжанова и Картаева (2026), нелинейную кривую Филлипса и роль шкалы измерения.

The leave-one-origin-out check reproduces the one-year RMSE rankings. Both texts distinguish the expectations mechanism in [Kolesnik, Magzhanov and Kartaev (2026)](https://doi.org/10.32609/0042-8736-2026-1-66-79) from calibrated Phillips curve curvature. [All editions on Zenodo](https://doi.org/10.5281/zenodo.24856397).

## Цитирование

Ахтямов Р. (2026). Одинаково ли ставка разгоняет и замедляет инфляцию? Асимметрия денежно-кредитной политики в России. Digital Economy Lab, WP-2026-12, версия 1.2.0.

[DOI двуязычного выпуска / Bilingual edition](https://doi.org/10.5281/zenodo.24859258) · [Данные и код / Data and code](https://zenodo.org/records/24859258/files/WP-2026-12-data-code.zip?download=1) · [Первый выпуск / First edition](https://doi.org/10.5281/zenodo.24856398)

## Дополнения · Supplements · 09.12.2026

[Данные, код и записка / Data, code and research note](supplements/wp-2026-12/2026-12-09/): календарь из 50 решений, четыре версии КПМ и диагностика прогнозов / 50-decision calendar, four QPM variants and forecast diagnosis.

## Дополнение · Supplement · 10.12.2026

[Прогноз на пять кварталов и проверка по кривой ОФЗ / Five-quarter forecasts and OFZ yield-curve robustness](supplements/wp-2026-12/2026-12-10/). Код, 11 таблиц, график и методика / Code, 11 tables, figure, and methods. [DEL Macro](https://digitaleconomylab.ru/del-macro?lang=ru#wp12-five-quarter-check) · [Zenodo](https://doi.org/10.5281/zenodo.25051409).
