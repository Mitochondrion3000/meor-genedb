# MEOR-GeneDB

Референсная база генов микроорганизмов, значимых для микробиологического повышения
нефтеотдачи (ММУН / MEOR), и детектор по типу **CARD + RGI**.

Рабочее название задачи: **«RGI для генов нефти»**.

Часть проекта РНФ: «Разработка цифровой платформы анализа геномов и метагеномов
с ИИ-ядром, обеспечивающим прогнозирование метаболического потенциала и
продуктивности микроорганизмов применительно к пластовым условиям».

## Зачем это

Референсная база + модели детекции дают:
1. **признаковое пространство для ML-ядра** платформы (требование гранта: R² ≥ 0,75);
2. **функциональную аннотацию** для конвейера сборка → MAG → аннотация;
3. покрытие **≥5 классов целевых метаболитов** из ТЗ: биоПАВ, экзополисахариды,
   органические кислоты, растворители, газы;
4. привязку к **≥100 референсным штаммам** с подтверждённым влиянием на нефтедобычу.

## Статус

| Компонент | Статус |
|---|---|
| План работ | см. [`docs/PLAN-MEOR-GeneDB.md`](docs/PLAN-MEOR-GeneDB.md) |
| Пилот: рамнолипиды (БиоПАВ) | **выполнен** — см. [`reports/PILOT-SUMMARY.md`](reports/PILOT-SUMMARY.md) |
| Тегирование пластовых условий | **выполнено** — `data/curated/organisms.tsv` |
| Scope | все 8 классов генов, тег условий обязателен для каждого гена |
| Формат v0.1 | FASTA + TSV (CLI-детектор — следующий шаг) |
| Публичность | внутренний продукт (открытый релиз — позже) |

## Быстрый старт пилота

```powershell
python -m pip install -r requirements.txt

# 1. литература (Europe PMC)
python scripts/pilot_rhamnolipid/03_fetch_literature.py

# 2. референсные последовательности и протеомы-контроли (UniProt)
python scripts/pilot_rhamnolipid/01_fetch_uniprot.py
python scripts/pilot_rhamnolipid/04_fetch_proteomes.py

# 3. курирование + LOO-контроль качества + HMM-модели
python scripts/pilot_rhamnolipid/05_build_models.py

# 4. валидация и калибровка порогов
python scripts/pilot_rhamnolipid/06_validate.py
python scripts/pilot_rhamnolipid/07_diagnostics.py

# 5. тегирование пластовых условий (BacDive + курируемая таблица родов)
python scripts/conditions/annotate_organisms.py
python scripts/conditions/apply_to_master.py     # переносит теги в мастер-таблицу
python scripts/conditions/inspect_organism.py "Pseudomonas aeruginosa"   # ревизия
```

> Порядок важен: `07_diagnostics.py` пересоздаёт мастер-таблицу и вместе с ней
> стирает колонки условий, поэтому `apply_to_master.py` всегда запускается после него.

## Тегирование пластовых условий

Каждый референсный ген получает тег условий, к которым приспособлен
организм-донор, — иначе ML-ядро не отличит мезофильный вариант гена от
термофильного, а именно это решает, сработает ли штамм в конкретном пласте.

Три независимые оси: **термо** / **солёность** / **кислород**.

Источник данных выстраивается каскадом (поле `*_source` показывает, что сработало):

| Уровень | Источник | Доверие |
|---|---|---|
| 1 | записи BacDive по **виду** | high |
| 2 | курируемая таблица по **роду** (`data/curated/reference/genera_physiology.tsv`) | medium |
| 3 | записи BacDive по **роду** | medium |
| 4 | значение по умолчанию из словаря | low |

Границы классов заданы в [`config/conditions.yaml`](config/conditions.yaml) —
это единственное место, где их надо править.

Результат: `data/curated/organisms.tsv` (детально, по организму) →
колонки `reservoir_conditions` и `conditions_confidence` в мастер-таблице.

```powershell
# посмотреть, какие сырые наблюдения BacDive дали тот или иной тег
python scripts/conditions/inspect_organism.py "Brevifollis gellanilyticus"
python scripts/conditions/inspect_organism.py Halomonas --genus
```

## Структура

```
config/
  conditions.yaml    словарь пластовых условий (границы классов, evidence-тиры)
data/raw/            скачанные данные (UniProt, протеомы, литература, BacDive-кэш)
data/curated/
  meor_genes.tsv     мастер-таблица генов (включая тег условий)
  organisms.tsv      физиология организмов-доноров (термо/солёность/кислород)
  reference/
    genera_physiology.tsv  курируемая таблица «род → условия»
  sequences/         курируемые FASTA и выравнивания по семействам
models/pdm/          HMM-профили (protein domain models)
literature/          корпус работ из Europe PMC
reports/             отчёты валидации и диагностики
scripts/
  common/            общие модули (клиент BacDive, разбор физиологии)
  conditions/        тегирование условий
  pilot_rhamnolipid/ конвейер пилота
docs/                план работ
```

## Ограничение окружения

`pyhmmer`/HMMER (easel) не открывает пути с не-ASCII символами на Windows.
Каталог проекта содержит кириллицу, поэтому все файловые операции HMMER идут
через ASCII-стейджинг — см. `scripts/pilot_rhamnolipid/_ascii.py`.

## Лицензии

Планируется: код — Apache-2.0, данные — CC BY 4.0.
Данные CARD (CC BY-NC-SA) и KEGG **не переиспользуются**; последовательности
берутся из открытых INSDC/UniProt.
