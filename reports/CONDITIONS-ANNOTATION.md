# Тегирование пластовых условий — отчёт v0.1

Дата: 2026-10-19 · Статус: выполнено для текущего набора референсных последовательностей

## Задача

Решение F (см. `docs/PLAN-MEOR-GeneDB.md` §3.3): каждый референсный ген обязан
иметь тег условий, к которым приспособлен организм-донор. Без этого признаковое
пространство для ML-ядра не отличает мезофильный вариант гена от термофильного,
а для конкретного пласта это решающее различие.

## Что сделано

| Компонент | Файл |
|---|---|
| Контролируемый словарь (границы классов, evidence-тиры) | `config/conditions.yaml` |
| Клиент BacDive с кэшем | `scripts/common/bacdive.py` |
| Разбор физиологии и классификация | `scripts/common/physiology.py` |
| Аннотатор организмов | `scripts/conditions/annotate_organisms.py` |
| Перенос тегов в мастер-таблицу | `scripts/conditions/apply_to_master.py` |
| Инструмент ревизии куратором | `scripts/conditions/inspect_organism.py` |
| Курируемая таблица родов | `data/curated/reference/genera_physiology.tsv` (58 родов) |

**Источник данных.** BacDive (Bacterial Diversity Metadatabase, DSMZ). С февраля 2026
API не требует регистрации. Используются эндпоинты `/v2/taxon/...` и `/v2/fetch/...`;
все ответы кэшируются в `data/raw/bacdive/`, поэтому курирование воспроизводимо
офлайн.

## Каскад источников

Для каждой оси независимо; поле `*_source` фиксирует, что сработало.

| Уровень | Источник | Доверие |
|---|---|---|
| 1 | записи BacDive по **виду** | high |
| 2 | курируемая таблица по **роду** | medium |
| 3 | записи BacDive по **роду** | medium |
| 4 | default из словаря | low |

Два проектных решения, найденных при отладке:

1. **Курируемая таблица выше агрегации по роду.** Усреднение по всем штаммам рода
   смешивает виды с разными оптимумами. Пример: *Burkholderia mallei* получалась
   психротолерантом, потому что другие буркхольдерии рода растут при 5 °C.
   Курируемое описание рода даёт мезофила — верно.

2. **Солёность по оптимуму, а не по переносимости.** BacDive почти никогда не
   сообщает оптимум NaCl, только протестированный диапазон роста. Переносить соль
   ≠ нуждаться в ней. До исправления *Pseudomonas aeruginosa* (переносит до 8 % NaCl)
   классифицировалась как «умеренный галофил». Теперь без измеренного оптимума
   заявляется только `non_halophilic` или `halotolerant` плюс оболочка `nacl_max_pct`.

## Результат

16 организмов-доноров, все 27 генов мастер-таблицы получили тег.

| Организм | Термо | Солёность | Кислород | Доверие |
|---|---|---|---|---|
| Pseudomonas aeruginosa | mesophile | halotolerant | aerobe | high |
| Burkholderia plantarii | mesophile | halotolerant | aerobe | high |
| Burkholderia mallei | mesophile | non_halophilic | aerobe | medium |
| Pseudomonas antarctica | psychrotolerant | halotolerant | aerobe | high |
| Paraburkholderia sediminicola | mesophile | non_halophilic | aerobe | high |
| Zestomonas carbonaria | mesophile | non_halophilic | aerobe | medium |
| Paraburkholderia domus | mesophile | non_halophilic | aerobe | medium |
| Paraburkholderia nemoris | mesophile | non_halophilic | aerobe | medium |
| Paraburkholderia haematera | mesophile | non_halophilic | aerobe | medium |
| Burkholderia pseudomultivorans | mesophile | non_halophilic | aerobe | medium |
| Pantoea ananatis LMG 5342 | mesophile | non_halophilic | facultative_anaerobe | medium |
| Methylobacterium oxalidis | mesophile | non_halophilic | aerobe | high |
| Brevifollis gellanilyticus | mesophile | halotolerant | aerobe | high |
| Acrocarpospora macrocephala | mesophile | non_halophilic | aerobe | medium |
| Massilia varians | mesophile | non_halophilic | aerobe | medium |
| Noviherbaspirillum aridicola | mesophile | non_halophilic | aerobe | medium |

**Распределение доверия:** high — 6, medium — 10, low — 0.

### Наблюдения

- Набор ожидаемо однороден: рамнолипиды — это клада Pseudomonadota + несколько
  актинобактерий, все мезофилы. **Пластовых условий здесь пока нет** — ни одного
  термофила, ни одного анаэроба. Это ожидаемо для пилота на одном семействе и
  станет содержательным, когда в базу войдут ЭПС-продуценты (*Xanthomonas*,
  *Halomonas*), сульфатредукторы и термофилы.
- `Pseudomonas antarctica` корректно распознан как психротолерант (растёт при 4 °C,
  оптимум 22 °C) — сработало классическое правило, а не формальный порог.
- `Brevifollis gellanilyticus` дал `halotolerant, nacl_max 8 %`. Проверено по сырым
  записям (`inspect_organism.py`): BacDive действительно сообщает рост в 0–8 % NaCl
  для этого штамма. Тег верен источнику; вопрос к качеству исходной записи, а не к
  конвейеру.

## Ограничения

1. **BacDive почти никогда не даёт оптимум NaCl** → галофилия по BacDive не
   устанавливается, только переносимость. Для галофильных продуцентов (Halomonas,
   Marinobacter) класс берётся из курируемой таблицы, где он задан экспертно.
2. **Оптимум температуры тоже редок** → часто используется середина диапазона роста,
   что помечается в поле `notes`.
3. **Покрытие рода, а не штамма.** Для штамм-специфичных различий (термотолерантные
   варианты внутри вида) данных пока нет.
4. **Курируемая таблица родов заполнена по описаниям родов** (Bergey's Manual, LPSN)
   и требует проверки микробиологом. Уровень доверия выставлен в столбце `confidence`.

## Следующие шаги

- [ ] Ревизия микробиологом курируемой таблицы родов (58 записей).
- [ ] Добавить в базу семейства, где условия действительно различаются:
      `srfA` (surfactin, *Bacillus*), `gum` (xanthan, *Xanthomonas*),
      `sacB` (levan), термофильные и галофильные продуценты.
- [ ] Расширить словарь осью pH (`alkaliphile` / `neutrophile` / `acidophile`).
- [ ] Решить, нужна ли ось «тип коллектора» (карбонат/терригенный) — она не выводится
      из физиологии организма и требует поля в метаданных штамма, а не в генной базе.
