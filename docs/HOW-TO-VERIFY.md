# Как проверить каждый шаг

Этот документ написан для того, чтобы любую цифру и любое утверждение в проекте
можно было перепроверить самостоятельно — в браузере, в UniProt, в BacDive или
повторным запуском скрипта. Если что-то здесь нельзя проверить указанным
способом, это ошибка документа, а не «доверьтесь нам».

---

## 1. Что уже сделано

| Семейство | Гены | Референсов | Модели | Статус |
|---|---|---:|---|---|
| Рамнолипиды | `rhlA`, `rhlB`, `rhlC` | 27 | 3 HMM | работает, контроли пройдены |
| Сурфактин | `srfAA`, `srfAB`, `srfAC`, `srfAD` | 40 | 4 HMM | детекция работает, специфичность — открытый вопрос |
| Сурфактин (контекст) | `sfp` | 20 | нет | записан, но модели не имеет — см. §5 |

Всего в мастер-таблице `data/curated/meor_genes.tsv` **87 строк**, у каждой
заполнен тег условий пласта (`reservoir_conditions`), пропусков нет.

Мастер-таблица собирается из семейных таблиц скриптом
`scripts/curated/build_master.py`; вручную она не редактируется.

---

## 2. Проверить, что белок реально существует

Каждая строка мастер-таблицы содержит `seq_accession` — номер записи в UniProt.
Проверка в браузере:

```
https://www.uniprot.org/uniprotkb/P27206/entry
```

Если открывается запись «Surfactin synthase subunit 1», организм
*Bacillus subtilis* (strain 168), длина 3587 — совпадает с нашей строкой.

Готовый файл со ссылками на **все 87** записей обеих семейных таблиц:

```
data/curated/sequence_provenance.tsv     # колонка uniprot_url
```

Автоматическая сверка (скачивает заново и сравнивает с нашей таблицей):

```powershell
python scripts/verify/verify_uniprot.py
```

Скрипт проверяет четыре вещи по каждой записи: существует ли accession, тот ли
организм, та ли длина, встречается ли символ гена или название продукта в
аннотации UniProt. Результат на 2026-10-20: **87 CONFIRMED, 0 MISMATCH,
0 NOT_FOUND** (27 рамнолипидных + 60 сурфактиновых).

Для сурфактина та же информация лежит в
`data/curated/surfactin_genes.tsv` — колонки `uniprot_url`,
`uniprot_protein_name`, `uniprot_gene_names`, `uniprot_reviewed`.

---

## 3. Проверить, что мы не придумали гены

Отдельная проблема — не «существует ли запись», а «тот ли это ген». Два реальных
случая, которые это показали:

**Случай 1 — коллизия символов.** Поиск `gene:rhlB` в UniProt возвращает 2932
записи, из них 2907 (99,1 %) — это *E. coli* АТФ-зависимая РНК-хеликаза RhlB,
не имеющая отношения к рамнолипидам. Поэтому в проекте **никогда** не
используется символ гена как единственный критерий: запись принимается только
если название белка содержит нужный продукт («rhamnosyltransferase»,
«surfactin»).

**Случай 2 — чужие аннотации.** Поиск `gene:srfAA` по всем бактериям даёт
записи из *Photorhabdus*, *Streptomyces*, *Vibrio* с названием «Surfactin
synthase subunit 1». Это автоматические аннотации NRPS. Проверяемый факт:
**единственные reviewed-записи этих генов — у *B. subtilis* 168**. Поэтому
правило R1b в `03_curate_references.py` ограничивает набор родом *Bacillus*,
а скрипт печатает предупреждение, если найдёт reviewed-запись вне *Bacillus*.
Если такое предупреждение появится — правило надо пересматривать.

Проверить это самому:

```powershell
python scripts/family_surfactin/02_triage.py
```

Скрипт печатает, сколько записей принято, сколько отброшено и почему, включая
примеры отброшенных коллизий.

---

## 4. Проверить, что модели действительно работают

### 4.1 Положительный контроль

Модель должна находить свои гены в геноме продуцента.

```powershell
python scripts/family_surfactin/06_validate.py
```

Отчёт `reports/surfactin_validation.md`. Ожидаемый результат: в протеоме
*B. subtilis* 168 (UP000001570) найдены все четыре субъединицы, причём
конкретные записи: `P27206`, `Q04747`, `Q08787`, `Q08788`.

### 4.2 Отрицательный контроль

В *E. coli* K-12 (UP000000625) этих генов нет. Модели дают максимум 445 бит
(на `entF`, энтеробактин-синтетаза) против 7780 бит на своём гене — то есть
уверенно ниже порога.

### 4.3 Калибровка порогов

```powershell
python scripts/family_surfactin/07_calibrate.py
```

Метод leave-one-out: модель строится без одной последовательности и оценивает
именно её. Такой счёт не завышен тем, что модель «видела» этот белок при
обучении. Отчёт: `reports/surfactin_calibration.md`.

### 4.4 Кластерная детекция

```powershell
python scripts/family_surfactin/08_gcm_demo.py
```

Отчёт: `reports/surfactin_gcm_demo.md`.

---

## 5. Что пока НЕ работает — и мы это не скрываем

### 5.1 Специфичность сурфактина не доказана

При мягком пороге *Bacillus cereus* ATCC 14579 тоже называется «кластером
сурфактина». Причина не в ошибке кода: у *B. cereus* есть собственный
NRPS-кластер **BC_2451–BC_2458** (шесть генов «Peptide synthetase», PPTаза
BC_2457, тиоэстераза BC_2458). Целобелковые HMM-модели узнают в нём
сурфактиновые субъединицы.

Проверить: в отчёте `reports/surfactin_gcm_demo.md` показаны оба порога.
Строгий порог (90 % от LOO-минимума) убирает ложный вызов, но **он подогнан
после просмотра контроля**, поэтому не является независимой проверкой.
Вывод: для специфичности нужен доменный уровень (A-домены, код специфичности
субстрата) и проверка смежности генов. Это следующий шаг, а не подкрутка порога.

### 5.2 `sfp` не является маркером сурфактина

Даже среди reviewed-записей *B. subtilis* под именем `sfp` лежат три разных
фермента (названия приведены дословно из UniProt):

| Accession | Название в UniProt | Что обслуживает |
|---|---|---|
| `P39135` | «Surfactin synthase-activating enzyme» | сурфактин |
| `P39144` | «Lipopeptide antibiotics iturin A and surfactin biosynthesis protein» | итурин A **и** сурфактин |
| `Q9F4F7` | «Fengycin synthase-activating enzyme» | фенгицин |

Все три — 4'-фосфопантетеинилтрансферазы, все 224 а.к. Модель на `sfp` будет
срабатывать на любой PPTase. Поэтому `sfp` записан в таблицу с
`model_type = none` и `cluster_specific = no`, и модель для него не строится.

Проверить: `data/curated/surfactin_genes.tsv`, отфильтровать `gene_symbol = sfp`.

### 5.3 Связь с литературой пока не закреплена поштучно

Колонка `ref_pmid` в мастер-таблице **пустая**. Литературный поиск (Europe PMC,
1659 записей) выполнен, но к каждой строке конкретная статья пока не привязана.
Это честный пробел: привязка PMID к каждому референсу — отдельная задача,
и до её выполнения нельзя утверждать «ген X описан в статье Y».

### 5.4 Условия среды — приблизительные

BacDive почти никогда не сообщает оптимум NaCl или температуры, только
диапазоны роста. Поэтому в `notes` у организмов явно написано
«Topt estimated as midpoint of growth range». Для рамнолипидов все организмы
оказались мезофилами-аэробами, то есть тег условий пока слабо различает гены.
Это исправится, когда в базу войдут термофилы, галофилы и анаэробы.

---

## 6. Проверить теги условий

Условия хранятся в двух местах:

- `data/curated/organisms.tsv` — по организму: класс температуры, оптимум,
  диапазон, класс солёности, класс кислорода, **источник и уверенность по каждой оси**;
- `data/curated/meor_genes.tsv` — по гену: склейка трёх осей в
  `reservoir_conditions` + `conditions_confidence`.

Проверка источника для конкретного организма:

```powershell
python scripts/conditions/inspect_organism.py "Bacillus subtilis"
```

Скрипт показывает сырые наблюдения BacDive, из которых получен класс.

Ручная проверка в браузере: BacDive, https://bacdive.dsmz.de/ — поиск по
названию организма. Колонка `n_species_records` в `organisms.tsv` показывает,
по скольким штаммам агрегировано.

Правила классификации (что считается галофилом, какие границы температуры)
записаны в одном месте — `config/conditions.yaml`. Если правило изменить,
все теги пересчитываются одной командой.

---

## 7. Полный прогон с нуля

```powershell
# 1. Рамнолипиды
python scripts/pilot_rhamnolipid/01_fetch_uniprot.py
python scripts/pilot_rhamnolipid/03_curate_references.py
python scripts/pilot_rhamnolipid/04_fetch_proteomes.py
python scripts/pilot_rhamnolipid/05_build_models.py
python scripts/pilot_rhamnolipid/06_validate.py
python scripts/pilot_rhamnolipid/07_diagnostics.py

# 2. Сурфактин
python scripts/family_surfactin/01_fetch_uniprot.py
python scripts/family_surfactin/02_triage.py
python scripts/family_surfactin/03_curate_references.py
python scripts/family_surfactin/04_fetch_proteomes.py
python scripts/family_surfactin/04b_fetch_extra_proteomes.py
python scripts/family_surfactin/05_build_models.py
python scripts/family_surfactin/06_validate.py
python scripts/family_surfactin/07_calibrate.py
python scripts/family_surfactin/08_gcm_demo.py

# 3. Мастер-таблица и условия
python scripts/curated/build_master.py
python scripts/conditions/annotate_organisms.py
python scripts/conditions/apply_to_master.py

# 4. Аудит провенанса
python scripts/verify/verify_uniprot.py
```

Все данные берутся из открытых источников: UniProt (CC BY 4.0) и BacDive.
CARD (CC BY-NC-SA 4.0) и KEGG (проприетарная) не используются.

---

## 8. Где что лежит

| Путь | Что это |
|---|---|
| `data/curated/meor_genes.tsv` | мастер-таблица, 87 строк, 19 колонок |
| `data/curated/rhamnolipid_genes.tsv` | семейная таблица рамнолипидов |
| `data/curated/surfactin_genes.tsv` | семейная таблица сурфактина + провенанс UniProt |
| `data/curated/organisms.tsv` | условия по организмам с источниками |
| `data/curated/sequence_provenance.tsv` | аудит 27 последовательностей рамнолипидов |
| `data/curated/*_cutoffs.tsv` | пороги детекции |
| `models/pdm/*.hmm` | HMM-модели (3 рамнолипидных + 4 сурфактиновых) |
| `reports/*.md` | отчёты по каждому шагу |
| `config/conditions.yaml` | правила классификации условий |
| `docs/PLAN-MEOR-GeneDB.md` | полный план проекта |
