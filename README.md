# CFDToolkit — подготовка к зачёту

Участники (Б23-221): Сушков М. — структура и базовые интерфейсы;
Рубин Г. — численные решатели; Биткулов А. — автоматизация расчётов,
кластер и постобработка (распределение исходного §15).
Участие в последующих изменениях подтверждается реальными коммитами.

## Новый входной файл

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j4
build/cfdtoolkit run --input inputs/sod.ini
build/cfdtoolkit validate --input inputs/toro1.ini
```

Отладочная сборка: `cmake -S . -B build-debug -DCMAKE_BUILD_TYPE=Debug && cmake --build build-debug -j4`.
Тесты: `ctest --test-dir build --output-on-failure`.

Все параметры зачётного расчёта задаются одним INI; описание формата,
номера тестов, статус требований и изменения — в [docs/EXAM.md](docs/EXAM.md).
Старые JSON, комплект из шести CFG и CLI сохранены.

## Серия расчётов и обработка

Зачётные схемы: Г, ГК, ГКР, Семёнов, ENO-3, WENO-5, Мак-Кормак,
лагранжев крест (три формы энергии), скалярные классические и TVD-схемы.
Потоки: exact, roe, roe_nofix, roe_raw, osher, hll, hllc.
Вариант roe использует локальную защиту HLL по §17.10;
roe_raw и roe_nofix сохраняют чистое разложение Роу для сравнения.
Актуальный порядок расчётов, ограничения, изменения и чек-лист
см. [docs/EXAM_FIXES.md](docs/EXAM_FIXES.md) и
[docs/EXAM_CHECKLIST.md](docs/EXAM_CHECKLIST.md). Описание предыдущей версии
сохранено в [docs/EXAM_FINAL.md](docs/EXAM_FINAL.md).

```bash
bash scripts/run_all.sh
# проверить обязательные строки, допуски, файлы и маркеры локально
python3 scripts/check_exam.py
# отдельно обработка (требуется Python 3 и matplotlib)
python3 scripts/postprocess.py
# только ENO-3 и WENO-5
bash scripts/run_all.sh --high-order-only
# кластер: сборка Release на вычислительном узле, затем обработка afterok
bash scripts/cluster/submit.sh
```

При необходимости задайте переменные CFD_MODULES (модули компилятора/CMake)
и CFD_PYTHON_MODULES (Python с matplotlib) перед submit.sh; их конкретные
имена зависят от кластера. Численные расчёты выполняются в один поток.
Опциональные поля startup_cfl и startup_steps задают ограничение CFL
на первых принятых шагах. В сравнении решателей используется 0.2 на
первых пяти шагах, затем 0.8 (§17.12, §18). Для Мак-Кормака на Торо 2
применяется 0.05 на первых пяти шагах, затем 0.2; это документированное
отличие от постоянного шага в §23.17. Целевой и стартовый CFL и число
обращений Роу к HLL записываются в таблице дополнительных столбцов.
Сырые данные — results/raw/ (не в Git). Сводная таблица — results/table.csv,
диаграммы — results/compare/ и results/hw/. Неудачные расчёты — results/failures.csv. Конспекты — docs/konspekt/, отчёты — hw/.

---

## Исходная документация комплекса

# CFDToolkit

Компилируемый одномерный газодинамический комплекс на C++17. Схемы: Годунов, Годунов–Колган, Годунов–Колган–Родионов и лагранжев «крест» Неймана–Рихтмайера. Точные потоки Римана или HLL, условие CFL, анализ погрешностей, скрипты графиков и расчётных серий. Код содержит комментарии к численным формулам и маркеры зачёта. Архитектура описана в [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md).

## Сборка и тесты

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure
```

OpenMP (необязательно):

```bash
cmake -S . -B build-omp -DCMAKE_BUILD_TYPE=Release -DCFD_ENABLE_OPENMP=ON
cmake --build build-omp -j
ctest --test-dir build-omp --output-on-failure
```

Сборка без MPI и без внешних C++-библиотек. Компилятор GCC или Clang, CMake 3.16+. Python >=3.9 нужен для скриптов исследований, Matplotlib и NumPy — только для построения графиков.

## Пользовательский интерфейс

```bash
build/cfdtoolkit --help
build/cfdtoolkit cases
build/cfdtoolkit validate --config examples/sod.json
build/cfdtoolkit run --config examples/sod.json --output results/sod
build/cfdtoolkit run --case toro5 --scheme godunov --cells 400 --cfl 0.3 --output results/toro5
build/cfdtoolkit run --case smooth --scheme gkr --cells 800 --cfl 0.45 --output results/smooth
```

Команды доступны из корня репозитория. Результат включает `profile_final.csv`, `profile_t_*.csv` (для моментов вывода), `metrics.json` и `effective_config.json`.

Успешный запуск возвращает код 0, неверные входные данные и разрушение расчёта — код 1 и диагностическое сообщение на stderr. Для `gkr` необходимо `--integrator euler`, так как предиктор времени встроен в схему. Для `godunov`/`gk` поддерживается также `--integrator ssprk2`, но задания о первом порядке ГК проверяются с Euler.

## Серии расчётов

Скрипт поддерживает пять типов серий: `profiles` (15 запусков), `cfl` (540 запусков), `order` (150), `smooth` (63), `benchmark` (36). Параметры соответствуют `hw15a.pdf`. Для быстрого пробного запуска есть `--quick`.

```bash
python3 scripts/study.py count
python3 scripts/study.py profiles --binary build/cfdtoolkit --output study_results
python3 scripts/study.py smooth --quick --binary build/cfdtoolkit --output study_results
python3 scripts/study.py summarize --output study_results
python3 scripts/plot.py --input study_results --output study_plots
python3 scripts/diagrams.py --input study_results --output study_plots
python3 scripts/analyze.py --input study_results/results.csv --output study_results/analysis.md
```

Пример запуска только одной задачи:

```bash
python3 scripts/study.py cfl --binary build/cfdtoolkit --case toro1 --scheme gkr --quick --output study_results
```

CFL-серия может закономерно завершаться ошибками в неустойчивых конфигурациях. Это **результат эксперимента**, а не ошибка пакетного скрипта: неуспешные конфигурации получают `failure.txt` и статус `failed` в `results.csv`. Сценарии возвращают ненулевой код при наличии неудачных расчётов.

## Кластер SLURM

Соберите проект на вычислительном узле или в совместимом окружении. Пример пакетного запуска 24 независимых задач:

```bash
mkdir -p logs
sbatch --array=0-23%12 --export=ALL,CFD_STUDY=profiles,CFD_TASK_COUNT=24 cluster/submit.sbatch
```

Для другой серии замените `CFD_STUDY=profiles` на `cfl`, `order`, `smooth` или `benchmark`. Опции задаются стандартными `sbatch` и переменными окружения `CFD_BINARY`, `CFD_OUTPUT`; расчётный планировщик на кластере может требовать `--account`, `--partition`, `--time`. После завершения массива:

```bash
python3 scripts/study.py summarize --output study_results
python3 scripts/plot.py --input study_results --output study_plots
python3 scripts/diagrams.py --input study_results --output study_plots
python3 scripts/analyze.py --input study_results/results.csv --output study_results/analysis.md
```

Это **массив независимых задач**, не пространственное MPI-разбиение. OpenMP внутри задачи включается опцией CMake; `--threads` задаёт число потоков.

## Проверки и ограничения

[docs/VERIFICATION.md](docs/VERIFICATION.md) — эталоны, внешние источники, собственные результаты, методика повторного тестирования. [docs/REQUIREMENTS_AND_DECISIONS.md](docs/REQUIREMENTS_AND_DECISIONS.md) — накопительный журнал требований и принятых решений.

Численные данные `x` в файлах профилей соответствуют центрам ячеек; `rho_exact_average` — точная средняя по ячейке, вычисляемая 16-точечной квадратурой с разбиением по волнам. Схема сохраняет консервативные переменные. Недопустимые состояния прерывают расчёт. Время `compute_seconds` измерено только для повторных вычислительных шагов, без записи файлов. Новая схема `vnr` имеет свои лагранжевы ограничения; см. следующий раздел.

На текущем этапе не реализованы 2D, MPI-связанные подобласти, адаптивные сетки, HDF5/VTK, автоматическая причинная классификация артефактов и полный отчёт по У1–У5. Не следует выдавать прототип за промышленный многомерный CFD-пакет.

## Лагранжева схема «крест» Неймана–Рихтмайера

Четвёртая схема `vnr` использует подвижную лагранжеву сетку, скорости в узлах и термодинамические величины в ячейках. Она **не использует решатель Римана**. Применена искусственная вязкость с квадратичным членом Неймана–Рихтмайера и необязательным линейным членом. Схема интегрируется способом `cross` (эквивалентное для постоянного шага представление временно-разнесённого «креста» через предиктор/корректор скорости).

```bash
build/cfdtoolkit run --config examples/vnr_sod.json
build/cfdtoolkit run --case toro1 --scheme vnr --cells 200 --cfl 0.3 --visc-quadratic 2 --visc-linear 0.5 --output results/vnr
python3 scripts/study.py profiles --scheme vnr --binary build/cfdtoolkit --output study_results
```

В JSON: `scheme.type = "vnr"`, `scheme.viscosity_quadratic` (по умолчанию `2.0`), `scheme.viscosity_linear` (по умолчанию `0.0`); `time.integrator = "cross"`. При запуске через `--case ... --scheme vnr` интегратор выбирается автоматически. Поддержаны `outflow` (свободные крайние узлы), `reflect` (неподвижные крайние узлы) и `periodic` (согласованное периодическое движение крайних узлов).

Кроме `profile_final.csv` записываются `nodes_final.csv` и `nodes_t_*.csv` с текущими координатами и скоростями узлов. В расчёте сохраняется масса каждой ячейки, при отсутствии внешних воздействий в идеальном случае сохраняется полный импульс. **Полная энергия не гарантированно сохраняется точно** — это упрощённая схема с внутренней энергией и искусственной вязкостью; измеренная невязка приводится в тестах. При больших деформациях, выходе ударной волны за расчётную область и сильных столкновениях требуются отдельные исследования устойчивости и корректных граничных условий.

Полные формулы, распределение ответственности и оговорки приведены в [docs/VNR_SCHEME.md](docs/VNR_SCHEME.md). В серии для домашнего задания по схемам Годунова три первоначальные схемы сохранены по умолчанию; дополнительная схема запускается явно с `--scheme vnr`. Для SLURM можно указать `CFD_SCHEME=vnr` и соответствующий `CFD_TASK_COUNT=5` для серии `profiles`.
