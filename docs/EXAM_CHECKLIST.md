# Сверка с обязательными пунктами zachet.pdf

Локальная проверка по исходному чек-листу, а не результат веб-сервиса преподавателя.
Обязательные пункты 1–8 разобраны ниже. Численные допуски 40/40;
обязательные CHECK-маркеры 29/29. Не выдаём неизвестное за принятое преподавателем.

| Пункт | Результат и доказательство |
|---|---|
| 1.1 README | Есть README.md: участники, команды сборки и запуска. Реальный вклад проверяется историей. |
| 1.2 Сборка | CMakeLists.txt, C++17, Debug/Release, предупреждения. Прямая сборка GCC успешно; CMake/CTest на этой машине недоступны. |
| 1.3 Вход | IO::loadExam, src/io/src/ExamConfig.cpp:152; проверены ошибки ввода с номером строки. |
| 1.4 Одна команда | scripts/run_all.sh: вся серия и постобработка фактически выполнены. |
| 1.5 Кластер | scripts/cluster/submit.sh, calculate.sbatch; директивы #SBATCH, загрузка модулей, сборка. Новый расчёт на Slurm не запускался. |
| 1.6 Обработка | scripts/postprocess.py, scripts/cluster/submit.sh (afterok). Полная локальная обработка выполнена. |
| 1.7 Таблица | results/table.csv: 368 строк, обязательные поля и три дополнительные колонки (стартовый CFL, шаги, переходы Роу). |
| 1.8 Тесты | 18/18 эквивалентных команд CTest успешно; tests/exact_riemann.cpp, tests/exam_contract.py. |
| 2.1, 2.2 | Классические и TVD-схемы, все требуемые строки и соответствующие маркеры. |
| 2.3 | Четыре порога порядка на гладком решении выполнены. |
| 2.4 | TVD и рост TV у Лакса–Вендроффа подтверждены в controls.csv. |
| 2.5 | Профили переноса и convergence_lin_sine/adv_step/adv_sin2.png. Визуальная оценка на защите. |
| 3.1–3.3 | CrossScheme.cpp:26, 41, 69 — шаг, вязкость, энергия. Добавлен тест баланса полной энергии взвешенного варианта. |
| 3.4 | Все требуемые строки: Сод q0/q1/q2/q12 и Торо 3 q2/q12, N=200. Отказы Торо 3 q0 и Сод weighted/q0 — дополнительные варианты. |
| 4.1–4.6 | Точный, Роу, Ошер, HLL, HLLC, единый интерфейс; см. карту маркеров. |
| 4.7 | Роу Торо 2: HLL на нефизической грани по §17.10; Ошер Торо 3: стартовые пять шагов по §18. Все 30 обязательных комбинаций flux/test при N=100 присутствуют. |
| 5.1–5.9 | Все девять схем/компонентов, включая ENO/WENO, RK3, характеристические переменные и Мак-Кормак, проверены локально. |
| 5.10 | Scheme::stableDt и Scheme::solve; CFL, стартовый режим, подрезка до конечного времени. |
| 5.11 | makeBoundary, src/cfdtoolkit/src/CFDToolkit.cpp:57 и классы src/boundary. |
| 6.1 | Все семь схем на smooth при N=160; заданные пороги порядка пройдены. |
| 6.2 | Все семь схем на Сод N=200, общий рисунок sod_N200_all.png, ширины в sod_wave_widths.csv. |
| 6.3 | Все семь схем на Торо 1–5 при N=100 и 200. Поправка (22.7) и стартовый шаг Мак-Кормака устранили пропуски. |
| 6.4 | Все семь схем на Сод N=50,100,200,400,800. |
| 6.5 | cpu_s > 0, machine.txt описывает реальный локальный запуск. |
| 6.6 | work_precision_smooth.png и work_precision_sod.png. |
| 6.7 | conclusions.md генерируется из измерений, а не написан по эталонным числам. |
| 7.1, 7.2 | ENO/WENO: все требуемые ошибки и порядки выполнены, отчёты hw/eno3.pdf и hw/weno5.pdf актуализированы. |
| 7.3 | Семёнов: все требуемые допуски и hw/semenov.pdf. |
| 7.4 | Мак-Кормак: все требуемые допуски и hw/maccormack.pdf. |
| 8.1 | НЕ ЗАКРЫТ: личные конспекты каждого участника отсутствуют в предоставленном архиве. Положить собственные PDF в docs/konspekt/. |
| 8.2 | НЕ ПОДТВЕРЖДЁН: реальные коммиты участников проверяет преподаватель. Новые коммиты не приписаны студентам искусственно. |
| 8.3 | НЕ АВТОМАТИЗИРУЕТСЯ: устная защита и изменение кода при преподавателе. |

## Карта точных строк всех обязательных маркеров

Номера строк соответствуют текущей версии; для актуализации выполнить
python3 scripts/check_exam.py. Ссылки относительны корню репозитория.

| Маркер | Файл и строка |
|---|---|
| `ART_VISC` | [src/schemes/src/CrossScheme.cpp:41](../src/schemes/src/CrossScheme.cpp#L41) |
| `BOUNDARY` | [src/cfdtoolkit/src/CFDToolkit.cpp:57](../src/cfdtoolkit/src/CFDToolkit.cpp#L57) |
| `CFL_DT` | [src/schemes/src/Scheme.cpp:10](../src/schemes/src/Scheme.cpp#L10) |
| `CHAR_VARS` | [src/physics/src/EulerCharacteristics.cpp:14](../src/physics/src/EulerCharacteristics.cpp#L14) |
| `CROSS_ENERGY` | [src/schemes/src/CrossScheme.cpp:69](../src/schemes/src/CrossScheme.cpp#L69) |
| `CROSS_STEP` | [src/schemes/src/CrossScheme.cpp:26](../src/schemes/src/CrossScheme.cpp#L26) |
| `ENO3_RECON` | [src/schemes/src/Reconstruction.cpp:17](../src/schemes/src/Reconstruction.cpp#L17) |
| `ENTROPY_FIX` | [src/riemann/src/RoeRiemann.cpp:15](../src/riemann/src/RoeRiemann.cpp#L15) |
| `GKR_PREDICTOR` | [src/schemes/src/EulerSchemeInternal.cpp:52](../src/schemes/src/EulerSchemeInternal.cpp#L52) |
| `GODUNOV_STEP` | [src/schemes/src/GodunovScheme.cpp:4](../src/schemes/src/GodunovScheme.cpp#L4) |
| `INPUT_PARSE` | [src/io/src/ExamConfig.cpp:152](../src/io/src/ExamConfig.cpp#L152) |
| `KOLGAN_RECON` | [src/schemes/src/EulerSchemeInternal.cpp:13](../src/schemes/src/EulerSchemeInternal.cpp#L13) |
| `LIN_BW` | [src/schemes/src/ScalarScheme.cpp:52](../src/schemes/src/ScalarScheme.cpp#L52) |
| `LIN_LF` | [src/schemes/src/ScalarScheme.cpp:48](../src/schemes/src/ScalarScheme.cpp#L48) |
| `LIN_LW` | [src/schemes/src/ScalarScheme.cpp:50](../src/schemes/src/ScalarScheme.cpp#L50) |
| `LIN_UPWIND` | [src/schemes/src/ScalarScheme.cpp:46](../src/schemes/src/ScalarScheme.cpp#L46) |
| `MACCORMACK_STEP` | [src/schemes/src/MacCormackScheme.cpp:23](../src/schemes/src/MacCormackScheme.cpp#L23) |
| `MACCORMACK_VISC` | [src/schemes/src/MacCormackScheme.cpp:43](../src/schemes/src/MacCormackScheme.cpp#L43) |
| `RIEMANN_EXACT` | [src/riemann/src/ExactRiemann.cpp:49](../src/riemann/src/ExactRiemann.cpp#L49) |
| `RIEMANN_FACTORY` | [src/cfdtoolkit/src/CFDToolkit.cpp:72](../src/cfdtoolkit/src/CFDToolkit.cpp#L72) |
| `RIEMANN_HLL` | [src/riemann/src/HLLRiemann.cpp:6](../src/riemann/src/HLLRiemann.cpp#L6) |
| `RIEMANN_HLLC` | [src/riemann/src/HLLCRiemann.cpp:7](../src/riemann/src/HLLCRiemann.cpp#L7) |
| `RIEMANN_OSHER` | [src/riemann/src/OsherRiemann.cpp:6](../src/riemann/src/OsherRiemann.cpp#L6) |
| `RIEMANN_ROE` | [src/riemann/src/RoeRiemann.cpp:21](../src/riemann/src/RoeRiemann.cpp#L21) |
| `RK3_SSP` | [src/schemes/src/HighOrderScheme.cpp:77](../src/schemes/src/HighOrderScheme.cpp#L77) |
| `SEMENOV_LIMIT` | [src/schemes/src/SemenovReconstruction.cpp:12](../src/schemes/src/SemenovReconstruction.cpp#L12) |
| `TEST_CONSERVATION` | [tests/exam_contract.py:69](../tests/exam_contract.py#L69) |
| `TVD_LIMITER` | [src/schemes/src/ScalarScheme.cpp:19](../src/schemes/src/ScalarScheme.cpp#L19) |
| `WENO5_WEIGHTS` | [src/schemes/src/Reconstruction.cpp:28](../src/schemes/src/Reconstruction.cpp#L28) |

## Что осталось за пределами обязательной автопроверки

* 20 отказов в results/failures.csv: 2 чистых Роу (Торо 2), 7
  постоянных CFL Мак-Кормака на Торо 2, 7 вариантов Мак-Кормака без
  вязкости (включая чередование на Соде), 4 варианта креста без вязкости.
  Не выдумывались строки успеха. Известный дефект P-порядка Ошера на
  Торо 5 остаётся: расчёт завершён, L1=0.478158 — это не малый допуск.
* §9.1: дополнительные параметры INI разбираются в ExamConfig.cpp:198–262
  (формат вывода только CSV, произвольные многосоставные профили не
  заявлены). Не добавлен полный маркер INPUT_OPTIONS.
* §9.2: INPUT_VALIDATE, ExamConfig.cpp:172. §9.3: RUN_META, CFDToolkit.cpp:324.
* §9.4: сценарий jobs в scripts/run_exam.py:15 задаёт серию, но не
  одним внешним файлом параметров; маркер RUN_SERIES не заявлен.
* §10.1–10.2: saveCheckpoint, CFDToolkit.cpp:117; restoreCheckpoint,
  CFDToolkit.cpp:132; Writer::checkpoint, CFDToolkit.cpp:253.
  Старый формат текстовый, не бинарный; побитовое совпадение всех
  схем при перезапуске не верифицировано. Маркеры не добавлены.
* §10.3: ротации K контрольных снимков нет.
* §11–14: дополнительные Slurm-массивы, VTK/HDF5, анимация, полноценные
  профили perf, санитайзеры, CI, Doxygen, OpenMP/MPI и масштабирование
  не объявлены выполненными. Отдельная постобработка имеется (12.1),
  частичное инструментирование ENO/WENO — HighOrderScheme.cpp:78.
* §15.4: limitCell, HighOrderScheme.cpp:47 — поправка (22.7) с
  проверкой квадратурного состояния, но это не полноценная проверенная
  реализация Чжана–Шу без уменьшения шага. Маркер POSITIVITY не заявлен.
* §15.5: чистый flux=roe_nofix даёт эталонный отказ Торо 2;
  flux=roe_raw демонстрирует отказ даже с энтропийной поправкой.
  Корректная обязательная строка flux=roe явно использует защиту HLL.
* §15.1–15.3, 15.6–15.7: дополнительные FCT, Шу–Ошера, Вудворда–Колеллы,
  двумерные схемы и каверна из этой обязательной серии не заявлены.

В чате был предоставлен снимок страницы с прочерками в «Авто», поэтому
конкретную причину неизвестного внешнего отказа можно выяснить
только после запуска преподавательской автопроверки. Для показа кода
используйте точную карту выше; не добавлялись фиктивные маркеры.
