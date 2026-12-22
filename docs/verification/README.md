# Как воспроизвести проверки

В штатном окружении:
```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j4
ctest --test-dir build --output-on-failure
bash scripts/run_all.sh
python3 scripts/check_exam.py
```

В проверочном контейнере не было cmake/ctest. Компиляция была выполнена
из всех src/**/*.cpp и apps/main.cpp с include-директориями модулей,
GCC 14.2, -std=c++17 -O3 -DNDEBUG -Wall -Wextra -Wpedantic и
тремя макросами версии, которые обычно задаются CMake.
Все 18 тестовых команд из tests/CMakeLists.txt запущены напрямую
(лог test-results.txt). Для Python использовались обычные assert,
без -O. После добавления теста взвешенной энергии exam_contract.py
запущен повторно успешно.

check-exam.txt: локальная проверка структуры и численных результатов.
results/table.csv: только завершённые канонические расчёты (и два
интервала ошибок одного комбинированного профиля переноса).
results/failures.csv: дополнительные экспериментальные отказы.
results/compare/controls.csv: результаты 40 численных допусков.
results/compare/machine.txt: фактическая машина новой серии.
