# Boltzmann equation solver

Решатель кинетического уравнения Больцмана в геометрии 1D3V.

Проект написан на C++20 и использует Armadillo для линейной алгебры. На Windows
поддерживаются два численных backend:

- Armadillo + Intel oneMKL;
- Armadillo без MKL, со встроенными реализациями Armadillo.

Сборка без Armadillo пока не поддерживается: типы Armadillo используются в
публичных заголовках и исходном коде проекта.

## Требования для Windows

- Visual Studio Build Tools с компонентом **Desktop development with C++**;
- CMake 3.18 или новее;
- заголовки [Armadillo](https://arma.sourceforge.net/download.html);
- Intel oneMKL — только для сборки с MKL.

В примерах ниже предполагается, что заголовки Armadillo находятся в
`C:/libs/armadillo-15.2.6/include`. Замените этот путь на свой.

## Armadillo + Intel oneMKL

Установите Intel oneAPI Base Toolkit либо отдельный development-пакет oneMKL.
Путь `MKL_DIR` должен указывать на каталог, содержащий `MKLConfig.cmake`.

Пример конфигурации для oneMKL 2025.3 и Visual Studio x64:

```powershell
cmake -S . -B build-mkl -A x64 `
  -DARMADILLO_INCLUDE_DIR="C:/libs/armadillo-15.2.6/include" `
  -DBOLTZMANN_USE_MKL=ON `
  -DMKL_DIR="C:/Program Files (x86)/Intel/oneAPI/mkl/2025.3/lib/cmake/mkl" `
  -DBUILD_TESTING=ON

cmake --build build-mkl --config Release --parallel
ctest --test-dir build-mkl -C Release --output-on-failure
```

Для просмотра версии загруженного MKL runtime и фактического количества
потоков GEMM запустите тест в подробном режиме:

```powershell
ctest --test-dir build-mkl -C Release -V
```

В строке `MKL_VERBOSE DGEMM(...)` поле `NThr` показывает число потоков,
выбранное для конкретного вызова GEMM. Например, `NThr:6` означает шесть
потоков.

Количество потоков MKL можно ограничить переменной окружения:

```powershell
$env:MKL_NUM_THREADS = "1"
ctest --test-dir build-mkl -C Release -V
```

Параметр `cmake --build ... --parallel` влияет только на параллельность сборки
и не управляет потоками MKL.

Рекомендуется запускать MKL-тест через CTest: конфигурация теста добавляет в
`PATH` каталог DLL выбранной версии oneMKL. При прямом запуске `.exe` Windows
может загрузить другую установленную версию MKL из системного `PATH`.

## Armadillo без MKL

В этом режиме внешние BLAS и LAPACK отключены. Для матричных операций
используются внутренние реализации Armadillo, поэтому установка oneMKL не
нужна.

```powershell
cmake -S . -B build-armadillo -A x64 `
  -DARMADILLO_INCLUDE_DIR="C:/libs/armadillo-15.2.6/include" `
  -DBOLTZMANN_USE_MKL=OFF `
  -DBUILD_TESTING=ON

cmake --build build-armadillo --config Release --parallel
ctest --test-dir build-armadillo -C Release --output-on-failure
```

Тест должен вывести:

```text
Numerical backend: Armadillo internal fallback
External BLAS/LAPACK: disabled
```

## Дополнительные опции

Приложения можно исключить из сборки:

```powershell
-DBOLTZMANN_BUILD_APPS=OFF
```

Тесты можно отключить:

```powershell
-DBUILD_TESTING=OFF
```

Исполняемые файлы при сборке `Release` находятся в подкаталогах:

```text
<build-dir>/src/apps/simple_transport/Release/
<build-dir>/src/apps/one_grid_solver/Release/
<build-dir>/src/tests/mkl_test/Release/
```

## Базовое профилирование

В проекте есть простое встроенное профилирование крупных вычислительных участков
с помощью макроса `LOG_DURATION`. По умолчанию оно отключено и не добавляет
таймеры или вывод в обычную сборку.

Для профильной сборки создайте отдельный build-каталог и включите опцию
`BOLTZMANN_ENABLE_PROFILING`:

```powershell
cmake -S . -B build-profile -A x64 `
  -DARMADILLO_INCLUDE_DIR="C:/libs/armadillo-15.2.6/include" `
  -DBOLTZMANN_USE_MKL=ON `
  -DBOLTZMANN_ENABLE_PROFILING=ON

cmake --build build-profile --config Release --parallel
```

После запуска приложения измерения выводятся в стандартный поток ошибок в
миллисекундах:

```text
CollisionIntegralGEMM: 27 ms
ComputeCollisionsIntegral: 36 ms
RungeKutta2_ElasticCollisons: 72 ms
```

В PowerShell профиль можно сохранить в отдельный файл:

```powershell
& .\build-profile\src\apps\one_grid_solver\Release\Boltzmann_one_grid_correct_coll_step.exe `
  2> profile.log
```

Это профилирование предназначено для базовой оценки времени крупных функций.
Таймеры могут быть вложенными, поэтому их значения нельзя складывать: время
внутренней функции уже входит во время внешней. Для детального анализа отдельных
строк, cache misses и вызовов внутри BLAS следует использовать sampling-профайлер.

Чтобы снова отключить встроенные таймеры, сконфигурируйте сборку без этой опции
или явно передайте `-DBOLTZMANN_ENABLE_PROFILING=OFF`.

## Возможные ошибки

Если CMake не находит Armadillo, проверьте, что файл
`<ARMADILLO_INCLUDE_DIR>/armadillo` существует.

Если CMake не находит MKL, передайте точный путь к `MKLConfig.cmake` через
`MKL_DIR` или запустите конфигурацию из Intel oneAPI command prompt:

```text
-DMKL_DIR=<MKLROOT>/lib/cmake/mkl
```

Для разных вариантов backend используйте разные build-каталоги. Это исключает
смешивание значений из CMake cache.

## Построение графиков результатов

Для построения графиков необходимы Python 3, NumPy, Pandas и Matplotlib:

```powershell
python -m pip install numpy pandas matplotlib
```

Скрипт автоматически выбирает последний полностью завершённый каталог запуска
в `results/one_grid_solver`, строит временные зависимости и эволюцию сечения
`vx-vy` при `vz = 0`. Для distribution и относительной ошибки создаются
отдельные изображения с девятью равномерно выбранными моментами времени:

```powershell
python scripts/plot_results.py
```

Выбрать конкретный запуск можно явно:

```powershell
python scripts/plot_results.py `
  --run "results/one_grid_solver/run_2026-07-18_120441"
```

Чтобы одновременно открыть интерактивные окна Matplotlib:

```powershell
python scripts/plot_results.py --show
```

PNG-файлы сохраняются в `<run-directory>/plots`.

Для evolution-графиков доступны режимы, аналогичные MATLAB `shading flat` и
`shading interp`. Они не изменяют сохранённые расчётные данные:

```powershell
python scripts/plot_results.py --distribution-shading flat
python scripts/plot_results.py --distribution-shading interp
```

По умолчанию для distribution используется контрастная цветовая карта `turbo`.
Можно выбрать более спокойную перцептивно равномерную карту:

```powershell
python scripts/plot_results.py --distribution-cmap inferno
python scripts/plot_results.py --distribution-cmap plasma
python scripts/plot_results.py --distribution-cmap viridis
```

Для distribution можно переключаться между логарифмической и линейной шкалой:

```powershell
python scripts/plot_results.py --distribution-scale log
python scripts/plot_results.py --distribution-scale linear
```

Shading для relative error регулируется отдельно:

```powershell
python scripts/plot_results.py --relative-error-shading flat
python scripts/plot_results.py --relative-error-shading interp
```
