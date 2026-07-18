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
