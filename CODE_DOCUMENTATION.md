# VLE Studio — документация по коду

Документ описывает устройство кодовой базы проекта VLE Studio: назначение модулей, механику работы функций и классов, форматы данных, взаимодействие C++/Qt и Python, работу с SQLite, подбор `k_ij`, тесты и CI.

Содержание:

1. [Общая картина](#1-общая-картина)
2. [Структура репозитория](#2-структура-репозитория)
3. [Сборка и окружение](#3-сборка-и-окружение)
4. [C++/Qt-слой](#4-c-qt-слой)
   - [4.1. `src/main.cpp`: типы и вспомогательные функции](#41-srcmaincpp-типы-и-вспомогательные-функции)
   - [4.2. Работа с базой данных и историей](#42-работа-с-базой-данных-и-историей)
   - [4.3. Экспорт диаграмм в CSV и загрузка диаграмм](#43-экспорт-диаграмм-в-csv-и-загрузка-диаграмм)
   - [4.4. Главное окно и `main()`](#44-главное-окно-и-main)
   - [4.5. `DiagramWidget`](#45-diagramwidget)
5. [Python-слой](#5-python-слой)
   - [5.1. `python/vle_calc.py`: константы и проверки](#51-pythonvle_calcconstants)
   - [5.2. `vle_calc.py`: построение фаз и расчёт равновесия](#52-vle_calcpy-построение-фаз-и-расчёт-равновесия)
   - [5.3. `vle_calc.py`: решатели bubble point](#53-vle_calcpy-решатели-bubble-point)
   - [5.4. `vle_calc.py`: азеотропы и публичные функции](#54-vle_calcpy-азеотропы-и-публичные-функции)
   - [5.5. `python/experimental_data.py`](#55-pythonexperimental_datapy)
   - [5.6. `python/vle_analysis.py`](#56-pythonvle_analysispy)
   - [5.7. `python/fit_kij_cli.py`](#57-pythonfit_kij_clipy)
6. [База данных SQLite](#6-база-данных-sqlite)
7. [Тесты](#7-тесты)
8. [CI и сборка](#8-ci-и-сборка)
9. [Сквозные сценарии](#9-сквозные-сценарии)
10. [Справочник функций](#10-справочник-функций)
11. [Точки расширения и подводные камни](#11-точки-расширения-и-подводные-камни)

---

## 1. Общая картина

VLE Studio — настольное приложение на C++17/Qt 6 Widgets для расчёта парожидкостного равновесия произвольных бинарных смесей. Компоненты задаются двумя способами: выбором из справочника SQLite (20 начальных веществ) или ручным вводом CAS-номеров. В Python CAS нормализуется через `chemicals.CAS_from_any`, а `ChemicalConstantsPackage.from_IDs` проверяет наличие данных в `thermo`.

Встроенные расчётные примеры:

- `ETHANOL_WATER` — этанол – вода;
- `ACETONE_CHLOROFORM` — ацетон – хлороформ;
- `AMMONIA_BUTANOL` — аммиак – 1-бутанол (только `PR`: для аммиака отсутствуют группы UNIFAC).

Для пользовательской пары Python формирует спецификацию `CAS:<cas1>|<cas2>`. `UNIFAC_PR` разрешается только при наличии групп Dortmund UNIFAC у обоих компонентов. Экспериментальные наборы и калиброванные `k_ij` есть не для всех пользовательских пар; без экспериментальных точек подбор `k_ij` невозможен.

Поддерживаются:

- модели `PR` (Peng–Robinson, φ–φ) и `UNIFAC_PR` (UNIFAC Dortmund + Peng–Robinson, γ–φ);
- режимы одной точки (`POINT`), диаграммы T–x–y (`TXY`) и P–x–y (`PXY`);
- поиск азеотропов;
- сравнение с экспериментальными данными и подбор параметра `k_ij`;
- сохранение точечных расчётов и диаграмм в SQLite, просмотр истории и экспорт в CSV.

Поток данных:

```text
Qt Widgets (C++17)
   │  ввод пользователя: смесь, модель, режим, T, P, x1, диапазоны, число точек
   ▼
main.cpp (лямбда кнопки «Рассчитать»)
   │  pybind11::embed — вызов Python-функции из vle_calc.py
   ▼
vle_calc.py (thermo: PRMIX / UNIFAC Dortmund, FlashVL, scipy)
   │  возвращает Python dict: списки float и вложенные dict/None
   ▼
C++ разбирает dict → QVector<double> / QPointF → DiagramWidget / QTableWidget
   │
   ├─ SQLite data/vle_history.db (QSqlDatabase): calculations, diagrams, diagram_points
   └─ CSV-файл (QFileDialog + QTextStream): история или диаграмма
```

Подбор `k_ij` вынесен в отдельный процесс Python, чтобы `multiprocessing` внутри `scipy.optimize.differential_evolution` одинаково работал в Windows и Linux:

```text
Кнопка «Подобрать k_ij» (C++/Qt, QProcess)
   └─ VLE_PYTHON_EXECUTABLE python/fit_kij_cli.py --mixture ... --model ... --output <tmp.json>
        └─ vle_analysis.py → fit_binary_interaction_parameter()
             ├─ differential_evolution(workers=2…4, updating="deferred")
             └─ minimize_scalar → лучший кандидат
   ◄─ JSON-файл: kij, point_count, MAD(T)/MAD(y1) до и после
        └─ QMessageBox: применить k_ij? → QHash «смесь|модель» в памяти
```

---

## 2. Структура репозитория

| Путь | Назначение |
|---|---|
| `CMakeLists.txt` | Сборка исполняемого файла `VLEStudio`, поиск Qt6/Python3/pybind11, макросы путей, `/utf-8` для MSVC |
| `src/main.cpp` | Всё Qt-приложение: главное окно, логика кнопок, SQLite, история, CSV, вызовы Python, запуск подбора `k_ij` |
| `src/diagram_widget.h/.cpp` | Виджет диаграммы на `QPainter` |
| `python/vle_calc.py` | Термодинамика: модели PR/UNIFAC_PR, flash, bubble point, диаграммы, азеотропы |
| `python/experimental_data.py` | Экспериментальные VLE-точки при атмосферном давлении |
| `python/vle_analysis.py` | Сравнение с экспериментом, метрики, параллельный подбор `k_ij`, графики |
| `python/fit_kij_cli.py` | CLI-обёртка подбора `k_ij` для запуска из Qt через `QProcess` |
| `tests/test_vle_calc.py` | Тесты расчётов, диаграмм, азеотропов, непрерывности ветвей |
| `tests/test_vle_analysis.py` | Тесты точек, азеотропов, точности, подбора `k_ij` |
| `.github/workflows/ci.yml` | CI: Python-тесты + сборка Qt-приложения на Ubuntu 24.04 |
| `data/` | Игнорируемая база `vle_history.db` (создаётся при запуске), графики/ресурсы |
| `README.md` | Пользовательская документация проекта |

---

## 3. Сборка и окружение

### `CMakeLists.txt`

- `cmake_minimum_required(VERSION 3.16)`, `project(VLEStudio VERSION 0.1 LANGUAGES CXX)`, C++17, `CMAKE_AUTOMOC ON`.
- `find_package(Qt6 REQUIRED COMPONENTS Widgets Sql)`.
- `find_package(Python3 REQUIRED COMPONENTS Interpreter Development)`.
- `find_package(pybind11 CONFIG REQUIRED)`.
- Исполняемый файл `VLEStudio`: `src/main.cpp`, `src/diagram_widget.cpp`, `src/diagram_widget.h`.
- Линковка: `Qt6::Widgets`, `Qt6::Sql`, `pybind11::embed`.
- Макросы компиляции:
  - `QT_NO_KEYWORDS`;
  - `VLE_SOURCE_DIR` — абсолютный путь к корню исходников (используется для поиска `python/`, `data/` и скрипта `fit_kij_cli.py`);
  - `VLE_PYTHON_SITE_PACKAGES` — путь к `site-packages` виртуального окружения: Windows `.venv/Lib/site-packages`, иначе `.venv/lib/python3.12/site-packages`;
  - `VLE_PYTHON_EXECUTABLE` — путь к интерпретатору из `Python3_EXECUTABLE`; используется для `QProcess` при подборе `k_ij`.
- Для MSVC добавляется `/utf-8`, иначе строковые литералы в UTF-8 без BOM читались бы в системной кодировке.

Важно: `Python3_EXECUTABLE` и `pybind11_DIR` должны указывать на `.venv` (при конфигурации в Windows это задавалось через `-DPython3_EXECUTABLE=...` и `-Dpybind11_DIR=.../.venv/Lib/site-packages/pybind11/share/cmake/pybind11`).

---

## 4. C++/Qt-слой

### 4.1. `src/main.cpp`: типы и вспомогательные функции

#### Структуры

**`CalculationResult`** — результат одного точечного расчёта:

- `mixture` (`ETHANOL_WATER`/`ACETONE_CHLOROFORM`, по умолчанию `ETHANOL_WATER`);
- `modelCode` (`PR`/`UNIFAC_PR`, по умолчанию `PR`), `model` (отображаемое имя модели);
- `temperature`, `pressure`;
- `feedEthanol`, `feedWater` — фактически доли компонента 1 и компонента 2 (имена исторические, см. примечание в разделе 6);
- `phaseCount`;
- `hasLiquid`, `liquidEthanol`, `liquidWater`;
- `hasVapor`, `vaporEthanol`, `vaporWater`;
- `hasVaporFraction`, `vaporFraction`.

**`DiagramResult`** — результат диаграммы:

- `kind` (`TXY`/`PXY`), `mixture`, `model` (код модели);
- `pressure` — для T–x–y, `temperature` — для P–x–y;
- параллельные массивы `QVector<double> x1`, `y1`, `values` (T для TXY, P для PXY);
- `hasAzeotrope`, `azeotropeX1`, `azeotropeValue` (T или P).

#### Функции отображаемых имён

Простые преобразователи кодов в русские подписи:

- `mixtureDisplayName(mixture)` используется для трёх встроенных кодов; для пользовательской пары в истории и результатах сохраняется динамическое имя `<компонент 1> – <компонент 2>`;
- `MixtureSelection::firstLabel()` формирует подпись оси и состава из родительного падежа встроенного вещества или названия компонента, полученного по CAS;
- `modelDisplayName(model)` → `"UNIFAC + Peng–Robinson (gamma–phi)"` / `"Peng–Robinson (phi–phi)"`;
- `diagramKindName(kind)` → `"P–x–y"` / `"T–x–y"`.

#### `SortableTableWidgetItem`

Наследник `QTableWidgetItem`, решающий проблему сортировки таблиц истории:

- хранит исходное значение `QVariant sortValue` и флаг `numeric`;
- `operator<`: если оба элемента числовые (`numeric == true`), сравнивает `toDouble()`; невалидные/`null` значения считаются меньшими; для нечисловых используется `QString::localeAwareCompare` (корректно для русского текста и отображаемых смесей/моделей).
- Применяется в `showHistory` и `showDiagramHistory`: текст может быть отформатирован («0,934», «—»), а сортировка идёт по реальному значению из БД.

### 4.2. Работа с базой данных и историей

#### `createDatabaseTable(QSqlDatabase &db)`

1. `CREATE TABLE IF NOT EXISTS calculations (...)` — базовая схема точечных расчётов (без `mixture`/`model_code`).
2. `CREATE TABLE IF NOT EXISTS diagrams (...)` — заголовки диаграмм.
3. `CREATE TABLE IF NOT EXISTS diagram_points (...)` — точки диаграмм.
4. Две миграции для старых баз:
   - `ALTER TABLE calculations ADD COLUMN mixture TEXT NOT NULL DEFAULT 'ETHANOL_WATER'`;
   - `ALTER TABLE calculations ADD COLUMN model_code TEXT NOT NULL DEFAULT 'PR'`.
   Ошибка «duplicate column name» при повторном запуске намеренно игнорируется (результат `QSqlQuery::exec` не проверяется).
5. Возвращает `false` только при ошибке одного из `CREATE TABLE`.

Полная схема и смысл полей — в разделе 6.

#### `saveCalculation(QSqlDatabase &db, const CalculationResult &result, QString &errorMessage)`

Вставляет строку в `calculations`:

- `model` — отображаемое имя модели, `model_code` — код, `mixture` — код смеси;
- `temperature_K`, `pressure_Pa`;
- `feed_ethanol`, `feed_water` — доли компонентов 1 и 2;
- `phase_count`;
- если `hasLiquid` — `liquid_ethanol`/`liquid_water`, иначе `NULL`;
- если `hasVapor` — `vapor_ethanol`/`vapor_water`, иначе `NULL`;
- если `hasVaporFraction` — `vapor_fraction`, иначе `NULL`.

При ошибке заполняет `errorMessage` текстом `lastError().text()` и возвращает `false`. Транзакция не используется (одна вставка).

#### `saveDiagram(QSqlDatabase &db, const DiagramResult &result, QString &errorMessage)`

Сохраняет диаграмму атомарно:

1. `db.transaction()`; при ошибке — `errorMessage` и `false`.
2. `INSERT INTO diagrams`:
   - `kind`, `mixture`, `model` (код модели), `point_count = x1.size()`;
   - `pressure_Pa` заполняется только для `TXY`, `temperature_K` — только для `PXY` (иначе `NULL`);
   - если `hasAzeotrope`: `azeotrope_x1` и `azeotrope_temperature_K` (для TXY) или `azeotrope_pressure_Pa` (для PXY); иначе все три `NULL`.
3. `diagramId = query.lastInsertId().toInt()`.
4. В цикле вставляет каждую точку в `diagram_points`: `diagram_id`, `x1`, `y1`, `temperature_K` (только TXY) / `pressure_Pa` (только PXY).
5. Любая ошибка → `db.rollback()`, `errorMessage`, `false`.
6. `db.commit()`; ошибка коммита → `rollback` и `false`.

#### `displayDatabaseValue(const QVariant &value, int decimals = 5)`

- Невалидное или `NULL` значение → `"Не определено"`.
- Если значение приводится к `double` (`toDouble(&ok)`) — форматирует с фиксированным числом знаков (`QString::number(number, 'f', decimals)`).
- Иначе возвращает `toString()` (для строковых полей).

Используется в окне подробностей точечного расчёта: T — 2 знака, P — 0, доли — 5.

#### `showCalculationDetails(QSqlDatabase &db, int calculationId, QWidget *parent)`

- Запрашивает строку `calculations` по `id` (13 исходных полей + `mixture` как 14-й столбец).
- По коду смеси выбирает подписи компонентов (`firstComponentName`/`secondComponentName`), чтобы для ацетон–хлороформа не выводились «этанол/вода».
- Формирует многострочный текст: ID, дата, смесь, модель, T/P, исходный состав, число фаз, жидкая фаза (или «отсутствует»), паровая фаза, доля пара (или «не определена»).
- Показывает модальный `QDialog` (450×500) с `QLabel` (выделяемый текст, перенос по словам) и кнопкой «Закрыть».

#### `selectedCalculationId(QTableWidget *table)`

Возвращает `id` из первого столбца текущей строки таблицы или `-1`, если строка не выбрана / элемент отсутствует / значение не целое. Используется кнопками «Подробности» и «Удалить запись» в окне истории расчётов.

#### `exportHistoryToCsv(QSqlDatabase &db, QWidget *parent)`

- `QFileDialog::getSaveFileName` с именем по умолчанию `~/vle_history.csv`; при необходимости добавляет `.csv`.
- Выбирает все строки `calculations` (`ORDER BY id`): 14 полей, включая `mixture`.
- Открывает файл `WriteOnly | Text`, `QTextStream` в UTF-8, пишет BOM `QChar(0xFEFF)` для Excel.
- Заголовки: `ID; Дата; Смесь; Модель; Температура, K; Давление, Pa; Компонент 1 (исходный); Компонент 2 (исходный); Количество фаз; Компонент 1 (жидкость); Компонент 2 (жидкость); Компонент 1 (пар); Компонент 2 (пар); Доля пара`.
- `writeCsvRow` экранирует каждое поле: заключает в кавычки, удваивает внутренние кавычки, разделитель `;`.
- Для столбца `mixture` (индекс 2) подставляет `mixtureDisplayName`; `NULL` → пустая строка.
- Сообщения об ошибках/успехе через `QMessageBox`.

#### `showHistory(QSqlDatabase &db, QWidget *parent)`

Диалог «История расчётов» (1250×550):

- `QTableWidget` с 14 столбцами (`ID, Дата, Смесь, Модель, T, P, Комп. 1/2 …`), только чтение, выбор строки, сортировка включается после заполнения;
- SQL: `SELECT id, created_at, mixture, model, temperature_K, pressure_Pa, feed_ethanol, feed_water, phase_count, liquid_ethanol, liquid_water, vapor_ethanol, vapor_water, vapor_fraction FROM calculations ORDER BY id DESC`;
- `mixture` отображается через `mixtureDisplayName`, `NULL` → «—»;
- числовые столбцы: `0` и `4…13`; элементы — `SortableTableWidgetItem`;
- кнопки:
  - **Подробности** (и двойной клик по строке) → `showCalculationDetails`;
  - **Удалить запись** → подтверждение, `DELETE FROM calculations WHERE id = :id`, удаление строки таблицы, информационное сообщение;
  - **Экспорт в CSV** → `exportHistoryToCsv`;
  - **Закрыть** → `QDialog::accept`.

### 4.3. Экспорт диаграмм в CSV и загрузка диаграмм

#### `writeDiagramCsv(const QString &fileName, const DiagramResult &diagram, QString &errorMessage)`

Формат файла (UTF-8 с BOM, разделитель `;`):

1. Первая строка — закавыченный комментарий с метаданными:
   `"# Смесь: <имя>; модель: <имя>; вид: <T–x–y|P–x–y>; давление, Pa: ... или температура, K: ...; азеотроп x1: ...; азеотроп T/P: ..."`.
2. Заголовок: `"x1";"y1";"Температура, K"` (для TXY) или `"Давление, Pa"` (для PXY).
3. По одной строке на точку: `x1` и `y1` с 6 знаками после точки; значение — 3 знака для температуры, 1 знак для давления.

При ошибке открытия файла возвращает `false` и `errorMessage`. Используется и для текущей диаграммы, и для диаграмм из истории.

#### `exportDiagramToCsv(const DiagramResult &diagram, QWidget *parent)`

- Имя по умолчанию: `~/vle_<kind в нижнем регистре>_<mixture в нижнем регистре>.csv`.
- Диалог сохранения → проверка расширения `.csv` → `writeDiagramCsv` → сообщения об ошибке/успехе.

#### `loadDiagram(QSqlDatabase &db, int diagramId, DiagramResult &diagram, QString &errorMessage)`

- Выбирает заголовок из `diagrams`: `kind, mixture, model, pressure_Pa, temperature_K, azeotrope_x1, azeotrope_temperature_K, azeotrope_pressure_Pa`.
- Заполняет `DiagramResult`: `kind`, `mixture`, `model` (код), `pressure`, `temperature`; если `azeotrope_x1` не `NULL`, ставит `hasAzeotrope` и выбирает значение азеотропа по `kind`.
- Выбирает точки из `diagram_points WHERE diagram_id = :id ORDER BY id`: `x1, y1, temperature_K, pressure_Pa`; в `values` пишет `temperature_K` для TXY или `pressure_Pa` для PXY.
- Возвращает `false` с текстом ошибки, если запрос/чтение заголовка не удалось (отсутствие строки также даёт ошибку).

#### `showDiagramDetails(QSqlDatabase &db, int diagramId, QWidget *parent)`

Загружает диаграмму через `loadDiagram` и показывает диалог (450×400): ID, вид, смесь, модель, давление (TXY) или температура (PXY), число точек, азеотроп (координаты) или «Азеотропная точка не найдена», первая и последняя точка (`x1`, `y1`).

#### `showDiagramHistory(QSqlDatabase &db, QWidget *parent)`

Диалог «История диаграмм» (1150×500):

- 11 столбцов: `ID, Дата, Вид, Смесь, Модель, P, T, Точек, Азеотроп x1, Азеотроп T, Азеотроп P`;
- запрос `SELECT ... FROM diagrams ORDER BY id DESC`;
- преобразование кодов: `kind → diagramKindName`, `mixture → mixtureDisplayName`, `model → modelDisplayName`; `azeotrope_x1` и азеотропные T/P форматируются с 5 знаками; `NULL → «—»`;
- числовые столбцы: `0` и `5…10`; сортировка включается после заполнения;
- локальная лямбда `selectedId()` читает `id` из первого столбца текущей строки;
- кнопки:
  - **Подробности** / двойной клик → `showDiagramDetails`;
  - **Экспорт в CSV** → `loadDiagram` + `exportDiagramToCsv`;
  - **Удалить запись** → подтверждение; сначала `DELETE FROM diagram_points WHERE diagram_id = :id`, затем `DELETE FROM diagrams WHERE id = :id`; удаление строки таблицы. Внешние ключи в SQLite не включены, поэтому дочерние точки удаляются вручную;
  - **Закрыть**.

### 4.4. Главное окно и `main()`

#### Инициализация в `main()`

1. `py::scoped_interpreter guard{}` создаётся **до** `QApplication app(argc, argv);` — порядок важен: интерпретатор Python инициализируется раньше Qt и живёт до конца работы приложения.
2. В `try`:
   - `sys = py::module_::import("sys")`;
   - `sys.attr("path").attr("insert")(0, VLE_SOURCE_DIR "/python")`;
   - `sys.attr("path").attr("insert")(0, VLE_PYTHON_SITE_PACKAGES)`;
   - `calc = py::module_::import("vle_calc")`.
3. Папка данных: `VLE_SOURCE_DIR "/data"`, создаётся `QDir().mkpath`; ошибка → `QMessageBox::critical` и `return 1`.
4. SQLite: `QSqlDatabase::addDatabase("QSQLITE")`, файл `data/vle_history.db`, `db.open()`; ошибка → сообщение и `return 1`; `createDatabaseTable(db)` при ошибке → сообщение и `return 1`.
5. Создаётся главное окно `QWidget window` (заголовок «VLE Studio — фазовое равновесие», размер 800×650), `QScrollArea` с `widgetResizable(true)` и обоими скроллбарами по мере необходимости, внутри — `contentWidget` с `QVBoxLayout`.
6. После построения UI вызывается `window.show()` и `app.exec()`.
7. Внешний `catch (const std::exception &error)` показывает `QMessageBox::critical("Критическая ошибка", ...)` и возвращает `1`.

#### Элементы управления и значения по умолчанию

| Элемент | Диапазон / значения | По умолчанию |
|---|---|---|
| `listModeRadio` / `casModeRadio` | Выбор двух веществ из SQLite-справочника (20 записей) или ручной ввод CAS-номеров | Выбор из списка |
| `substance1Combo` / `substance2Combo` | Вещества с названием и CAS-номером | Этанол / вода |
| `cas1Edit` / `cas2Edit` | CAS-номера двух компонентов; проверяются через Python/`thermo` | Пусто |
| `calculationTypeCombo` | `Одна точка равновесия` (`POINT`), `Диаграмма T–x–y` (`TXY`), `Диаграмма P–x–y` (`PXY`) | `POINT` |
| `modelCombo` | `Peng–Robinson (phi–phi)` (`PR`), `UNIFAC + Peng–Robinson (gamma–phi)` (`UNIFAC_PR`) | `PR` |
| `temperature` | 200…800 K, 2 знака, суффикс ` K` | 350.0 |
| `pressure` | 1000…10 000 000 Pa, 0 знаков, суффикс ` Pa` | 101325 |
| `composition` | 0.001…0.999, 3 знака, шаг 0.05 | 0.5 |
| `temperatureMin` / `temperatureMax` | 200…800 K | 300.0 / 450.0 |
| `pressureMin` / `pressureMax` | 1000…10 000 000 Pa | 10 000 / 250 000 |
| `pointCount` | 10…200 | 101 |

Поля формы добавляются в `QFormLayout`: смесь, тип расчёта, модель, `temperatureLabel/temperature`, `pressureLabel/pressure`, `compositionLabel/composition`, `temperatureMin/Max`, `pressureMin/Max`, `pointCount`. Поля диапазонов и количества точек изначально скрыты.

Кнопки: «Рассчитать», «Сохранить расчёт», «Экспорт диаграммы в CSV» (изначально disabled), «История расчётов», «История диаграмм», «Подобрать k_ij» (с всплывающей подсказкой). Под ними — `fitStatusLabel` («k_ij: значение по умолчанию») и `resultLabel` («Результат расчёта появится здесь.»). Ниже — группа «Диаграмма фазового равновесия» с `DiagramWidget` (минимальная высота 350), подписью «Расчётные точки диаграммы» и `QTableWidget resultTable` (скрыты в режиме одной точки).

#### Состояние окна

- `CalculationResult lastResult; bool hasCalculation = false;`
- `DiagramResult lastDiagram; bool hasDiagram = false;`
- `QHash<QString, double> fittedKijValues;` — подобранные из интерфейса значения `k_ij` с ключом `"<mixture>|<model>"`; хранятся только в памяти на время сеанса (в БД не записываются).

#### Лямбда `updateFitStatus()`

- Берёт текущие коды смеси и модели, строит ключ `mixture + "|" + model`.
- Если ключ есть в `fittedKijValues`: `fitStatusLabel` = `k_ij (подобран): <значение с 5 знаками>`.
- Иначе: `k_ij: значение по умолчанию`.

Подключена к `modelCombo::currentIndexChanged`, а также вызывается внутри `updateCalculationInterface()` и после завершения подбора.

#### Лямбда `updateCalculationInterface()`

Вызывается при смене типа расчёта, смеси и при старте. Делает:

- определяет режим расчёта и текущую пару компонентов;
- в режиме списка читает CAS, названия, родительные формы и флаг UNIFAC из SQLite-справочника;
- в режиме ручного ввода вызывает `resolve_component` для каждого CAS, проверяет существование вещества в `thermo`, получает канонический CAS, имя и доступность групп UNIFAC;
- формирует `MixtureSelection` со спецификацией `CAS:<cas1>|<cas2>` и отображаемым названием смеси;
- отключает `UNIFAC_PR`, если группы UNIFAC отсутствуют хотя бы у одного компонента; в режиме CAS модель не включается до успешной проверки обоих номеров;
- видимость полей:
  - `temperature` — в `POINT` и `PXY`;
  - `pressure` — в `POINT` и `TXY`;
  - `composition` — только в `POINT`;
  - `temperatureMin/Max` — только в `TXY`;
  - `pressureMin/Max` — только в `PXY`;
  - `pointCount` — во всех режимах, кроме `POINT`;
- `modelCombo` и `calculateButton` всегда включены;
- для `TXY`: `setAxisLabels(axisX, "Температура, K", temperatureMin, temperatureMax)` и `clearDiagram("Параметры диаграммы T–x–y заданы.\nНажмите «Рассчитать».")`; для `PXY` аналогично с `"Давление, Pa"` и `pressureMin/Max`; для `POINT` — сообщение о режиме одной точки;
- `diagramWidget->setAzeotrope(0, 0, false)`;
- `tableLabel`/`resultTable` видны только вне `POINT`; таблица очищается (0 строк/столбцов);
- `exportDiagramButton` выключается; `hasCalculation = false; hasDiagram = false;`;
- `resultLabel` сбрасывается на «Результат расчёта появится здесь.»;
- вызывает `updateFitStatus()`.

#### Лямбда `updateAxisRange()`

Вызывается при изменении `temperatureMin/Max` и `pressureMin/Max`. Если `hasDiagram == false`, ничего не делает. Иначе обновляет подписи/диапазон осей у `DiagramWidget` по текущим значениям полей и типу `lastDiagram.kind` — **не сбрасывая** уже построенную диаграмму (позволяет менять масштаб осей без пересчёта). Диапазон осей задаёт пользователь; автоматического изменения полей диапазонов после расчёта нет.

#### Обработчик кнопки «Рассчитать»

1. Читает `selectedMixture`, `selectedMode`, `selectedModel`; формирует `fitKey = selectedMixture + "|" + selectedModel`, `hasCustomKij`, `customKij` из `fittedKijValues`.
2. Проверяет диапазоны:
   - `TXY` и `temperatureMin >= temperatureMax` → `QMessageBox::warning` и выход;
   - `PXY` и `pressureMin >= pressureMax` → предупреждение и выход.
   Также проверяется несовместимая комбинация `AMMONIA_BUTANOL` + `UNIFAC_PR` (предупреждение «Модель недоступна», выход).
3. В `try`:
   - ставит курсор ожидания `QApplication::setOverrideCursor(Qt::WaitCursor)`;
   - **Режим POINT**:
     - `firstComponent`, `secondComponent` для подписей;
     - вызывает `calc.attr("calculate_point")(temperature->value(), pressure->value(), composition->value(), mixtureStd, modelStd)`; при наличии подобранного `k_ij` добавляется седьмой аргумент `customKij`;
     - разбирает `py::dict`:
       - `temperature_K`, `pressure_Pa` → `py::float_().cast<double>()`;
       - `phase_count` → `py::int_().cast<int>()`;
       - `feed` (список [компонент 1, компонент 2]) → `feedEthanol`, `feedWater`;
       - `liquid`/`vapor`: если не `None`, список из двух чисел → `hasLiquid`/`hasVapor` и доли;
       - `vapor_fraction`: если не `None`, `hasVaporFraction` и значение;
     - заполняет `lastResult` (`mixture`, `modelCode`, `model` = отображаемое имя);
     - `hasCalculation = true`;
     - формирует `output`: смесь, модель, при наличии подобранного `k_ij` строка `k_ij (подобран): ...`, температура (2 знака), давление (0), исходный состав (4 знака), количество фаз, жидкая фаза (5 знаков), паровая фаза (5), доля пара (5);
     - `resultLabel->setText(output)`;
     - `hasDiagram = false; exportDiagramButton->setEnabled(false);`
     - `diagramWidget->clearDiagram("Расчёт одной точки выполнен.\nДля построения T–x–y или P–x–y выберите соответствующий режим.")`, `setAzeotrope(0,0,false)`;
     - очищает `resultTable`.
   - **Режимы TXY/PXY**:
     - вызывает `calculate_txy(temperatureMin, temperatureMax, pressure, pointCount, mixtureStd, modelStd[, customKij])` или `calculate_pxy(temperature, pressureMin, pressureMax, pointCount, mixtureStd, modelStd[, customKij])`;
     - читает списки `x1`, `y1`, `values` (`temperature_K` для TXY, `pressure_Pa` для PXY);
     - заполняет `lastDiagram` (`kind`, `mixture`, `model`, `pressure` для TXY / `temperature` для PXY);
     - строит `liquidCurve` из точек `QPointF(x, value)` и `vaporCurve` из `QPointF(y, value)`;
     - разбирает `azeotrope`: если не `None`, `py::dict` → `hasAzeotrope = true`, `azeotropeX1`, `azeotropeValue` по ключу `temperature_K`/`pressure_Pa`; иначе `hasAzeotrope = false`;
     - `hasDiagram = true; hasCalculation = false; exportDiagramButton->setEnabled(true);`
     - устанавливает подписи осей: X `"Мольная доля <компонент>"`, Y `"Температура, K"`/`"Давление, Pa"` с текущими пользовательскими границами (без автоподбора; данные за пределами диапазона обрезаются в виджете);
     - `diagramWidget->setCurves(liquidCurve, vaporCurve)`, `setAzeotrope(azeotropeX1, azeotropeValue, hasAzeotrope)`;
     - таблица `resultTable`: 3 столбца `"x1 (жидкость)"`, `"y1 (пар)"`, `"T, K"`/`"P, Pa"`; по строкам — `x1` (5 знаков), `y1` (5), значение (3 знака для T, 1 для P); заголовки растягиваются (`QHeaderView::Stretch`);
     - текст результата: смесь, модель, строка `k_ij (подобран)` при наличии, «Диаграмма: T–x–y/P–x–y», давление (TXY) или температура (PXY), «Точек: N», «Азеотроп: x1 = …, T = … K / P = … Pa» либо «Азеотропная точка не найдена.»;
     - `resultLabel->setText(output)`.
   - `QApplication::restoreOverrideCursor()`.
4. `catch (const py::error_already_set &error)`: восстановление курсора, `hasCalculation = false`, `hasDiagram = false`, `exportDiagramButton` disabled, `QMessageBox::critical("Ошибка Python", error.what())`.
5. `catch (const std::exception &error)`: аналогично, заголовок «Ошибка расчёта».

#### Обработчик кнопки «Сохранить расчёт»

- Если `hasDiagram` → `saveDiagram(db, lastDiagram, errorMessage)`: ошибка → `QMessageBox::critical("Ошибка сохранения", ...)`, успех → `QMessageBox::information("Сохранение", "Диаграмма успешно сохранена в истории диаграмм.")`; выход.
- Иначе, если `!hasCalculation` → предупреждение «Сначала выполните расчёт.», выход.
- Иначе `saveCalculation(db, lastResult, errorMessage)` → ошибка/успех «Расчёт успешно сохранён в истории.».

#### Обработчик кнопки «Экспорт диаграммы в CSV»

- Если `!hasDiagram` → предупреждение «Сначала выполните расчёт диаграммы.».
- Иначе `exportDiagramToCsv(lastDiagram, &window)`.

#### Обработчики кнопок историй

- «История расчётов» → `showHistory(db, &window)`;
- «История диаграмм» → `showDiagramHistory(db, &window)`.

#### Обработчик кнопки «Подобрать k_ij»

Локальный флаг `fitRunning` защищает от повторного запуска. По нажатию:

1. Берёт `selectedMixture`, `selectedModel`.
2. Создаёт `QTemporaryFile *resultFile` с родителем `&window`; открывает и закрывает (файл остаётся на диске до удаления объекта).
3. Создаёт `QProcess *process` с родителем `&window`, рабочая директория — `VLE_SOURCE_DIR "/python"`.
4. Аргументы:
   `fit_kij_cli.py --mixture <mixture> --model <model> --max-points 12 --lower -0.5 --upper 0.5 --output <resultFile->fileName()>`.
5. `fitRunning = true`, `fitButton` выключается и меняет текст на «Подбор k_ij...», `fitStatusLabel` = «Выполняется параллельный подбор k_ij по экспериментальным данным...».
6. Подключает `QProcess::finished(int exitCode, QProcess::ExitStatus exitStatus)` (контекст `&window`, захват по значению `process`, `resultFile`, `selectedMixture`, `selectedModel`, остальное по ссылке):
   - сбрасывает `fitRunning`/кнопку;
   - читает stderr (`readAllStandardError`) для диагностики;
   - если процесс не завершился нормально или `exitCode != 0` → `updateFitStatus()`, `QMessageBox::critical("Ошибка подбора k_ij", "... код ...\n" + diagnostics.right(1500))`; удаляет `process`/`resultFile` через `deleteLater()` и выходит;
   - открывает JSON-файл `resultFile->fileName()`; ошибка открытия → сообщение, очистка, выход;
   - `QJsonDocument::fromJson(payload, &parseError)`; проверяет отсутствие ошибки парсинга, что документ — объект и поле `kij` является числом; иначе сообщение «Некорректный формат результата: ...», очистка, выход;
   - читает `kij`, `initial_temperature_mad_K`, `fitted_temperature_mad_K`, `initial_y1_mad`, `fitted_y1_mad`, `point_count`;
   - формирует текст: «Подбор k_ij завершён», смесь, модель, число экспериментальных точек, `k_ij`, `MAD(T): до → после K`, `MAD(y1): до → после`, вопрос «Применить подобранное значение k_ij для последующих расчётов?»;
   - `QMessageBox::question` с `Yes | No`, по умолчанию `Yes`;
   - при `Yes`: `fittedKijValues.insert(selectedMixture + "|" + selectedModel, kij)` и `resultLabel` = «Подобран k_ij = <...>. Нажмите «Рассчитать», чтобы пересчитать выбранный режим с новым значением.»;
   - `updateFitStatus()`; `process->deleteLater()`, `resultFile->deleteLater()`.
7. Подключает `QProcess::errorOccurred(QProcess::ProcessError error)`:
   - реагирует только на `QProcess::FailedToStart` (для остальных ошибок завершение обработает `finished`);
   - сбрасывает `fitRunning`/кнопку, вызывает `updateFitStatus()`;
   - `QMessageBox::critical("Ошибка подбора k_ij", "Не удалось запустить Python:\n" + VLE_PYTHON_EXECUTABLE + "\n" + process->errorString())`;
   - удаляет `process`/`resultFile`.
8. `process->start(QString(VLE_PYTHON_EXECUTABLE), arguments)`.

Важно: подобранное значение влияет только на последующие нажатия «Рассчитать» в текущем сеансе; для сохранения в БД оно не предназначено (в БД сохраняются результаты расчётов с уже использованным `k_ij` только косвенно, через сами числа).

### 4.5. `DiagramWidget`

Файлы `src/diagram_widget.h/.cpp`. Класс `DiagramWidget : public QWidget` с `Q_OBJECT`.

#### Поля

- `QString xAxisLabel` (по умолчанию «Мольная доля компонента»), `yAxisLabel` («Параметр равновесия»), `emptyMessage` («Расчётные данные пока не загружены»);
- `double yMinimum = 0.0`, `yMaximum = 1.0`;
- `QVector<QPointF> liquidPoints`, `vaporPoints`;
- `bool hasAzeotrope = false; QPointF azeotropePoint;`
- `bool hasData = false`.

Конструктор: минимальный размер 550×350, `setAutoFillBackground(true)`.

#### Методы

- `setAxisLabels(xLabel, yLabel, yMin, yMax)` — сохраняет подписи и диапазон оси Y, вызывает `update()`.
- `setCurves(liquidCurve, vaporCurve)` — сохраняет точки кривых, `hasData = !liquidPoints.isEmpty() || !vaporPoints.isEmpty()`, задаёт `emptyMessage` (пусто или «Нет расчётных точек»), `update()`.
- `setAzeotrope(x, y, visible)` — задаёт координаты и видимость маркера азеотропа.
- `clearDiagram(message)` — очищает обе кривые, сбрасывает `hasAzeotrope = false`, `hasData = false`, задаёт `emptyMessage`, `update()`.

#### Отрисовка `paintEvent(QPaintEvent*)`

1. `QPainter` с `Antialiasing`, фон заливается белым.
2. Область графика: отступы `left = 85`, `right = 30`, `top = 35`, `bottom = 75` пикселей; если ширина/высота области ≤ 0 — выход.
3. Заголовок «Диаграмма фазового равновесия» (шрифт 12 pt, жирный, тёмно-серый) вверху по центру.
4. Сетка: 5 делений по обеим осям (6 линий), цвет `QColor(220, 220, 220)`.
   - Подписи X: `0.0, 0.2, …, 1.0`.
   - Подписи Y: `yMinimum + ratio * (yMaximum - yMinimum)` с одним знаком после запятой.
5. Оси X и Y — чёрные линии толщиной 1.5; подпись X снизу по центру; подпись Y повёрнута на −90° слева.
6. Если `!hasData`: выводит `emptyMessage` серым (Arial 11) по центру области графика и возвращает управление (кривые и маркер не рисуются).
7. Преобразование координат `transformPoint(QPointF)`:
   - `x = plotArea.left() + point.x() * plotArea.width()`;
   - `normalizedY = (point.y() - yMinimum) / (yMaximum - yMinimum)` (при равенстве границ 0);
   - `y = plotArea.bottom() - normalizedY * plotArea.height()`.
8. Под `painter.save(); painter.setClipRect(plotArea);`:
   - `drawCurve(points, color)`: если точек < 2 — ничего; строит `QPainterPath` (`moveTo` + `lineTo`), рисует без заливки (`Qt::NoBrush`) пером цвета толщиной 2.5; затем заливает цветом и рисует эллипсы радиуса 3.5 в каждой расчётной точке;
   - кривая жидкости — `QColor(40, 110, 210)` (синяя), кривая пара — `QColor(220, 90, 50)` (оранжево-красная);
   - если `hasAzeotrope` — тёмный круг (`QColor(30,30,30)`, белая обводка 2) радиуса 6 в точке `transformPoint(azeotropePoint)`.
9. `painter.restore()`.
10. Легенда в левом верхнем углу области графика (`plotArea.left()+15`, `plotArea.top()+15`): отрезок синего + «Жидкая фаза», отрезок оранжевого + «Паровая фаза»; при наличии азеотропа — тёмный кружок + «Азеотроп».

Обрезка по `plotArea` означает, что точки вне заданного пользователем диапазона оси Y не рисуются поверх подписей и рамки.

---

## 5. Python-слой

### 5.1. `python/vle_calc.py`: константы и проверки

Импорты: `math`, `brentq`, `least_squares` из `scipy.optimize`; из `thermo`: `GibbsExcessLiquid`, `ChemicalConstantsPackage`, `CEOSGas`, `CEOSLiquid`, `PRMIX`, `FlashVL`; из `thermo.unifac`: `UNIFAC`, `DOUFSG`, `DOUFIP2016`.

Константы модуля:

```python
MIXTURES = {
    "ETHANOL_WATER": ("ethanol", "water"),
    "ACETONE_CHLOROFORM": ("acetone", "chloroform"),
    "AMMONIA_BUTANOL": ("ammonia", "1-butanol"),
}
MODELS = ("PR", "UNIFAC_PR")
MIXTURE_MODELS = {
    "ETHANOL_WATER": ("PR", "UNIFAC_PR"),
    "ACETONE_CHLOROFORM": ("PR", "UNIFAC_PR"),
    "AMMONIA_BUTANOL": ("PR",),
}
DEFAULT_KIJ = {
    "ETHANOL_WATER": -0.095,
    "ACETONE_CHLOROFORM": 0.0,
    "AMMONIA_BUTANOL": 0.0,
}
```

- `_resolve_kij(mixture, model, kij)`:
  - если `kij is None`: для `model == "PR"` берётся `DEFAULT_KIJ[mixture]`, для `UNIFAC_PR` — `0.0`;
  - иначе используется переданное значение (в том числе явный `0.0` — отключает калибровку);
  - проверяет конечность числа (`_validate_number(..., positive=False)`) и возвращает `float`.
- `_canonicalize_cas(identifier)` и `resolve_component(identifier)`: нормализуют CAS, находят химическое вещество и проверяют наличие данных и групп UNIFAC в `thermo`;
- `_resolve_mixture_spec(mixture)`: принимает встроенный код или спецификацию `CAS:<cas1>|<cas2>`; распознаёт встроенные пары, чтобы сохранить их калиброванные параметры и экспериментальные данные;
- `available_models(mixture)`: возвращает доступные модели для выбранной пары;
- `_validate_mixture_and_model(mixture, model)`: проверяет модель и доступность групп UNIFAC для обоих компонентов, возвращает идентификаторы компонентов для расчёта.
- `_validate_number(value, name, positive=True)`:
  - отклоняет `bool`, нечисловые типы, `NaN`/`inf` (`math.isfinite`);
  - при `positive=True` требует `value > 0`, иначе `ValueError("... должно быть положительным")`; при `positive=False` допускает 0 и отрицательные конечные значения.

### 5.2. `vle_calc.py`: построение фаз и расчёт равновесия

#### `_create_flasher(constants, properties, model, temperature, pressure, zs, kij=0.0)`

Создаёт объект `thermo.FlashVL` для выбранной модели:

- `eos_kwargs = {"Tcs": constants.Tcs, "Pcs": constants.Pcs, "omegas": constants.omegas, "kijs": [[0.0, kij], [kij, 0.0]]}`;
- `gas = CEOSGas(PRMIX, eos_kwargs=eos_kwargs, HeatCapacityGases=properties.HeatCapacityGases, T=..., P=..., zs=...)`;
- если `model == "PR"`: `liquid = CEOSLiquid(PRMIX, eos_kwargs=eos_kwargs, HeatCapacityGases=..., T=..., P=..., zs=...)` (φ–φ: PR для обеих фаз);
- иначе (`UNIFAC_PR`):
  - `GE = UNIFAC.from_subgroups(chemgroups=constants.UNIFAC_Dortmund_groups, version=1, T=temperature, xs=zs, interaction_data=DOUFIP2016, subgroups=DOUFSG)`;
  - `liquid = GibbsExcessLiquid(VaporPressures=properties.VaporPressures, HeatCapacityGases=properties.HeatCapacityGases, VolumeLiquids=properties.VolumeLiquids, GibbsExcessModel=GE, equilibrium_basis="Psat", caloric_basis="Psat", T=..., P=..., zs=...)`;
- возвращает `FlashVL(constants, properties, liquid=liquid, gas=gas)`.

#### `_bubble_fugacity_residuals(flasher, T, P, xs, y1, model, constants, properties)`

Вычисляет вектор логарифмических невязок равенства фугитивностей `ln(f_i^L / f_i^V)` для двух компонентов:

- `ys = [y1, 1-y1]`;
- для `UNIFAC_PR`: из-за особенности используемой версии `thermo` (`GibbsExcessLiquid.to()` может обращаться к неинициализированному состоянию) `GE` и `GibbsExcessLiquid` пересоздаются заново при каждом вызове для текущих `(T, P, xs)`;
- для `PR`: `liquid = flasher.liquid.to(T=..., P=..., zs=xs)`;
- `gas = flasher.gas.to(T=..., P=..., zs=ys)`;
- берутся `liquid.fugacities()` и `gas.fugacities()`;
- если `xs[i] <= 1e-12` и `ys[i] <= 1e-12`, невязка компонента = `0.0`;
- если фугитивность не конечна или ≤ 0 — `RuntimeError("Некорректная фугитивность компонента ...")`;
- иначе `ln(f_liquid / f_vapor)`.

#### `_wilson_vapor_guess(constants, temperature_K, pressure_Pa, xs)`

Начальная оценка состава пара по корреляции Вильсона:

- проверка `T > 0`, `P > 0`;
- `ln K_i = ln(Pc_i / P) + 5.373 * (1 + ω_i) * (1 - Tc_i / T)`, ограничение `[-50, 50]`;
- `K_i = exp(ln K_i)`; `y_1 = x_1 K_1 / (x_1 K_1 + x_2 K_2)`;
- результат ограничивается `[1e-8, 1 - 1e-8]`; при некорректной сумме возвращается `x_1` в тех же границах.

#### `_pr_bubble_log_residual(flasher, temperature_K, pressure_Pa, xs, vapor_guess)`

Скалярная невязка PR bubble point при фиксированных `T`, `P`:

1. `liquid = flasher.liquid.to(T, P, xs)`. Если `liquid.phase != "l"` → `RuntimeError("Для PR не существует отдельного жидкого корня EOS")`.
2. `lnphis_l = liquid.lnphis()`.
3. Итерация состава пара (до 250 итераций):
   - `gas = flasher.gas.to(T, P, ys)`; если `gas.phase != "g"` → `RuntimeError("Для PR не существует отдельного парового корня EOS")` (защита от подмены парового корня жидким);
   - `log_terms[i] = ln(xs[i]) + lnphis_l[i] - lnphis_v[i]`;
   - нормировка через вычитание максимума: `target_y1 = exp(log_terms[0]-max) / Σ exp(log_terms[i]-max)`;
   - демпфирование: `next_y1 = 0.5*y1 + 0.5*target_y1`;
   - сходимость `|next_y1 - y1| < 1e-12` → останов; иначе обновление.
4. Если итерация не сошлась → `RuntimeError("Не сошлась итерация состава пара для PR bubble-point")`.
5. Возвращает `(ln_sum, y1)`, где `ln_sum = max + ln(Σ exp(log_terms - max))` — логарифм условия кипения `Σ x_i φ_i^L / φ_i^V = 1`.

### 5.3. `vle_calc.py`: решатели bubble point

#### `_find_pr_bubble_temperature(flasher, state, pressure_Pa, x1, constants)`

- `center = state.T`; диапазон `[max(180, center-120), min(800, center+120)]` K.
- `evaluate(T)`: оценка Вильсона для `y` при текущем `T` и вызов `_pr_bubble_log_residual`.
- 49 равномерных пробных точек; собираются интервалы, где значение равно 0 или меняет знак; если интервалов нет → `RuntimeError("Не найден интервал корня PR bubble-point по температуре ...")`.
- выбирается интервал, середина которого ближе всего к `center`.
- корень: `lo` (если `lo == hi`) или `brentq(evaluate, lo, hi, xtol=1e-10, rtol=1e-12, maxiter=150)`.
- после корня уточняется `y1` вызовом `_pr_bubble_log_residual` с Wilson-оценкой, затем проверяются невязки фугитивностей `_bubble_fugacity_residuals` (порог `max|...| > 1e-7` → `RuntimeError`).
- возвращает `(T, y1)`.

#### `_find_pr_bubble_pressure(flasher, state, temperature_K, x1, constants)`

Аналог для P–x–y:

- `center = state.P`; диапазон `[max(1, center/1000), min(1e9, center*1000)]` в логарифмической шкале;
- 65 равномерных пробных точек по `ln P`; `evaluate(ln P)` переводит `P = exp(ln P)`, строит Wilson-оценку и вызывает `_pr_bubble_log_residual`;
- выбирается интервал, ближайший к `ln(center)`; корень — `brentq` с `xtol=1e-12, rtol=1e-12, maxiter=150`;
- `P = exp(root)`, уточняется `y1`, проверяются невязки ≤ `1e-7`, возвращается `(P, y1)`.

#### `_refine_bubble_temperature(flasher, state, pressure_Pa, x1, model, constants, properties, vapor_guess=None)`

Уточнение T и y по двум уравнениям `f_i^L = f_i^V` (используется для UNIFAC_PR и для чистых/крайних случаев):

- если `x1 <= 1e-12` → `(state.T, 0.0)`; если `x1 >= 1 - 1e-12` → `(state.T, 1.0)`;
- `y_guess` — переданный `vapor_guess` или Wilson-оценка по `state.T`, `state.P`, `xs`;
- доверительный интервал температуры: `[max(200, state.T - 35), min(800, state.T + 35)]` K;
- `residuals([T, y1]) = _bubble_fugacity_residuals(...)`;
- `least_squares(residuals, x0=[state.T, y_guess], bounds=([T_low, 1e-12], [T_high, 1-1e-12]), xtol=1e-12, ftol=1e-12, gtol=1e-12, max_nfev=300, x_scale="jac")`;
- проверка `solution.success` и `max|residual| <= 1e-7`; иначе `RuntimeError` с диагностикой (`T`, невязка);
- возвращает `(T, y1)`.

#### `_refine_bubble_pressure(flasher, state, temperature_K, x1, model, constants, properties, vapor_guess=None)`

Аналог для давления:

- крайние `x1` → `(state.P, 0.0/1.0)`;
- `y_guess` — переданный `vapor_guess` или Wilson-оценка по `temperature_K` и `state.P`;
- давление оптимизируется в логарифмической шкале в пределах `[max(1, state.P/4), min(1e9, state.P*4)]`;
- `residuals([ln_P, y1])`: `P = exp(ln_P)`, затем `_bubble_fugacity_residuals`;
- `least_squares` с `x0=[ln(state.P), y_guess]`, границами `[ln(P_low), 1e-12]`…`[ln(P_high), 1-1e-12]`, теми же допусками и `max_nfev=300`;
- проверка успеха и `max|residual| <= 1e-7`;
- возвращает `(exp(ln_P), y1)`.

#### Обёртки `_bubble_temperature`, `_bubble_pressure`

- `_bubble_temperature(constants, properties, model, pressure_Pa, x1, temperature_guess, kij=0.0)`:
  - создаёт flasher, делает пробный `flasher.flash(P=pressure_Pa, VF=0.0, zs=zs)`;
  - проверяет `|state.VF| <= 1e-8`, наличие `state.gas`, конечность `state.T`/`state.P`; иначе `RuntimeError`;
  - если `model == "PR"` и `1e-12 < x1 < 1-1e-12` → `_find_pr_bubble_temperature`; иначе → `_refine_bubble_temperature`;
  - возвращает `(T, y1)`.
- `_bubble_pressure(constants, properties, model, temperature_K, x1, pressure_guess=101325.0, kij=0.0)`:
  - аналогично `flasher.flash(T=temperature_K, VF=0.0, zs=zs)`, проверки;
  - PR + внутренний x → `_find_pr_bubble_pressure`; иначе → `_refine_bubble_pressure`.

#### Обёртки с начальным приближением из предыдущей точки

- `_bubble_temperature_from_guess(constants, properties, model, pressure_Pa, x1, temperature_guess, vapor_guess, kij=0.0)`:
  - создаёт flasher;
  - формирует `SimpleNamespace`-состояние `state_guess` с `T=temperature_guess`, `P=pressure_Pa`, `gas.zs=[vapor_guess, 1-vapor_guess]`, чтобы **не вызывать `FlashVL.flash` повторно**;
  - PR → `_find_pr_bubble_temperature`, иначе → `_refine_bubble_temperature(..., vapor_guess=vapor_guess)`.
- `_bubble_pressure_from_guess(constants, properties, model, temperature_K, x1, pressure_guess, vapor_guess, kij=0.0)`:
  - аналогично `state_guess` с `T=temperature_K`, `P=pressure_guess`; PR → `_find_pr_bubble_pressure`, иначе → `_refine_bubble_pressure(..., vapor_guess=vapor_guess)`.

### 5.4. `vle_calc.py`: азеотропы и публичные функции

#### Служебные функции

- `_detect_azeotrope(xs, ys, values, evaluate=None)`:
  - если `evaluate is None` или точек < 3 → `None` (интерполяция без проверки равновесием запрещена);
  - проход по внутренним индексам `1 … len(xs)-2` (концы `x=0` и `x=1` не считаются азеотропами);
  - кандидаты: точки, где `|y_i - x_i| <= 1e-10` (интервал `(x,x)`), и соседние пары с `(y_i - x_i) * (y_{i+1} - x_{i+1}) < 0` (интервал `(x_i, x_{i+1})`);
  - для каждого кандидата: `x_az = left`, если интервал вырожден, иначе `brentq(lambda x: evaluate(x)[1] - x, left, right, xtol=1e-10, rtol=1e-10, maxiter=50)`;
  - затем `value_az, y_az = evaluate(x_az)`; если `|y_az - x_az| <= 1e-7`, возвращает `(value_az, x_az)`; первый подтверждённый корень; исключения при расчёте пропускают кандидата;
  - если нет подтверждённых корней — `None`.
- `_composition_grid(n_points)` → `[i / (n_points - 1) for i in range(n_points)]` (включает 0 и 1).
- `_clamp_vapor_composition(y1, x1)` — ограничивает `y1` диапазоном `[0,1]`, а на концах возвращает ровно 0 или 1. В текущей версии `calculate_txy`/`calculate_pxy` напрямую не используется (оставлена как вспомогательная).
- `_temperature_guess(properties)` — среднее нормальных температур кипения компонентов по `properties.VaporPressures[i].Tb`; при отсутствии данных возвращает 350.0 K.

#### `calculate_txy(...)`

Сигнатура:

```python
calculate_txy(
    temperature_min_K,
    temperature_max_K,
    pressure_Pa,
    n_points=51,
    mixture="ETHANOL_WATER",
    model="PR",
    kij=None,
)
```

Механика:

1. Проверки: `Tmin > 0`, `Tmax > 0`, `P > 0`; `Tmin < Tmax`; `n_points` — целое (не `bool`) и ≥ 2.
2. `components = _validate_mixture_and_model(...)`; `kij = _resolve_kij(...)`.
3. `constants, properties = ChemicalConstantsPackage.from_IDs(list(components))`; `temperature_guess = _temperature_guess(properties)`.
4. Списки `temperatures`, `xs`, `ys`; `current_guess = temperature_guess`, `current_y_guess = 0.0`, `previous_x = 0.0`.
5. Цикл по `enumerate(_composition_grid(n_points))`:
   - для `point_index == 0` или `n_points - 1`: `_bubble_temperature(constants, properties, model, pressure_Pa, x1, current_guess, kij=kij)`;
   - для внутренних: `vapor_guess = x1`, если `previous_x <= 1e-12`, иначе `current_y_guess * x1 / previous_x`; ограничение `[1e-8, 1 - 1e-8]`; `_bubble_temperature_from_guess(..., current_guess, vapor_guess, kij=kij)`;
   - любое исключение заворачивается в `RuntimeError("Диаграмма T–x–y не построена: недостоверная или несошедшаяся точка при x1=...: ...")`;
   - добавление `temperature`, `x1`, `y1`; обновление `current_guess`, `current_y_guess`, `previous_x`.
6. Поиск азеотропа: `evaluate_azeotrope_temperature(x)` находит соседние узлы `xs[left] <= x <= xs[right]`, линейно интерполирует начальные `T` и `y` и вызывает `_bubble_temperature_from_guess`; `_detect_azeotrope(xs, ys, temperatures, evaluate_azeotrope_temperature)`.
7. Возвращает `{"temperature_K": [...], "x1": [...], "y1": [...], "azeotrope": {"temperature_K": ..., "x1": ...} | None}`.

Примечание: аргументы `temperature_min_K`/`temperature_max_K` проверяются, но расчётная сетка строится по составу; они задают диапазон осей на стороне UI.

#### `calculate_pxy(...)`

Сигнатура:

```python
calculate_pxy(
    temperature_K,
    pressure_min_Pa,
    pressure_max_Pa,
    n_points=51,
    mixture="ETHANOL_WATER",
    model="PR",
    kij=None,
)
```

Механика аналогична `calculate_txy`:

1. Проверки: `T > 0`, `Pmin > 0`, `Pmax > 0`, `Pmin < Pmax`, `n_points` целое ≥ 2; смесь/модель/`kij`.
2. `current_pressure_guess = 101325.0`, `current_y_guess = 0.0`, `previous_x = 0.0`.
3. Для крайних точек: `_bubble_pressure(..., pressure_guess=current_pressure_guess, kij=kij)`; для внутренних: `vapor_guess = x1` или `current_y_guess * x1 / previous_x`, ограничение, `_bubble_pressure_from_guess(..., pressure_guess=current_pressure_guess, vapor_guess=vapor_guess, kij=kij)`.
4. Ошибки → `RuntimeError("Диаграмма P–x–y не построена: ...")`.
5. Азеотроп: `evaluate_azeotrope_pressure(x)` интерполирует давление и `y` между соседними узлами и вызывает `_bubble_pressure_from_guess`; `_detect_azeotrope(xs, ys, pressures, evaluate_azeotrope_pressure)`.
6. Возвращает `{"pressure_Pa": [...], "x1": [...], "y1": [...], "azeotrope": {"pressure_Pa": ..., "x1": ...} | None}`.

#### `calculate_point(...)`

Сигнатура: `calculate_point(T=350.0, P=101325.0, x1=0.5, mixture="ETHANOL_WATER", model="PR", kij=None)`.

1. Проверяет `T > 0`, `P > 0`, `0 < x1 < 1`, смесь/модель, разрешает `kij`.
2. Создаёт `constants`, `properties`, `zs = [x1, 1-x1]`, flasher и вызывает `flasher.flash(T=T, P=P, zs=zs)`.
3. Возвращает словарь:
   - `mixture`, `model`;
   - `temperature_K = state.T`, `pressure_Pa = state.P`, `phase_count = state.phase_count`;
   - `feed = zs`;
   - `liquid = list(state.liquid0.zs)` при `liquid_count > 0`, иначе `None`;
   - `vapor = list(state.gas.zs)` при `gas_count > 0`, иначе `None`;
   - `vapor_fraction = state.VF`.

#### `calculate_azeotrope(...)`

Сигнатура: `calculate_azeotrope(pressure_Pa=101325.0, mixture="ETHANOL_WATER", model="PR", n_points=101, kij=None)`.

- проверяет `pressure_Pa > 0`;
- вызывает `calculate_txy(250.0, 700.0, pressure_Pa, n_points, mixture, model, kij=kij)`;
- если `result["azeotrope"] is None` → `None`;
- иначе возвращает `{"temperature_K": ..., "pressure_Pa": pressure_Pa, "x1": ...}`.

#### Прототипные/устаревшие функции

Оставлены для совместимости и демонстрации; UI их не использует (UI вызывает `calculate_point`/`calculate_txy`/`calculate_pxy`):

- `calculate_pr(T=350.0, P=101325.0, x_ethanol=0.5)` — фиксированная смесь этанол–вода, PR с `kijs = zeros`, `FlashVL.flash(T, P, zs)`; возвращает `temperature_K`, `pressure_Pa`, `phase_count`, `feed`, `liquid`, `vapor`, `vapor_fraction`. Проверяет `0 < x_ethanol < 1`.
- `calculate_gamma_phi(T=350.0, P=101325.0, x_ethanol=0.5)` — фиксированная смесь этанол–вода, UNIFAC Dortmund + PR, `FlashVL.flash(T, P, zs)`; возвращает те же поля.
- `calculate_bubble_point_gamma_phi(P=101325.0, x_ethanol=0.5, T_guess=350.0)` — фиксированная смесь этанол–вода, UNIFAC+PR; `flasher.flash(P=P, VF=0.0, zs=zs)`; возвращает `temperature_K`, `temperature_C = T - 273.15`, `pressure_Pa`, `liquid`, `vapor`; проверяет `P > 0`, `0 <= x_ethanol <= 1`.

`if __name__ == "__main__"` вызывает `calculate_pr()` и печатает результат.

### 5.5. `python/experimental_data.py`

Словарь `EXPERIMENTAL_VLE`:

```python
{
  "ETHANOL_WATER": {
      "pressure_Pa": 101325.0,
      "source": "Susial Badajoz P. et al. ... ACS Omega, 2026, Table 5 (101 kPa).",
      "points": [(T, x1, y1), ...],   # 43 точки
  },
  "ACETONE_CHLOROFORM": {
      "pressure_Pa": 101300.0,
      "source": "Gao Q. et al. ... Applied Sciences, 2018, 8(9), 1519, Table A1 (101.3 kPa).",
      "points": [(T, x1, y1), ...],   # 9 точек
  },
}
```

`get_experimental_data(mixture)` возвращает словарь для кода смеси или выбрасывает `ValueError("Нет экспериментальных данных для смеси: ...")`.

### 5.6. `python/vle_analysis.py`

Модуль импортирует `partial`, `Path`, `os`, `differential_evolution`, `minimize_scalar`, `get_experimental_data`, а из `vle_calc` — `MIXTURES`, `MODELS`, `ChemicalConstantsPackage`, `_bubble_temperature`, `_temperature_guess`, `calculate_txy`, `_resolve_kij`. `matplotlib.pyplot` импортируется лениво только внутри `plot_fit_comparison`, поэтому подбор `k_ij` и сравнение не требуют установленного `matplotlib`.

- `_select_points(points, max_points)`:
  - если `max_points is None` или ≥ `len(points)` — возвращает все точки списком;
  - если `< 2` → `ValueError`;
  - иначе равномерно выбирает индексы `round(i * step)`, `step = (len-1)/(max_points-1)`, сортирует уникальные и возвращает соответствующие точки.

- `compare_with_experiment(mixture, model, kij=None, max_points=None)`:
  - проверяет совместимость смеси и модели через `_validate_mixture_and_model(mixture, model)`; `kij = _resolve_kij(mixture, model, kij)` (по умолчанию для PR этанол–вода — −0.095);
  - берёт данные (`pressure_Pa = data["pressure_Pa"]`), строит `constants, properties`, `temperature_guess`;
  - для каждой выбранной экспериментальной `(T_exp, x1, y1_exp)` вызывает `_bubble_temperature(...)` при экспериментальном давлении и `x1`;
  - если расчёт точки упал — сохраняет `{"x1", "temperature_exp_K", "y1_exp", "error"}` и продолжает;
  - иначе пишет `temperature_calc_K`, `y1_calc`, `delta_temperature_K = T_calc - T_exp`, `delta_y1 = y1_calc - y1_exp`;
  - по успешным строкам считает `temperature_mad_K` (среднее `|ΔT|`), `temperature_max_error_K`, `y1_mad`, `y1_max_error`; при отсутствии успешных строк — `None`;
  - возвращает словарь: `mixture`, `model`, `kij`, `pressure_Pa`, `source`, `point_count` (число успешных), `requested_point_count` (число попыток), метрики и `points` (все строки, включая ошибки).

- `evaluate_models(mixture, max_points=None)` — возвращает `{model: compare_with_experiment(...)}` для моделей из `MIXTURE_MODELS[mixture]` (для аммиак–бутанола доступные модели ограничены PR; для смеси без экспериментальных данных будет выброшено исключение из `get_experimental_data`).

- `_kij_objective_worker(kij, mixture, model, max_points)` — целевая функция: вызывает `compare_with_experiment(mixture, model, kij=float(kij), max_points=...)`; при исключении возвращает `1e6`; иначе `temperature_mad_K` или `1e6`, если `None`. Функция верхнего уровня, поэтому пригодна для pickling и параллельных процессов.

- `fit_binary_interaction_parameter(mixture, model="PR", max_points=12, lower_bound=-0.5, upper_bound=0.5)`:
  - проверяет сочетание смеси и модели через `_validate_mixture_and_model` и `lower_bound < upper_bound`;
  - `objective = partial(_kij_objective_worker, mixture=..., model=..., max_points=...)`;
  - `worker_count = max(2, min(4, os.cpu_count() or 2))`;
  - `differential_evolution(objective, bounds=[(lower, upper)], strategy="best1bin", maxiter=20, popsize=10, tol=1e-4, mutation=(0.5, 1.0), recombination=0.7, seed=42, workers=worker_count, updating="deferred", polish=True)`;
  - `minimize_scalar(objective, bounds=(lower, upper), method="bounded", options={"xatol": 1e-4})`;
  - кандидаты `[float(global_result.x[0]), float(local_result.x)]`, `best_kij = min(candidates, key=objective)`;
  - считает `initial = compare_with_experiment(..., kij=0.0)` и `fitted = compare_with_experiment(..., kij=best_kij)`;
  - возвращает: `mixture`, `model`, `kij`, `point_count`, `initial_temperature_mad_K`, `fitted_temperature_mad_K`, `initial_y1_mad`, `fitted_y1_mad`.

- `plot_fit_comparison(mixture, model, fitted_kij, output_path)`:
  - импортирует `matplotlib.pyplot` внутри функции;
  - считает T–x–y при `kij=0.0` и при `fitted_kij` (`n_points=81`, `T` 250…700 K, давление из экспериментальных данных);
  - рисует две панели «До подбора (k_ij = 0)» и «После подбора (k_ij = ...)»: кривые жидкости/пара + экспериментальные точки (жидкость — `o`, пар — `x`);
  - сохраняет PNG (`dpi=160`, `bbox_inches="tight"`), создаёт родительские каталоги, возвращает строку пути; закрывает фигуру.

- `_format_number(value, digits=3)` — `None` → `"—"`, иначе формат с фиксированным числом знаков.

- `__main__`: для каждой смеси из `MIXTURES` печатает заголовок; если для смеси нет записи в `EXPERIMENTAL_VLE` (например, `AMMONIA_BUTANOL`), выводит сообщение о пропуске сравнения и подбора. Для смесей с экспериментальными данными печатает метрики моделей из `MIXTURE_MODELS[mixture]` (через `compare_with_experiment`), выполняет `fit_binary_interaction_parameter(mixture, model="PR")`, печатает `k_ij` и `MAD(T)` до/после, строит график в `data/fit_comparison_<mixture.lower()>.png` и печатает путь. Запускать из каталога `python` (или с `PYTHONPATH=python`), так как импорты `experimental_data`/`vle_calc` — плоские.

### 5.7. `python/fit_kij_cli.py`

CLI-обёртка для Qt (`QProcess`). Добавляет свой каталог в `sys.path`, разбирает аргументы `argparse`:

| Аргумент | Тип | По умолчанию | Назначение |
|---|---|---|---|
| `--mixture` | обязательный | — | код смеси |
| `--model` | строка | `PR` | код модели |
| `--max-points` | int | `12` | ограничение числа экспериментальных точек |
| `--lower` | float | `-0.5` | нижняя граница `k_ij` |
| `--upper` | float | `0.5` | верхняя граница `k_ij` |
| `--output` | обязательный | — | путь JSON-файла результата |

В `main(argv=None)`: импортирует `fit_binary_interaction_parameter` из `vle_analysis`, вызывает его с параметрами, пишет `json.dumps(result, ensure_ascii=False)` в `--output` (UTF-8) и возвращает 0. Исключения (например, отсутствие экспериментальных данных для смеси или недоступная модель) перехватываются: в `stderr` печатается строка `Ошибка подбора k_ij: ...`, код возврата — 1 (Qt покажет её в диалоге ошибки). При импорте модуля побочных эффектов нет (тяжёлые импорты и matplotlib не запускаются), что важно для дочерних процессов `multiprocessing` при `workers>1` в Windows.

---

## 6. База данных SQLite

Файл: `<VLE_SOURCE_DIR>/data/vle_history.db`; драйвер Qt `QSQLITE`. Создаётся при первом запуске (`createDatabaseTable`). Игнорируется Git (`.gitignore`: `*.db`).

### Таблица `calculations`

| Поле | Тип | Примечание |
|---|---|---|
| `id` | INTEGER PK AUTOINCREMENT | |
| `created_at` | TEXT NOT NULL DEFAULT `datetime('now','localtime')` | |
| `model` | TEXT NOT NULL | отображаемое имя модели |
| `temperature_K` | REAL NOT NULL | |
| `pressure_Pa` | REAL NOT NULL | |
| `feed_ethanol` | REAL NOT NULL | доля компонента 1 |
| `feed_water` | REAL NOT NULL | доля компонента 2 |
| `phase_count` | INTEGER NOT NULL | |
| `liquid_ethanol` | REAL | доля компонента 1 в жидкости или `NULL` |
| `liquid_water` | REAL | доля компонента 2 в жидкости или `NULL` |
| `vapor_ethanol` | REAL | доля компонента 1 в паре или `NULL` |
| `vapor_water` | REAL | доля компонента 2 в паре или `NULL` |
| `vapor_fraction` | REAL | доля пара или `NULL` |
| `mixture` | TEXT NOT NULL DEFAULT `'ETHANOL_WATER'` | добавляется миграцией `ALTER TABLE` |
| `model_code` | TEXT NOT NULL DEFAULT `'PR'` | добавляется миграцией `ALTER TABLE` |

Имена `feed_ethanol`, `feed_water`, `liquid_ethanol`, … исторические: для смеси ацетон–хлороформ в них хранятся доли ацетона и хлороформа соответственно. В UI подписи строятся по коду смеси (`firstComponentName`/`secondComponentName`). При миграции старой базы существующие записи получают `mixture='ETHANOL_WATER'` и `model_code='PR'`.

### Таблица `diagrams`

| Поле | Тип | Примечание |
|---|---|---|
| `id` | INTEGER PK AUTOINCREMENT | |
| `created_at` | TEXT NOT NULL DEFAULT `datetime('now','localtime')` | |
| `kind` | TEXT NOT NULL | `TXY` или `PXY` |
| `mixture` | TEXT NOT NULL | код смеси |
| `model` | TEXT NOT NULL | код модели (`PR`/`UNIFAC_PR`) |
| `pressure_Pa` | REAL | только для `TXY`, иначе `NULL` |
| `temperature_K` | REAL | только для `PXY`, иначе `NULL` |
| `point_count` | INTEGER NOT NULL | число точек |
| `azeotrope_x1` | REAL | `NULL`, если азеотропа нет |
| `azeotrope_temperature_K` | REAL | для `TXY`-азеотропа, иначе `NULL` |
| `azeotrope_pressure_Pa` | REAL | для `PXY`-азеотропа, иначе `NULL` |

### Таблица `diagram_points`

| Поле | Тип | Примечание |
|---|---|---|
| `id` | INTEGER PK AUTOINCREMENT | |
| `diagram_id` | INTEGER NOT NULL | логически ссылается на `diagrams.id`; FK не объявлен |
| `x1` | REAL NOT NULL | состав жидкости |
| `y1` | REAL NOT NULL | состав пара |
| `temperature_K` | REAL | для `TXY`, иначе `NULL` |
| `pressure_Pa` | REAL | для `PXY`, иначе `NULL` |

Особенности:

- `saveDiagram` оборачивает вставку заголовка и всех точек в транзакцию; при ошибке — `rollback`.
- При удалении диаграммы в `showDiagramHistory` сначала удаляются её точки, затем заголовок.
- Включения `PRAGMA foreign_keys` нет.
- Подобранные в интерфейсе `k_ij` не сохраняются в БД — только в `QHash fittedKijValues` на время работы процесса.

---

## 7. Тесты

Запуск из корня проекта:

```bash
python -m unittest discover -s tests
```

На текущей версии — 42 теста, все проходят (около 18 с на Windows/Python 3.11; время зависит от машины).

### `tests/test_vle_calc.py` (33 теста)

- `TestVLECalculation` — базовый `calculate_pr`: наличие полей, T/P, сумма долей feed, корректность составов фаз, диапазон доли пара, отклонение `x_ethanol` вне `(0,1)`.
- `TestTxyCalculation` — результат `calculate_txy` (этанол–вода, UNIFAC_PR): точный набор ключей, равенство длин массивов, сетка `x1` от 0 до 1 и строго возрастает, физические пределы T/y, найденный азеотроп (≈0.91, 350.9 K), поддержка PR, влияние `kij` на результат, отклонение некорректных аргументов (диапазон, давление, `n_points`, смесь, модель).
- `TestPxyCalculation` — аналогично для `calculate_pxy`: ключи, длины, сетка, физические пределы, азеотроп этанол–воды при 350 K (x≈0.91, P≈97.8 кПа), некорректные диапазоны/`n_points`, поддержка PR.
- `TestAcetoneChloroform` — все 21 точки, азеотроп ацетон–хлороформа (x≈0.36, T≈336.6 K).
- `TestAzeotropeRefinement` — `_detect_azeotrope` с тестовым evaluator подтверждает корень x=0.6; без evaluator возвращает `None` (интерполяция запрещена).
- `TestBubblePointBranchContinuity` — регрессии непрерывности ветвей PR: T–x–y этанол–вода (шаг T < 20 K у x=0, максимальный шаг < 10 K, скачок y < 0.5), P–x–y при 325 K (первое давление < 2.5·P воды, максимальное отношение соседних давлений < 2.5, скачок y < 0.5), непрерывность обеих диаграмм ацетон–хлороформа (шаг T < 5 K, отношение давлений < 2.5).
- `TestAmmoniaButanol` — новая смесь `AMMONIA_BUTANOL`: доступность T–x–y и P–x–y для PR (сетка, концевые точки соответствуют чистым бутанолу ~390.75 K и аммиаку ~239.83 K, аммиак более летуч, азеотропа нет), работа `calculate_point`; отклонение `UNIFAC_PR` для этой смеси с `ValueError` для `calculate_txy`, `calculate_pxy`, `calculate_point`.
- `TestFullDiagramMatrix` — smoke-тесты (`n_points=7`) для всех доступных комбинаций `MIXTURES` × `MIXTURE_MODELS[mixture]` (этанол–вода и ацетон–хлороформ с PR и UNIFAC_PR; аммиак–бутанол с PR): `calculate_txy` и `calculate_pxy` возвращают одинаковые длины массивов и `y1` в `[0,1]`.

### `tests/test_vle_analysis.py` (9 тестов)

- `TestPointCalculation` — `calculate_point` для всех смесей и доступных им моделей при заданных T (351 K для этанол–вода, 335 K для ацетон–хлороформ, 300 K для аммиак–бутанол), проверка полей/сумм составов; калиброванный default `kij` (−0.095) для PR этанол–вода эквивалентен явному `kij=-0.095`; отклонение некорректных аргументов (`x1=0/1`, неизвестные смесь/модель, отрицательные T/P).
- `TestAzeotrope` — `calculate_azeotrope` для этанол–воды и ацетон–хлороформа (позиция/температура/давление).
- `TestAccuracy` — UNIFAC_PR согласуется с экспериментом (8 точек, MAD(T)<2 K, MAD(y1)<0.05); `evaluate_models` возвращает обе модели; `fit_binary_interaction_parameter` улучшает MAD(T) и даёт `kij` в `[-0.5, 0.5]`; неизвестные смесь/модель отклоняются.

---

## 8. CI и сборка

`.github/workflows/ci.yml` («Build and test»):

- триггеры: `push` в `main`, `feature/**`, `integration/**`; `pull_request` в `main`;
- job `ubuntu-build-and-test` на `ubuntu-24.04`:
  1. checkout;
  2. удаление опционального Microsoft APT-репозитория (может возвращать 403 на hosted runners);
  3. `apt-get install cmake ninja-build g++ python3 python3-dev python3-venv qt6-base-dev`;
  4. создание `.venv`, установка `thermo==0.6.1 scipy matplotlib pybind11`;
  5. `.venv/bin/python -m unittest discover -s tests -v`;
  6. конфигурация `cmake -S . -B build -G Ninja -Dpybind11_DIR="$(.venv/bin/python -m pybind11 --cmakedir)"`;
  7. сборка `cmake --build build --parallel 2`.

CI не запускает GUI; ручная проверка интерфейса выполняется отдельно (в README отмечено, что после CI нужен ручной запуск Qt-приложения).

Локальная сборка (Windows, MSVC 2019, Qt 6.5.3, Python из `.venv`):

```powershell
cmake -S . -B build -G "Visual Studio 16 2019" -A x64 `
  -DCMAKE_PREFIX_PATH="C:/Qt/6.5.3/msvc2019_64" `
  -Dpybind11_DIR="<repo>/.venv/Lib/site-packages/pybind11/share/cmake/pybind11" `
  -DPython3_EXECUTABLE="<repo>/.venv/Scripts/python.exe"
cmake --build build --config Release --parallel 4
```

Для запуска exe вне IDE нужен `PATH` с `Qt/.../bin` (DLL Qt) и каталогами Python (например, `anaconda3`, `anaconda3/Library/bin`, `anaconda3/DLLs`), либо Qt DLL рядом с exe; в данном репозитории запуск выполнялся с добавлением этих каталогов в `PATH`.

---

## 9. Сквозные сценарии

### 9.1. Точечный расчёт из UI

1. Пользователь выбирает смесь, модель, `POINT`, вводит T, P, x1 → «Рассчитать».
2. `main.cpp` вызывает `calculate_point(T, P, x1, mixture, model[, kij])` через pybind11.
3. Python создаёт `FlashVL` с PR/UNIFAC_PR и делает `flash(T,P,zs)`; возвращает `dict`.
4. C++ заполняет `lastResult`, выводит текст, очищает диаграмму/таблицу, включает возможность сохранения (`hasCalculation`).
5. «Сохранить расчёт» → `saveCalculation` → строка в `calculations`.
6. «История расчётов» → `showHistory`: таблица из `calculations`, сортировка, «Подробности» (`showCalculationDetails`), удаление, экспорт всего в CSV.

### 9.2. Диаграмма из UI

1. Режим `TXY`/`PXY`, выбор модели/смеси, диапазоны, число точек → «Рассчитать».
2. C++ вызывает `calculate_txy`/`calculate_pxy`; Python проходит по сетке состава, для каждой точки решает bubble point, ищет азеотроп, возвращает массивы и `azeotrope`.
3. C++ строит `liquidCurve` и `vaporCurve`, заполняет таблицу и текст, передаёт кривые и маркер азеотропа в `DiagramWidget`, включает экспорт (`hasDiagram`).
4. Изменение диапазонов осей после расчёта → `updateAxisRange` только перенастраивает оси; смена режима/смеси → `updateCalculationInterface` очищает всё.
5. «Экспорт диаграммы в CSV» → `exportDiagramToCsv` (текущая) или из истории диаграмм: `loadDiagram` → `exportDiagramToCsv`.
6. «Сохранить расчёт» → `saveDiagram` (транзакция: `diagrams` + `diagram_points`). «История диаграмм» → `showDiagramHistory` (просмотр, подробности, экспорт, удаление).

### 9.3. Подбор `k_ij` из UI

1. Выбраны смесь и модель; кнопка «Подобрать k_ij».
2. `main.cpp` создаёт временный файл результата и `QProcess`, запускает `VLE_PYTHON_EXECUTABLE fit_kij_cli.py --mixture ... --model ... --max-points 12 --lower -0.5 --upper 0.5 --output ...` с рабочей директорией `python/`.
3. `fit_kij_cli.py` вызывает `vle_analysis.fit_binary_interaction_parameter`; внутри — параллельный `differential_evolution` (2–4 worker-процесса) + `minimize_scalar`, затем итоговые сравнения до/после и запись JSON.
4. C++ читает JSON, показывает диалог с `k_ij` и `MAD(T)`/`MAD(y1)` до/после; при «Yes» сохраняет значение в `fittedKijValues[mixture|model]`, обновляет строку статуса; нажатие «Рассчитать» далее передаёт это значение в Python соответствующих функций.
5. Ошибки запуска/процесса/JSON показываются в `QMessageBox::critical`; интерфейс не блокируется на время подбора (запуск асинхронный через сигналы `QProcess`).

---

## 10. Справочник функций

### C++ (`src/main.cpp`)

| Функция / класс | Назначение |
|---|---|
| `struct CalculationResult` | Результат точечного расчёта |
| `struct DiagramResult` | Результат диаграммы |
| `mixtureDisplayName`, `firstComponentName`, `secondComponentName`, `firstComponentGenitiveName`, `modelDisplayName`, `diagramKindName` | Преобразование кодов в подписи |
| `SortableTableWidgetItem` | Числовая/строковая сортировка таблиц истории |
| `createDatabaseTable` | Создание таблиц SQLite и миграции |
| `saveCalculation` | INSERT в `calculations` |
| `saveDiagram` | Транзакционное сохранение диаграммы и её точек |
| `displayDatabaseValue` | Форматирование `QVariant` для окна подробностей |
| `showCalculationDetails` | Диалог подробностей точечного расчёта |
| `selectedCalculationId` | ID выбранной строки таблицы истории |
| `exportHistoryToCsv` | Экспорт всех записей `calculations` в CSV |
| `showHistory` | Диалог истории расчётов (просмотр/удаление/экспорт) |
| `writeDiagramCsv` | Запись диаграммы в CSV |
| `exportDiagramToCsv` | Диалог сохранения и экспорт диаграммы |
| `loadDiagram` | Загрузка диаграммы и её точек из БД |
| `showDiagramDetails` | Диалог подробностей диаграммы |
| `showDiagramHistory` | Диалог истории диаграмм (просмотр/удаление/экспорт) |
| `main` | Инициализация Python/Qt/БД, построение UI, обработчики, цикл событий |

### C++ (`src/diagram_widget.cpp`)

| Метод | Назначение |
|---|---|
| `DiagramWidget::DiagramWidget` | Инициализация параметров и минимального размера |
| `setAxisLabels` | Подписи и диапазон оси Y |
| `setCurves` | Передача массивов точек жидкости и пара |
| `setAzeotrope` | Установка маркера азеотропа |
| `clearDiagram` | Очистка данных и сообщение-заглушка |
| `paintEvent` | Отрисовка сетки, осей, подписей, кривых, маркера, легенды |

### Python (`python/vle_calc.py`)

| Функция | Назначение |
|---|---|
| `calculate_pr` | Прототип: одна точка этанол–вода, PR (kij=0) |
| `calculate_gamma_phi` | Прототип: одна точка этанол–вода, UNIFAC+PR |
| `calculate_bubble_point_gamma_phi` | Прототип: bubble T этанол–вода, UNIFAC+PR |
| `_resolve_kij` | Значение `kij` по умолчанию/переданное |
| `_validate_mixture_and_model` | Проверка кодов смеси/модели |
| `_validate_number` | Проверка конечного (положительного) числа |
| `_create_flasher` | Создание `FlashVL` и фаз для PR/UNIFAC_PR |
| `_bubble_fugacity_residuals` | Логарифмические невязки равенства фугитивностей |
| `_wilson_vapor_guess` | Начальная оценка состава пара |
| `_pr_bubble_log_residual` | Скалярная невязка и итерация состава пара PR |
| `_find_pr_bubble_temperature` | Поиск T bubble PR (сканирование + brentq) |
| `_find_pr_bubble_pressure` | Поиск P bubble PR (log-сканирование + brentq) |
| `_refine_bubble_temperature` | Уточнение T,y через `least_squares` (±35 K) |
| `_refine_bubble_pressure` | Уточнение ln P,y через `least_squares` (×/÷4) |
| `_bubble_temperature` | Bubble T (flash + подходящий решатель) |
| `_bubble_pressure` | Bubble P (flash + подходящий решатель) |
| `_bubble_temperature_from_guess` | Bubble T без повторного `FlashVL`, из guess |
| `_bubble_pressure_from_guess` | Bubble P без повторного `FlashVL`, из guess |
| `_detect_azeotrope` | Поиск и подтверждение корней `y1-x1=0` |
| `_composition_grid` | Сетка составов 0…1 |
| `_clamp_vapor_composition` | Вспомогательное ограничение y1 (сейчас не используется) |
| `_temperature_guess` | Средняя нормальная T кипения компонентов |
| `calculate_txy` | Диаграмма T–x–y + азеотроп |
| `calculate_pxy` | Диаграмма P–x–y + азеотроп |
| `calculate_point` | Точечный flash-расчёт |
| `calculate_azeotrope` | Азеотроп при заданном давлении |
| `if __name__ == "__main__"` | Демонстрационный запуск `calculate_pr` |

### Python (`python/vle_analysis.py`, `experimental_data.py`, `fit_kij_cli.py`)

| Функция | Назначение |
|---|---|
| `get_experimental_data` | Возвращает экспериментальные точки смеси |
| `_select_points` | Равномерное прореживание экспериментальных точек по `max_points` |
| `compare_with_experiment` | Расчёт отклонений от эксперимента и метрик |
| `evaluate_models` | Сравнение обеих моделей |
| `_kij_objective_worker` | Целевая функция `MAD(T)` для подбора `kij` |
| `fit_binary_interaction_parameter` | Параллельный DE + локальное уточнение `kij` |
| `plot_fit_comparison` | Графики «до/после» с экспериментом |
| `_format_number` | Форматирование чисел для CLI |
| `vle_analysis.__main__` | CLI-вывод метрик/подбора и сохранение PNG |
| `fit_kij_cli.main` | CLI для `QProcess`: аргументы → JSON-файл |

---

## 11. Точки расширения и подводные камни

### Добавление новой смеси

1. Для встроенного примера добавьте запись в `MIXTURES` и доступные модели в `MIXTURE_MODELS`; значение `DEFAULT_KIJ` задавайте только при наличии обоснования/калибровки.
2. Для появления вещества в списке добавьте его в `SUBSTANCE_SEEDS` в `src/main.cpp` (название, форма для подписи, CAS, thermo ID и флаг UNIFAC), затем проверьте CAS и группы UNIFAC тестом через `resolve_component`. При старте приложения записи добавляются в SQLite через `INSERT OR IGNORE`.
3. Для произвольной пары, введённой по CAS, отдельный код смеси в `MIXTURES` не нужен: Python формирует спецификацию `CAS:<cas1>|<cas2>`. Для `UNIFAC_PR` группы Dortmund должны быть доступны у обоих веществ.
4. Экспериментальные данные добавляйте в `EXPERIMENTAL_VLE`, если нужны сравнение точности и подбор `k_{ij}`. Для произвольных пар без экспериментального набора расчёты POINT/TXY/PXY возможны, но сравнение с экспериментом и подбор параметра невозможны.
5. Добавьте тесты на CAS-валидацию, обе модели (если UNIFAC доступна) и все три режима расчёта. Для веществ, отсутствующих в базе `thermo`, потребуются дополнительные физические свойства и/или группы UNIFAC.

### Добавление новой модели

1. Код в `MODELS`, ветка в `_create_flasher`, при необходимости свои функции bubble point и `_resolve_kij`.
2. Пункт в `modelCombo`, ветка в `modelDisplayName`, при необходимости передача новых параметров через pybind11 и JSON.
3. Тесты на все смеси/режимы.

### Подводные камни

- **`kij` в двух видах**: `kij=None` включает калиброванный `DEFAULT_KIJ` для PR (этанол–вода −0.095); явный `kij=0.0` отключает калибровку. В C++ при наличии `fittedKijValues` значение передаётся явным седьмым аргументом; иначе Python-функция вызывается без него (используется default).
- **Несошедшиеся точки не пропускаются молча**: в основном алгоритме `calculate_txy`/`calculate_pxy` любая ошибка точки приводит к `RuntimeError` с указанием `x1` и причины; в `compare_with_experiment` ошибки точек перехватываются и учитываются как пропущенные.
- **UNIFAC и `thermo`**: в `_bubble_fugacity_residuals` жидкая фаза пересоздаётся на каждом вызове для UNIFAC_PR (обход проблемы `GibbsExcessLiquid.to()`). Не заменяйте это кэшированием без проверки версии `thermo`.
- **PR-корни**: проверяются `liquid.phase == "l"` и `gas.phase == "g"`, иначе точка отбрасывается; без этого возможны ложные решения.
- **Продолжение ветви**: для внутренних точек не вызывается `FlashVL.flash`; используются guess из предыдущей точки и Wilson-оценка. Это принципиально для устойчивости полярных смесей.
- **Python в Windows**: встроенный Python (pybind11) не используется для параллельного подбора — только для расчётов. Подбор идёт через `QProcess` и настоящий `python.exe`, иначе `multiprocessing` в Windows пытался бы запускать `VLEStudio.exe` как интерпретатор.
- **`fit_kij_cli.py` и multiprocessing**: при `workers>1` дочерние процессы импортируют главный модуль; в скрипте нет побочного кода на верхнем уровне, а `main()` вызывается только под `if __name__ == "__main__"`.
- **MAD на неполных данных**: `compare_with_experiment` считает средние только по успешным точкам (`point_count` может быть меньше `requested_point_count`); при нуле успешных метрики `None`.
- **SQLite**: внешние ключи не включены; при удалении диаграммы нужно удалять `diagram_points` вручную (сделано в `showDiagramHistory`). Миграции `ALTER TABLE` выполняются каждый запуск, ошибки дублирования столбцов игнорируются.
- **Исторические имена полей**: `feed_ethanol` и др. в `calculations` — это компоненты 1 и 2 для любой смеси; подписи в UI/CSV/подробностях формируются по `mixture`.
- **Диапазон осей**: пользовательские значения не перезаписываются после расчёта; если кривая не помещается в диапазон, она обрезается в `DiagramWidget` (clipRect). Изменение диапазона после расчёта не сбрасывает диаграмму, а смена режима/смеси сбрасывает.
- **Смена модели** не очищает уже показанный результат (обновляется только подпись `k_ij`); для пересчёта нужно нажать «Рассчитать».
- **QProcess и временный файл**: `QTemporaryFile` создаётся, открывается и закрывается; Python пишет по этому пути; после чтения оба объекта удаляются через `deleteLater`. При `FailedToStart` очистка выполняется в обработчике `errorOccurred`.
- **Отладочные/устаревшие функции**: `calculate_pr`, `calculate_gamma_phi`, `calculate_bubble_point_gamma_phi`, `_clamp_vapor_composition` не используются GUI; не удаляйте их без проверки тестов и демо-запуска.
- **Локальные графики/анализ**: `python vle_analysis.py` рассчитан на запуск из каталога `python` (плоские импорты) и создаёт `data/fit_comparison_<mix>.png`; для импорта из корня нужен `PYTHONPATH=python`.
