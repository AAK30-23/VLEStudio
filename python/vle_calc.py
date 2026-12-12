import math

from scipy.optimize import brentq

from thermo import GibbsExcessLiquid
from thermo.unifac import UNIFAC, DOUFSG, DOUFIP2016

from thermo import (
    ChemicalConstantsPackage,
    CEOSGas,
    CEOSLiquid,
    PRMIX,
    FlashVL,
)

def calculate_pr(T=350.0, P=101325.0, x_ethanol=0.5):
    """
    Тестовый расчёт равновесия этанол–вода
    по модели Peng–Robinson.

    T — температура, K
    P — давление, Pa
    x_ethanol — мольная доля этанола в исходном составе
    """
    if not 0.0 < x_ethanol < 1.0:
        raise ValueError("Мольная доля должна быть между 0 и 1")

    constants, properties = ChemicalConstantsPackage.from_IDs(
        ["ethanol", "water"]
    )

    eos_kwargs = {
        "Tcs": constants.Tcs,
        "Pcs": constants.Pcs,
        "omegas": constants.omegas,
        "kijs": [[0.0, 0.0], [0.0, 0.0]],
    }

    gas = CEOSGas(
        PRMIX,
        eos_kwargs=eos_kwargs,
        HeatCapacityGases=properties.HeatCapacityGases,
    )

    liquid = CEOSLiquid(
        PRMIX,
        eos_kwargs=eos_kwargs,
        HeatCapacityGases=properties.HeatCapacityGases,
    )

    flasher = FlashVL(
        constants,
        properties,
        gas=gas,
        liquid=liquid,
    )

    zs = [x_ethanol, 1.0 - x_ethanol]
    state = flasher.flash(T=T, P=P, zs=zs)

    return {
        "temperature_K": state.T,
        "pressure_Pa": state.P,
        "phase_count": state.phase_count,
        "feed": zs,
        "liquid": (
            list(state.liquid0.zs)
            if state.liquid_count > 0
            else None
        ),
        "vapor": (
            list(state.gas.zs)
            if state.gas_count > 0
            else None
        ),
        "vapor_fraction": state.VF,
    }


def calculate_gamma_phi(T=350.0, P=101325.0, x_ethanol=0.5):
    """
    Расчёт равновесия этанол–вода по модели gamma-phi:
    жидкость — UNIFAC Dortmund,
    пар — Peng–Robinson.

    T — температура, K
    P — давление, Pa
    x_ethanol — мольная доля этанола в исходном составе
    """
    if not 0.0 < x_ethanol < 1.0:
        raise ValueError("Мольная доля должна быть между 0 и 1")

    constants, properties = ChemicalConstantsPackage.from_IDs(
        ["ethanol", "water"]
    )

    zs = [x_ethanol, 1.0 - x_ethanol]

    eos_kwargs = {
        "Tcs": constants.Tcs,
        "Pcs": constants.Pcs,
        "omegas": constants.omegas,
        "kijs": [[0.0, 0.0], [0.0, 0.0]],
    }

    gas = CEOSGas(
        PRMIX,
        eos_kwargs=eos_kwargs,
        HeatCapacityGases=properties.HeatCapacityGases,
    )

    GE = UNIFAC.from_subgroups(
        chemgroups=constants.UNIFAC_Dortmund_groups,
        version=1,
        T=T,
        xs=zs,
        interaction_data=DOUFIP2016,
        subgroups=DOUFSG,
    )

    liquid = GibbsExcessLiquid(
        VaporPressures=properties.VaporPressures,
        HeatCapacityGases=properties.HeatCapacityGases,
        VolumeLiquids=properties.VolumeLiquids,
        GibbsExcessModel=GE,
        equilibrium_basis="Psat",
        caloric_basis="Psat",
        T=T,
        P=P,
        zs=zs,
    )

    flasher = FlashVL(
        constants,
        properties,
        liquid=liquid,
        gas=gas,
    )

    state = flasher.flash(T=T, P=P, zs=zs)

    return {
        "temperature_K": state.T,
        "pressure_Pa": state.P,
        "phase_count": state.phase_count,
        "feed": zs,
        "liquid": (
            list(state.liquid0.zs)
            if state.liquid_count > 0
            else None
        ),
        "vapor": (
            list(state.gas.zs)
            if state.gas_count > 0
            else None
        ),
        "vapor_fraction": state.VF,
    }

def calculate_bubble_point_gamma_phi(
    P=101325.0,
    x_ethanol=0.5,
    T_guess=350.0,
):
    """
    Расчёт температуры начала кипения смеси этанол–вода
    по модели gamma-phi.

    P — давление, Pa
    x_ethanol — мольная доля этанола в жидкости
    T_guess — начальная температура для настройки модели, K
    """
    if P <= 0:
        raise ValueError("Давление должно быть положительным")

    if not 0.0 <= x_ethanol <= 1.0:
        raise ValueError("Мольная доля должна быть от 0 до 1")

    constants, properties = ChemicalConstantsPackage.from_IDs(
        ["ethanol", "water"]
    )

    zs = [x_ethanol, 1.0 - x_ethanol]

    eos_kwargs = {
        "Tcs": constants.Tcs,
        "Pcs": constants.Pcs,
        "omegas": constants.omegas,
        "kijs": [[0.0, 0.0], [0.0, 0.0]],
    }

    gas = CEOSGas(
        PRMIX,
        eos_kwargs=eos_kwargs,
        HeatCapacityGases=properties.HeatCapacityGases,
    )

    GE = UNIFAC.from_subgroups(
        chemgroups=constants.UNIFAC_Dortmund_groups,
        version=1,
        T=T_guess,
        xs=zs,
        interaction_data=DOUFIP2016,
        subgroups=DOUFSG,
    )

    liquid = GibbsExcessLiquid(
        VaporPressures=properties.VaporPressures,
        HeatCapacityGases=properties.HeatCapacityGases,
        VolumeLiquids=properties.VolumeLiquids,
        GibbsExcessModel=GE,
        equilibrium_basis="Psat",
        caloric_basis="Psat",
        T=T_guess,
        P=P,
        zs=zs,
    )

    flasher = FlashVL(
        constants,
        properties,
        liquid=liquid,
        gas=gas,
    )

    state = flasher.flash(P=P, VF=0.0, zs=zs)

    return {
        "temperature_K": state.T,
        "temperature_C": state.T - 273.15,
        "pressure_Pa": state.P,
        "liquid": list(state.liquid0.zs) if state.liquid_count else None,
        "vapor": list(state.gas.zs) if state.gas_count else None,
    }


# Коды смесей и соответствующие им компоненты thermo
MIXTURES = {
    "ETHANOL_WATER": ("ethanol", "water"),
    "ACETONE_CHLOROFORM": ("acetone", "chloroform"),
}

# Коды поддерживаемых термодинамических моделей
MODELS = ("PR", "UNIFAC_PR")


def _validate_mixture_and_model(mixture, model):
    """Проверяет коды смеси и модели, возвращает компоненты смеси."""
    if mixture not in MIXTURES:
        raise ValueError(
            "Неизвестная смесь: {!r}. Допустимые значения: {}".format(
                mixture, ", ".join(sorted(MIXTURES))
            )
        )

    if model not in MODELS:
        raise ValueError(
            "Неизвестная модель: {!r}. Допустимые значения: {}".format(
                model, ", ".join(MODELS)
            )
        )

    return MIXTURES[mixture]


def _validate_number(value, name, positive=True):
    """Проверяет, что значение является положительным числом."""
    if not isinstance(value, (int, float)) or isinstance(value, bool):
        raise ValueError("{} должно быть числом".format(name))

    if positive and value <= 0.0:
        raise ValueError("{} должно быть положительным".format(name))


def _create_flasher(
    constants,
    properties,
    model,
    temperature,
    pressure,
    zs,
    kij=0.0,
):
    """
    Создаёт объект FlashVL для заданной модели.

    Модель PR — уравнение Peng–Robinson для обеих фаз (phi-phi).
    Модель UNIFAC_PR — UNIFAC Dortmund для жидкости и Peng–Robinson
    для пара (gamma-phi).

    kij — параметр бинарного взаимодействия для Peng–Robinson.
    """
    eos_kwargs = {
        "Tcs": constants.Tcs,
        "Pcs": constants.Pcs,
        "omegas": constants.omegas,
        "kijs": [[0.0, kij], [kij, 0.0]],
    }

    gas = CEOSGas(
        PRMIX,
        eos_kwargs=eos_kwargs,
        HeatCapacityGases=properties.HeatCapacityGases,
    )

    if model == "PR":
        liquid = CEOSLiquid(
            PRMIX,
            eos_kwargs=eos_kwargs,
            HeatCapacityGases=properties.HeatCapacityGases,
        )
    else:
        GE = UNIFAC.from_subgroups(
            chemgroups=constants.UNIFAC_Dortmund_groups,
            version=1,
            T=temperature,
            xs=zs,
            interaction_data=DOUFIP2016,
            subgroups=DOUFSG,
        )

        liquid = GibbsExcessLiquid(
            VaporPressures=properties.VaporPressures,
            HeatCapacityGases=properties.HeatCapacityGases,
            VolumeLiquids=properties.VolumeLiquids,
            GibbsExcessModel=GE,
            equilibrium_basis="Psat",
            caloric_basis="Psat",
            T=temperature,
            P=pressure,
            zs=zs,
        )

    return FlashVL(
        constants,
        properties,
        liquid=liquid,
        gas=gas,
    )


def _validate_bubble_state(state, x1, tolerance=1e-5):
    """
    Проверяет, что FlashVL действительно вернул двухфазную точку кипения.

    Для бинарного равновесия должны одновременно выполняться:
    - присутствуют жидкая и паровая фазы;
    - состав жидкости совпадает с заданным x;
    - составы фаз нормированы и физически допустимы;
    - фугитивности каждого присутствующего компонента совпадают.

    Это не позволяет принять однофазное состояние или ошибочную ветвь
    FlashVL за точку фазового равновесия.
    """
    if state.gas is None or state.liquid0 is None:
        raise RuntimeError("FlashVL не вернул обе фазы")

    if state.gas_count != 1 or state.liquid_count != 1:
        raise RuntimeError(
            "Ожидались одна жидкая и одна паровая фазы; "
            "получено gas_count={}, liquid_count={}".format(
                state.gas_count, state.liquid_count
            )
        )

    liquid_zs = [float(value) for value in state.liquid0.zs]
    vapor_zs = [float(value) for value in state.gas.zs]

    if len(liquid_zs) != 2 or len(vapor_zs) != 2:
        raise RuntimeError("Ожидался бинарный состав фаз")

    if abs(sum(liquid_zs) - 1.0) > tolerance:
        raise RuntimeError("Состав жидкой фазы не нормирован")
    if abs(sum(vapor_zs) - 1.0) > tolerance:
        raise RuntimeError("Состав паровой фазы не нормирован")

    if any(value < -tolerance or value > 1.0 + tolerance
           for value in liquid_zs + vapor_zs):
        raise RuntimeError("Получен нефизический состав фазы")

    if abs(liquid_zs[0] - x1) > tolerance:
        raise RuntimeError(
            "Состав жидкой фазы не соответствует заданному x1: "
            "{:.8f} вместо {:.8f}".format(liquid_zs[0], x1)
        )

    if not math.isfinite(float(state.T)) or not math.isfinite(float(state.P)):
        raise RuntimeError("FlashVL вернул неконечные T или P")

    liquid_f = [float(value) for value in state.liquid0.fugacities()]
    vapor_f = [float(value) for value in state.gas.fugacities()]

    for index, (f_liquid, f_vapor) in enumerate(zip(liquid_f, vapor_f)):
        # На чистом конце нулевой компонент не участвует в равновесном
        # условии; для присутствующих компонентов проверяем ln(fL/fV).
        if liquid_zs[index] <= tolerance and vapor_zs[index] <= tolerance:
            continue
        if (not math.isfinite(f_liquid) or not math.isfinite(f_vapor)
                or f_liquid <= 0.0 or f_vapor <= 0.0):
            raise RuntimeError(
                "Неположительная фугитивность компонента {}".format(index + 1)
            )

        residual = abs(math.log(f_liquid / f_vapor))
        if residual > 1e-4:
            raise RuntimeError(
                "Невязка равновесия по фугитивности компонента {} "
                "слишком велика: {:.3e}".format(index + 1, residual)
            )

    y1 = vapor_zs[0]
    if not 0.0 <= y1 <= 1.0:
        raise RuntimeError("Мольная доля компонента в паре вне [0, 1]")

    return y1


def _bubble_temperature(
    constants,
    properties,
    model,
    pressure_Pa,
    x1,
    temperature_guess,
    kij=0.0,
):
    """Температура кипения и состав пара при заданных P и составе жидкости."""
    zs = [float(x1), 1.0 - float(x1)]
    flasher = _create_flasher(
        constants,
        properties,
        model,
        temperature_guess,
        pressure_Pa,
        zs,
        kij=kij,
    )

    state = flasher.flash(P=pressure_Pa, VF=0.0, zs=zs)
    y1 = _validate_bubble_state(state, x1)
    return float(state.T), y1


def _bubble_pressure(
    constants,
    properties,
    model,
    temperature_K,
    x1,
    pressure_guess=101325.0,
    kij=0.0,
):
    """Давление кипения и состав пара при заданных T и составе жидкости."""
    zs = [float(x1), 1.0 - float(x1)]
    flasher = _create_flasher(
        constants,
        properties,
        model,
        temperature_K,
        pressure_guess,
        zs,
        kij=kij,
    )

    state = flasher.flash(T=temperature_K, VF=0.0, zs=zs)
    y1 = _validate_bubble_state(state, x1)
    return float(state.P), y1


def _detect_azeotrope(xs, ys, values, evaluate=None):
    """
    Уточняет внутренние корни y1(x1)-x1=0 повторным flash-расчётом.

    Чистые компоненты x=0 и x=1 не считаются азеотропами. Если функция
    равновесия недоступна, интерполяция не используется: лучше вернуть
    отсутствие подтверждённого азеотропа, чем сообщить ложную точку.
    """
    if evaluate is None or len(xs) < 3:
        return None

    candidates = []
    for index in range(1, len(xs) - 1):
        left_x = float(xs[index - 1])
        right_x = float(xs[index])
        left_d = float(ys[index - 1]) - left_x
        right_d = float(ys[index]) - right_x

        if abs(left_d) <= 1e-10 and 0.0 < left_x < 1.0:
            candidates.append((left_x, left_x))
        elif left_d * right_d < 0.0:
            candidates.append((left_x, right_x))

    # Последний внутренний узел тоже может совпасть с азеотропом.
    if len(xs) >= 2:
        x = float(xs[-2])
        if 0.0 < x < 1.0 and abs(float(ys[-2]) - x) <= 1e-10:
            candidates.append((x, x))

    for left_x, right_x in candidates:
        try:
            if left_x == right_x:
                x_az = left_x
            else:
                x_az = brentq(
                    lambda x: float(evaluate(x)[1]) - x,
                    left_x,
                    right_x,
                    xtol=1e-10,
                    rtol=1e-10,
                    maxiter=50,
                )

            value_az, y_az = evaluate(x_az)
            if abs(float(y_az) - x_az) <= 1e-7:
                return float(value_az), float(x_az)
        except Exception:
            # Не сообщаем неподтверждённый корень, если flash в интервале
            # неустойчив или не сходится.
            continue

    return None

def _composition_grid(n_points):
    """Равномерная сетка мольных долей первого компонента от 0 до 1."""
    return [i / (n_points - 1) for i in range(n_points)]


def _clamp_vapor_composition(y1, x1):
    """Ограничивает состав пара диапазоном [0, 1] и чистыми концами."""
    if x1 <= 0.0:
        return 0.0

    if x1 >= 1.0:
        return 1.0

    return min(max(y1, 0.0), 1.0)


def _temperature_guess(properties):
    """Средняя нормальная температура кипения компонентов, K."""
    boiling_points = [
        vapor_pressure.Tb
        for vapor_pressure in properties.VaporPressures
        if vapor_pressure.Tb is not None
    ]

    if not boiling_points:
        return 350.0

    return float(sum(boiling_points) / len(boiling_points))


def _detect_azeotrope(xs, ys, values, evaluate=None):
    """
    Ищет азеотропную точку по изменению знака разности y1 - x1.

    xs, ys — составы жидкости и пара, values — температуры или давления.
    evaluate(x) необязательно выполняет расчёт равновесия при заданном
    составе жидкости и возвращает (температура или давление, y1);
    используется только для проверки крайних интервалов.

    Возвращает (значение, x1) или None, если азеотроп не найден.
    """
    points = [
        [x, y - x, value]
        for x, y, value in zip(xs, ys, values)
    ]

    # На границах составов y1 = x1, но азеотропом чистые компоненты
    # не являются. Проверяем середину крайних интервалов, чтобы
    # не пропустить азеотроп вблизи чистого компонента.
    if evaluate is not None and len(points) >= 3:
        probes = [
            0.5 * (points[0][0] + points[1][0]),
            0.5 * (points[-1][0] + points[-2][0]),
        ]

        for x_probe in probes:
            try:
                value, y_probe = evaluate(x_probe)
            except Exception:
                continue

            points.append([x_probe, y_probe - x_probe, value])

        points.sort(key=lambda point: point[0])

    # В чистых компонентах азеотропа нет, а разность y1 - x1 там равна
    # нулю лишь приближённо. Обнуляем её, чтобы не получить ложное
    # пересечение у самой границы состава.
    points[0][1] = 0.0
    points[-1][1] = 0.0

    best = None

    for left, right in zip(points, points[1:]):
        x_left, difference_left, value_left = left
        x_right, difference_right, value_right = right

        if difference_left * difference_right >= 0.0:
            continue

        fraction = difference_left / (
            difference_left - difference_right
        )

        x_az = x_left + fraction * (x_right - x_left)
        value_az = value_left + fraction * (value_right - value_left)

        # Из нескольких пересечений выбираем наиболее плавное:
        # у азеотропа кривые подходят к диагонали почти касаясь.
        scale = abs(difference_left) + abs(difference_right)

        if best is None or scale < best[0]:
            best = (scale, value_az, x_az)

    if best is None:
        return None

    return best[1], best[2]


def calculate_txy(
    temperature_min_K,
    temperature_max_K,
    pressure_Pa,
    n_points=51,
    mixture="ETHANOL_WATER",
    model="PR",
    kij=0.0,
):
    """
    Расчёт диаграммы T–x–y при заданном давлении.

    temperature_min_K, temperature_max_K — границы диапазона температур
    диаграммы, K (используются для проверки аргументов; расчётные точки
    строятся по составу жидкости).

    pressure_Pa — давление, Pa.
    n_points — количество точек по составу жидкости.
    mixture — код смеси: ETHANOL_WATER или ACETONE_CHLOROFORM.
    model — код модели: PR или UNIFAC_PR.
    kij — параметр бинарного взаимодействия для Peng–Robinson.

    Возвращает словарь:
        {
            "temperature_K": [...],
            "x1": [...],
            "y1": [...],
            "azeotrope": {"temperature_K": ..., "x1": ...} или None
        }
    """
    _validate_number(temperature_min_K, "Минимальная температура")
    _validate_number(temperature_max_K, "Максимальная температура")
    _validate_number(pressure_Pa, "Давление")

    if temperature_min_K >= temperature_max_K:
        raise ValueError(
            "Минимальная температура должна быть меньше максимальной"
        )

    if not isinstance(n_points, int) or isinstance(n_points, bool):
        raise ValueError("Количество точек должно быть целым числом")

    if n_points < 2:
        raise ValueError("Количество точек должно быть не меньше 2")

    components = _validate_mixture_and_model(mixture, model)

    constants, properties = ChemicalConstantsPackage.from_IDs(
        list(components)
    )

    temperature_guess = _temperature_guess(properties)

    temperatures = []
    xs = []
    ys = []
    current_guess = temperature_guess

    for x1 in _composition_grid(n_points):
        try:
            temperature, y1 = _bubble_temperature(
                constants,
                properties,
                model,
                pressure_Pa,
                x1,
                current_guess,
                kij=kij,
            )
        except Exception as error:
            raise RuntimeError(
                "Диаграмма T–x–y не построена: недостоверная или "
                "несошедшаяся точка при x1={:.6f}: {}".format(x1, error)
            ) from error

        temperatures.append(temperature)
        xs.append(float(x1))
        ys.append(float(y1))
        # Продолжение по предыдущей успешной температуре помогает
        # удерживать одну и ту же физическую ветвь решения.
        current_guess = temperature

    azeotrope = _detect_azeotrope(
        xs,
        ys,
        temperatures,
        lambda x: _bubble_temperature(
            constants,
            properties,
            model,
            pressure_Pa,
            x,
            current_guess,
            kij=kij,
        ),
    )

    return {
        "temperature_K": temperatures,
        "x1": xs,
        "y1": ys,
        "azeotrope": (
            {
                "temperature_K": azeotrope[0],
                "x1": azeotrope[1],
            }
            if azeotrope is not None
            else None
        ),
    }


def calculate_pxy(
    temperature_K,
    pressure_min_Pa,
    pressure_max_Pa,
    n_points=51,
    mixture="ETHANOL_WATER",
    model="PR",
    kij=0.0,
):
    """
    Расчёт диаграммы P–x–y при заданной температуре.

    temperature_K — температура, K.
    pressure_min_Pa, pressure_max_Pa — границы диапазона давлений
    диаграммы, Pa (используются для проверки аргументов; расчётные точки
    строятся по составу жидкости).

    n_points — количество точек по составу жидкости.
    mixture — код смеси: ETHANOL_WATER или ACETONE_CHLOROFORM.
    model — код модели: PR или UNIFAC_PR.
    kij — параметр бинарного взаимодействия для Peng–Robinson.

    Возвращает словарь:
        {
            "pressure_Pa": [...],
            "x1": [...],
            "y1": [...],
            "azeotrope": {"pressure_Pa": ..., "x1": ...} или None
        }
    """
    _validate_number(temperature_K, "Температура")
    _validate_number(pressure_min_Pa, "Минимальное давление")
    _validate_number(pressure_max_Pa, "Максимальное давление")

    if pressure_min_Pa >= pressure_max_Pa:
        raise ValueError(
            "Минимальное давление должно быть меньше максимального"
        )

    if not isinstance(n_points, int) or isinstance(n_points, bool):
        raise ValueError("Количество точек должно быть целым числом")

    if n_points < 2:
        raise ValueError("Количество точек должно быть не меньше 2")

    components = _validate_mixture_and_model(mixture, model)

    constants, properties = ChemicalConstantsPackage.from_IDs(
        list(components)
    )

    pressures = []
    xs = []
    ys = []
    current_pressure_guess = 101325.0

    for x1 in _composition_grid(n_points):
        try:
            pressure, y1 = _bubble_pressure(
                constants,
                properties,
                model,
                temperature_K,
                x1,
                pressure_guess=current_pressure_guess,
                kij=kij,
            )
        except Exception as error:
            raise RuntimeError(
                "Диаграмма P–x–y не построена: недостоверная или "
                "несошедшаяся точка при x1={:.6f}: {}".format(x1, error)
            ) from error

        pressures.append(pressure)
        xs.append(float(x1))
        ys.append(float(y1))
        current_pressure_guess = pressure

    azeotrope = _detect_azeotrope(
        xs,
        ys,
        pressures,
        lambda x: _bubble_pressure(
            constants,
            properties,
            model,
            temperature_K,
            x,
            pressure_guess=current_pressure_guess,
            kij=kij,
        ),
    )

    return {
        "pressure_Pa": pressures,
        "x1": xs,
        "y1": ys,
        "azeotrope": (
            {
                "pressure_Pa": azeotrope[0],
                "x1": azeotrope[1],
            }
            if azeotrope is not None
            else None
        ),
    }


def calculate_point(
    T=350.0,
    P=101325.0,
    x1=0.5,
    mixture="ETHANOL_WATER",
    model="PR",
    kij=0.0,
):
    """
    Расчёт равновесия в одной точке для выбранной смеси и модели.

    T — температура, K.
    P — давление, Pa.
    x1 — мольная доля первого компонента в исходном составе.
    mixture — код смеси: ETHANOL_WATER или ACETONE_CHLOROFORM.
    model — код модели: PR или UNIFAC_PR.
    kij — параметр бинарного взаимодействия для Peng–Robinson.

    Возвращает словарь с параметрами состояния и составами фаз.
    """
    _validate_number(T, "Температура")
    _validate_number(P, "Давление")

    if not 0.0 < x1 < 1.0:
        raise ValueError("Мольная доля должна быть между 0 и 1")

    components = _validate_mixture_and_model(mixture, model)

    constants, properties = ChemicalConstantsPackage.from_IDs(
        list(components)
    )

    zs = [x1, 1.0 - x1]

    flasher = _create_flasher(
        constants,
        properties,
        model,
        T,
        P,
        zs,
        kij=kij,
    )

    state = flasher.flash(T=T, P=P, zs=zs)

    return {
        "mixture": mixture,
        "model": model,
        "temperature_K": state.T,
        "pressure_Pa": state.P,
        "phase_count": state.phase_count,
        "feed": zs,
        "liquid": (
            list(state.liquid0.zs)
            if state.liquid_count > 0
            else None
        ),
        "vapor": (
            list(state.gas.zs)
            if state.gas_count > 0
            else None
        ),
        "vapor_fraction": state.VF,
    }


def calculate_azeotrope(
    pressure_Pa=101325.0,
    mixture="ETHANOL_WATER",
    model="PR",
    n_points=101,
    kij=0.0,
):
    """
    Определяет азеотропную точку при заданном давлении.

    Возвращает словарь с температурой, составом и давлением азеотропа
    или None, если азеотроп в выбранной модели отсутствует.
    """
    _validate_number(pressure_Pa, "Давление")

    result = calculate_txy(
        250.0,
        700.0,
        pressure_Pa,
        n_points,
        mixture,
        model,
        kij=kij,
    )

    azeotrope = result["azeotrope"]

    if azeotrope is None:
        return None

    return {
        "temperature_K": azeotrope["temperature_K"],
        "pressure_Pa": pressure_Pa,
        "x1": azeotrope["x1"],
    }


if __name__ == "__main__":
    result = calculate_pr()

    print("Модель: Peng–Robinson (phi-phi)")
    print(f"Температура: {result['temperature_K']:.2f} K")
    print(f"Давление: {result['pressure_Pa']:.2f} Pa")
    print(f"Количество фаз: {result['phase_count']}")
    print(f"Исходный состав: {result['feed']}")
    print(f"Состав жидкости: {result['liquid']}")
    print(f"Состав пара: {result['vapor']}")
    print(f"Доля пара: {result['vapor_fraction']}")
