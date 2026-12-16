import math

from chemicals import CAS_from_any, search_chemical
from scipy.optimize import brentq, least_squares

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
    "AMMONIA_BUTANOL": ("ammonia", "1-butanol"),
}

# Коды поддерживаемых термодинамических моделей
MODELS = ("PR", "UNIFAC_PR")

# Доступные модели для каждой смеси.
# В базе thermo для аммиака отсутствуют группы UNIFAC
# (UNIFAC_Dortmund_groups == {}), поэтому UNIFAC_PR для AMMONIA_BUTANOL недоступна.
MIXTURE_MODELS = {
    "ETHANOL_WATER": ("PR", "UNIFAC_PR"),
    "ACETONE_CHLOROFORM": ("PR", "UNIFAC_PR"),
    "AMMONIA_BUTANOL": ("PR",),
}

# PR requires a binary interaction parameter for strongly polar mixtures.
# ETHANOL_WATER was calibrated against the bundled 43-point VLE dataset.
# Passing kij=0.0 explicitly still selects the unadjusted PR model.
DEFAULT_KIJ = {
    "ETHANOL_WATER": -0.095,
    "ACETONE_CHLOROFORM": 0.0,
    "AMMONIA_BUTANOL": 0.0,
}


_BUILTIN_CAS_PAIRS = None


def _canonicalize_cas(identifier):
    """Приводит CAS-номер (или имя/ID) к каноническому CAS и метаданным."""
    text = str(identifier).strip()

    if not text:
        raise ValueError("Не указан CAS-номер вещества")

    try:
        cas = CAS_from_any(text)
        metadata = search_chemical(cas)
    except Exception as error:
        raise ValueError(
            "Вещество {!r} не найдено в базе thermo: {}".format(
                identifier, error
            )
        ) from error

    return cas, metadata


def resolve_component(identifier):
    """
    Проверяет вещество по CAS-номеру (или имени/ID) в базе thermo.

    Возвращает словарь: cas, name, formula, unifac_available.
    Используется интерфейсом при вводе CAS-номеров.
    """
    cas, metadata = _canonicalize_cas(identifier)

    try:
        constants, properties = ChemicalConstantsPackage.from_IDs([cas])
    except Exception as error:
        raise ValueError(
            "Для вещества с CAS {!r} нет данных в thermo: {}".format(
                identifier, error
            )
        ) from error

    groups = (
        constants.UNIFAC_Dortmund_groups[0]
        if constants.UNIFAC_Dortmund_groups
        else {}
    )

    return {
        "cas": cas,
        "name": metadata.common_name or metadata.iupac_name or cas,
        "formula": metadata.formula,
        "unifac_available": bool(groups),
    }


def _parse_cas_mixture(mixture):
    """Разбирает спецификацию смеси вида 'CAS:<cas1>|<cas2>'."""
    if not isinstance(mixture, str) or not mixture.startswith("CAS:"):
        return None

    parts = mixture[4:].split("|")

    if (len(parts) != 2 or not parts[0].strip()
            or not parts[1].strip()):
        raise ValueError(
            "Некорректный формат смеси: ожидается 'CAS:<cas1>|<cas2>'"
        )

    return parts[0].strip(), parts[1].strip()


def _builtin_cas_pairs():
    """Словарь (CAS1, CAS2) -> код встроенной смеси (для канонизации)."""
    global _BUILTIN_CAS_PAIRS

    if _BUILTIN_CAS_PAIRS is None:
        pairs = {}
        for code, components in MIXTURES.items():
            cas1 = CAS_from_any(components[0])
            cas2 = CAS_from_any(components[1])
            pairs[(cas1, cas2)] = code
        _BUILTIN_CAS_PAIRS = pairs

    return _BUILTIN_CAS_PAIRS


def _resolve_mixture_spec(mixture):
    """
    Возвращает (components, builtin_code) для кода смеси или строки
    'CAS:<cas1>|<cas2>'.

    Для пары, совпадающей с встроенной смесью (в том же порядке),
    возвращается код встроенной смеси, чтобы работали калиброванные
    значения k_ij и экспериментальные данные. Для остальных пар
    компонентами служат канонические CAS-номера (thermo их принимает),
    builtin_code равен None.
    """
    if mixture in MIXTURES:
        return MIXTURES[mixture], mixture

    cas_pair = _parse_cas_mixture(mixture)

    if cas_pair is None:
        raise ValueError(
            "Неизвестная смесь: {!r}. Допустимые значения: {} "
            "или строка 'CAS:<cas1>|<cas2>'".format(
                mixture, ", ".join(sorted(MIXTURES))
            )
        )

    cas1, _ = _canonicalize_cas(cas_pair[0])
    cas2, _ = _canonicalize_cas(cas_pair[1])

    if cas1 == cas2:
        raise ValueError(
            "Компоненты смеси должны быть разными веществами"
        )

    builtin_code = _builtin_cas_pairs().get((cas1, cas2))

    if builtin_code is not None:
        return MIXTURES[builtin_code], builtin_code

    return (cas1, cas2), None


def _allowed_models(components, builtin_code):
    """Модели, допустимые для смеси с данными компонентами."""
    if builtin_code is not None:
        return MIXTURE_MODELS[builtin_code]

    constants, _ = ChemicalConstantsPackage.from_IDs(list(components))
    groups = constants.UNIFAC_Dortmund_groups

    if groups and all(bool(group_dict) for group_dict in groups):
        return ("PR", "UNIFAC_PR")

    return ("PR",)


def available_models(mixture):
    """Возвращает кортеж доступных моделей для кода/спецификации смеси."""
    components, builtin_code = _resolve_mixture_spec(mixture)
    return _allowed_models(components, builtin_code)


def _resolve_kij(mixture, model, kij):
    if kij is None:
        _, builtin_code = _resolve_mixture_spec(mixture)

        if builtin_code is not None and model == "PR":
            value = DEFAULT_KIJ[builtin_code]
        else:
            value = 0.0
    else:
        value = kij

    _validate_number(value, "kij", positive=False)
    return float(value)


def _validate_mixture_and_model(mixture, model):
    """Проверяет коды смеси и модели, возвращает компоненты смеси."""
    if model not in MODELS:
        raise ValueError(
            "Неизвестная модель: {!r}. Допустимые значения: {}".format(
                model, ", ".join(MODELS)
            )
        )

    components, builtin_code = _resolve_mixture_spec(mixture)
    allowed_models = _allowed_models(components, builtin_code)

    if model not in allowed_models:
        if model == "UNIFAC_PR":
            constants, _ = ChemicalConstantsPackage.from_IDs(
                list(components)
            )
            missing = [
                component
                for component, groups in zip(
                    components,
                    constants.UNIFAC_Dortmund_groups,
                )
                if not groups
            ]

            if missing:
                reason = (
                    "в базе thermo отсутствуют группы UNIFAC для "
                    "компонентов: " + ", ".join(missing)
                )
            else:
                reason = "модель не предусмотрена для этой смеси"
        else:
            reason = "модель не предусмотрена для этой смеси"

        raise ValueError(
            "Модель {} недоступна для смеси {} (доступны: {}): {}".format(
                model,
                mixture,
                ", ".join(allowed_models),
                reason,
            )
        )

    return components


def _validate_number(value, name, positive=True):
    """Проверяет, что значение является положительным числом."""
    if not isinstance(value, (int, float)) or isinstance(value, bool):
        raise ValueError("{} должно быть числом".format(name))

    if not math.isfinite(float(value)):
        raise ValueError("{} должно быть конечным числом".format(name))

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

    # Initialize EOS phases at the requested state rather than relying on
    # generic defaults. These objects are reused by Phase.to() in the
    # fugacity calculations for every bubble-point candidate.
    gas = CEOSGas(
        PRMIX,
        eos_kwargs=eos_kwargs,
        HeatCapacityGases=properties.HeatCapacityGases,
        T=float(temperature),
        P=float(pressure),
        zs=list(zs),
    )

    if model == "PR":
        liquid = CEOSLiquid(
            PRMIX,
            eos_kwargs=eos_kwargs,
            HeatCapacityGases=properties.HeatCapacityGases,
            T=float(temperature),
            P=float(pressure),
            zs=list(zs),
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


def _bubble_fugacity_residuals(
    flasher, T, P, xs, y1, model, constants, properties
):
    """Логарифмические невязки равенства фугитивностей двух компонентов."""
    ys = [float(y1), 1.0 - float(y1)]
    if model == "UNIFAC_PR":
        # GibbsExcessLiquid.to() в используемой версии thermo может обращаться
        # к неинициализированному const_phase/sln при изменении T или состава.
        # Пересоздаём UNIFAC и жидкую фазу для каждой пробной точки явно.
        GE = UNIFAC.from_subgroups(
            chemgroups=constants.UNIFAC_Dortmund_groups,
            version=1,
            T=float(T),
            xs=xs,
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
            T=float(T),
            P=float(P),
            zs=xs,
        )
    else:
        liquid = flasher.liquid.to(T=float(T), P=float(P), zs=xs)
    gas = flasher.gas.to(T=float(T), P=float(P), zs=ys)
    liquid_f = [float(value) for value in liquid.fugacities()]
    vapor_f = [float(value) for value in gas.fugacities()]

    residuals = []
    for index, (f_liquid, f_vapor) in enumerate(zip(liquid_f, vapor_f)):
        if xs[index] <= 1e-12 and ys[index] <= 1e-12:
            residuals.append(0.0)
            continue
        if (not math.isfinite(f_liquid) or not math.isfinite(f_vapor)
                or f_liquid <= 0.0 or f_vapor <= 0.0):
            raise RuntimeError(
                "Некорректная фугитивность компонента {}".format(index + 1)
            )
        residuals.append(math.log(f_liquid / f_vapor))
    return residuals


def _wilson_vapor_guess(constants, temperature_K, pressure_Pa, xs):
    """Wilson K-value estimate used only as a numerical initial guess."""
    T = float(temperature_K)
    P = float(pressure_Pa)
    if T <= 0.0 or P <= 0.0:
        raise ValueError("T и P должны быть положительными")

    log_K = []
    for Tc, Pc, omega in zip(constants.Tcs, constants.Pcs, constants.omegas):
        value = math.log(float(Pc) / P) + 5.373 * (1.0 + float(omega)) * (
            1.0 - float(Tc) / T
        )
        log_K.append(max(min(value, 50.0), -50.0))

    K = [math.exp(value) for value in log_K]
    terms = [float(xs[i]) * K[i] for i in range(2)]
    total = sum(terms)
    if not math.isfinite(total) or total <= 0.0:
        return min(max(float(xs[0]), 1e-8), 1.0 - 1e-8)
    return min(max(terms[0] / total, 1e-8), 1.0 - 1e-8)



def _pr_bubble_log_residual(
    flasher, temperature_K, pressure_Pa, xs, vapor_guess,
):
    """
    Bubble-point residual for a phi-phi PR model.

    For a fixed liquid composition, iterate the vapor composition from
    y_i proportional to x_i*phi_i^L/phi_i^V. The scalar bubble condition is
    sum(x_i*phi_i^L/phi_i^V) = 1. This avoids solving T/P and y simultaneously,
    which was converging to remote or bound-limited roots for polar mixtures.
    """
    T = float(temperature_K)
    P = float(pressure_Pa)
    liquid = flasher.liquid.to(T=T, P=P, zs=xs)
    if liquid.phase != "l":
        raise RuntimeError("Для PR не существует отдельного жидкого корня EOS")
    lnphis_l = [float(v) for v in liquid.lnphis()]
    y1 = min(max(float(vapor_guess), 1e-12), 1.0 - 1e-12)

    converged = False
    for _ in range(250):
        ys = [y1, 1.0 - y1]
        gas = flasher.gas.to(T=T, P=P, zs=ys)
        # CEOSGas.lnphis() falls back to the liquid root when no vapor root
        # exists. Such a state is not a two-phase equilibrium and must never
        # be accepted as a bubble-point candidate.
        if gas.phase != "g":
            raise RuntimeError("Для PR не существует отдельного парового корня EOS")
        lnphis_v = [float(v) for v in gas.lnphis()]
        log_terms = [
            math.log(float(xs[i])) + lnphis_l[i] - lnphis_v[i]
            for i in range(2)
        ]
        maximum = max(log_terms)
        scaled = [math.exp(value - maximum) for value in log_terms]
        total = sum(scaled)
        target_y1 = scaled[0] / total
        next_y1 = 0.5*y1 + 0.5*target_y1
        if abs(next_y1 - y1) < 1e-12:
            y1 = next_y1
            converged = True
            break
        y1 = next_y1

    if not converged:
        raise RuntimeError(
            "Не сошлась итерация состава пара для PR bubble-point"
        )

    ys = [y1, 1.0 - y1]
    gas = flasher.gas.to(T=T, P=P, zs=ys)
    lnphis_v = [float(v) for v in gas.lnphis()]
    log_terms = [
        math.log(float(xs[i])) + lnphis_l[i] - lnphis_v[i]
        for i in range(2)
    ]
    maximum = max(log_terms)
    log_sum = maximum + math.log(
        sum(math.exp(value - maximum) for value in log_terms)
    )
    return log_sum, y1


def _find_pr_bubble_temperature(
    flasher, state, pressure_Pa, x1, constants,
):
    """Find the continuous PR bubble-temperature root at fixed pressure."""
    xs = [float(x1), 1.0 - float(x1)]
    center = float(state.T)
    lower = max(180.0, center - 120.0)
    upper = min(800.0, center + 120.0)

    def evaluate(T):
        seed = _wilson_vapor_guess(constants, T, pressure_Pa, xs)
        return _pr_bubble_log_residual(
            flasher, T, pressure_Pa, xs, seed
        )[0]

    samples = []
    for index in range(49):
        T = lower + (upper - lower)*index/48.0
        try:
            samples.append((T, evaluate(T)))
        except Exception:
            continue

    brackets = []
    for left, right in zip(samples, samples[1:]):
        if left[1] == 0.0:
            brackets.append((left[0], left[0]))
        elif left[1]*right[1] < 0.0:
            brackets.append((left[0], right[0]))
    if not brackets:
        raise RuntimeError(
            "Не найден интервал корня PR bubble-point по температуре "
            "в диапазоне [{:.3f}, {:.3f}] K".format(lower, upper)
        )

    lo, hi = min(
        brackets, key=lambda pair: abs(0.5*(pair[0] + pair[1]) - center)
    )
    if lo == hi:
        root = lo
    else:
        root = brentq(evaluate, lo, hi, xtol=1e-10, rtol=1e-12, maxiter=150)

    y_seed = _wilson_vapor_guess(constants, root, pressure_Pa, xs)
    _, y1 = _pr_bubble_log_residual(
        flasher, root, pressure_Pa, xs, y_seed
    )
    residuals = _bubble_fugacity_residuals(
        flasher, root, pressure_Pa, xs, y1, "PR", constants, None
    )
    if max(abs(value) for value in residuals) > 1e-7:
        raise RuntimeError(
            "PR bubble-point не прошёл проверку фугитивностей: "
            "max|ln(fL/fV)|={:.3e}".format(
                max(abs(value) for value in residuals)
            )
        )
    return float(root), float(y1)


def _find_pr_bubble_pressure(
    flasher, state, temperature_K, x1, constants,
):
    """Find the continuous PR bubble-pressure root at fixed temperature."""
    xs = [float(x1), 1.0 - float(x1)]
    center = float(state.P)
    lower = max(1.0, center/1000.0)
    upper = min(1e9, center*1000.0)
    log_lower, log_upper = math.log(lower), math.log(upper)

    def evaluate(log_P):
        P = math.exp(float(log_P))
        seed = _wilson_vapor_guess(constants, temperature_K, P, xs)
        return _pr_bubble_log_residual(
            flasher, temperature_K, P, xs, seed
        )[0]

    samples = []
    for index in range(65):
        log_P = log_lower + (log_upper - log_lower)*index/64.0
        try:
            samples.append((log_P, evaluate(log_P)))
        except Exception:
            continue

    brackets = []
    for left, right in zip(samples, samples[1:]):
        if left[1] == 0.0:
            brackets.append((left[0], left[0]))
        elif left[1]*right[1] < 0.0:
            brackets.append((left[0], right[0]))
    if not brackets:
        raise RuntimeError(
            "Не найден интервал корня PR bubble-point по давлению "
            "в диапазоне [{:.3g}, {:.3g}] Pa".format(lower, upper)
        )

    log_center = math.log(center)
    lo, hi = min(
        brackets, key=lambda pair: abs(0.5*(pair[0] + pair[1]) - log_center)
    )
    log_root = (
        lo if lo == hi
        else brentq(evaluate, lo, hi, xtol=1e-12, rtol=1e-12, maxiter=150)
    )
    root = math.exp(log_root)
    y_seed = _wilson_vapor_guess(constants, temperature_K, root, xs)
    _, y1 = _pr_bubble_log_residual(
        flasher, temperature_K, root, xs, y_seed
    )
    residuals = _bubble_fugacity_residuals(
        flasher, temperature_K, root, xs, y1, "PR", constants, None
    )
    if max(abs(value) for value in residuals) > 1e-7:
        raise RuntimeError(
            "PR bubble-point не прошёл проверку фугитивностей: "
            "max|ln(fL/fV)|={:.3e}".format(
                max(abs(value) for value in residuals)
            )
        )
    return float(root), float(y1)


def _refine_bubble_temperature(
    flasher, state, pressure_Pa, x1, model, constants, properties,
    vapor_guess=None,
):
    """
    Уточняет T и y при заданных P и x из двух уравнений f_i^L=f_i^V.

    FlashVL используется как источник начального приближения. Итоговая
    точка определяется повторным решением уравнений равновесия, а не
    промежуточными фазовыми составами из flash-state.
    """
    xs = [float(x1), 1.0 - float(x1)]
    if x1 <= 1e-12:
        return float(state.T), 0.0
    if x1 >= 1.0 - 1e-12:
        return float(state.T), 1.0

    # FlashVL may return a vapor root from a different branch. Wilson K-values
    # provide a composition-aware initial estimate; the fugacity equations below
    # still determine the final equilibrium state.
    y_guess = (
        float(vapor_guess) if vapor_guess is not None
        else _wilson_vapor_guess(constants, state.T, pressure_Pa, xs)
    )
    y_guess = min(max(y_guess, 1e-8), 1.0 - 1e-8)
    # Local continuation trust region: do not allow the nonlinear solver to
    # jump to a remote bubble-point root at the first interior composition.
    temperature_radius = 35.0
    temperature_lower = max(200.0, float(state.T) - temperature_radius)
    temperature_upper = min(800.0, float(state.T) + temperature_radius)

    def residuals(variables):
        T, y1 = variables
        return _bubble_fugacity_residuals(
            flasher, T, pressure_Pa, xs, y1, model, constants, properties
        )

    solution = least_squares(
        residuals,
        x0=[float(state.T), y_guess],
        bounds=([temperature_lower, 1e-12],
                [temperature_upper, 1.0 - 1e-12]),
        xtol=1e-12,
        ftol=1e-12,
        gtol=1e-12,
        max_nfev=300,
        x_scale="jac",
    )
    final_residuals = residuals(solution.x)
    if (not solution.success
            or max(abs(value) for value in final_residuals) > 1e-7):
        raise RuntimeError(
            "Не удалось уточнить bubble-point по фугитивностям: "
            "T={:.6f} K, max|ln(fL/fV)|={:.3e}".format(
                solution.x[0], max(abs(value) for value in final_residuals)
            )
        )
    return float(solution.x[0]), float(solution.x[1])


def _refine_bubble_pressure(
    flasher, state, temperature_K, x1, model, constants, properties,
    vapor_guess=None,
):
    """
    Уточняет P и y при заданных T и x из двух уравнений f_i^L=f_i^V.
    Давление оптимизируется в логарифмической шкале для положительности.
    """
    xs = [float(x1), 1.0 - float(x1)]
    if x1 <= 1e-12:
        return float(state.P), 0.0
    if x1 >= 1.0 - 1e-12:
        return float(state.P), 1.0

    # Estimate vapor composition from component volatility rather than assuming
    # y1 ~= x1, which is especially poor near pure-component endpoints.
    y_guess = (
        float(vapor_guess) if vapor_guess is not None
        else _wilson_vapor_guess(constants, temperature_K, state.P, xs)
    )
    y_guess = min(max(y_guess, 1e-8), 1.0 - 1e-8)
    # Continue the previous pressure branch locally instead of accepting a
    # mathematically converged but disconnected pressure root.
    pressure_center = float(state.P)
    pressure_lower = max(1.0, pressure_center / 4.0)
    pressure_upper = min(1e9, pressure_center * 4.0)

    def residuals(variables):
        log_P, y1 = variables
        P = math.exp(float(log_P))
        return _bubble_fugacity_residuals(
            flasher, temperature_K, P, xs, y1, model, constants, properties
        )

    solution = least_squares(
        residuals,
        x0=[math.log(float(state.P)), y_guess],
        bounds=([math.log(pressure_lower), 1e-12],
                [math.log(pressure_upper), 1.0 - 1e-12]),
        xtol=1e-12,
        ftol=1e-12,
        gtol=1e-12,
        max_nfev=300,
        x_scale="jac",
    )
    final_residuals = residuals(solution.x)
    max_residual = max(abs(value) for value in final_residuals)
    if not solution.success or max_residual > 1e-7:
        raise RuntimeError(
            "Не удалось уточнить bubble-point по фугитивностям: "
            "P={:.6f} Pa, max|ln(fL/fV)|={:.3e}".format(
                math.exp(float(solution.x[0])), max_residual
            )
        )
    return float(math.exp(float(solution.x[0]))), float(solution.x[1])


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
    if abs(float(state.VF)) > 1e-8 or state.gas is None:
        raise RuntimeError(
            "FlashVL не вернул bubble-point (VF={}, gas={})".format(
                state.VF, state.gas is not None
            )
        )
    if any(not math.isfinite(float(value)) for value in (state.T, state.P)):
        raise RuntimeError("FlashVL вернул неконечные T или P")

    if model == "PR" and 1e-12 < x1 < 1.0 - 1e-12:
        return _find_pr_bubble_temperature(
            flasher, state, pressure_Pa, x1, constants
        )
    return _refine_bubble_temperature(
        flasher, state, pressure_Pa, x1, model, constants, properties
    )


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
    if abs(float(state.VF)) > 1e-8 or state.gas is None:
        raise RuntimeError(
            "FlashVL не вернул bubble-point (VF={}, gas={})".format(
                state.VF, state.gas is not None
            )
        )
    if any(not math.isfinite(float(value)) for value in (state.T, state.P)):
        raise RuntimeError("FlashVL вернул неконечные T или P")

    if model == "PR" and 1e-12 < x1 < 1.0 - 1e-12:
        return _find_pr_bubble_pressure(
            flasher, state, temperature_K, x1, constants
        )
    return _refine_bubble_pressure(
        flasher, state, temperature_K, x1, model, constants, properties
    )


def _bubble_temperature_from_guess(
    constants, properties, model, pressure_Pa, x1,
    temperature_guess, vapor_guess, kij=0.0,
):
    """Уточняет bubble-point без повторного запуска FlashVL."""
    from types import SimpleNamespace

    zs = [float(x1), 1.0 - float(x1)]
    flasher = _create_flasher(
        constants, properties, model, temperature_guess, pressure_Pa, zs, kij=kij
    )
    state_guess = SimpleNamespace(
        T=float(temperature_guess),
        P=float(pressure_Pa),
        gas=SimpleNamespace(zs=[float(vapor_guess), 1.0 - float(vapor_guess)]),
    )
    if model == "PR":
        return _find_pr_bubble_temperature(
            flasher, state_guess, pressure_Pa, x1, constants
        )
    return _refine_bubble_temperature(
        flasher, state_guess, pressure_Pa, x1, model, constants, properties,
        vapor_guess=vapor_guess,
    )


def _bubble_pressure_from_guess(
    constants, properties, model, temperature_K, x1,
    pressure_guess, vapor_guess, kij=0.0,
):
    """Уточняет bubble-point без повторного запуска FlashVL."""
    from types import SimpleNamespace

    zs = [float(x1), 1.0 - float(x1)]
    flasher = _create_flasher(
        constants, properties, model, temperature_K, pressure_guess, zs, kij=kij
    )
    state_guess = SimpleNamespace(
        T=float(temperature_K),
        P=float(pressure_guess),
        gas=SimpleNamespace(zs=[float(vapor_guess), 1.0 - float(vapor_guess)]),
    )
    if model == "PR":
        return _find_pr_bubble_pressure(
            flasher, state_guess, temperature_K, x1, constants
        )
    return _refine_bubble_pressure(
        flasher, state_guess, temperature_K, x1, model, constants, properties,
        vapor_guess=vapor_guess,
    )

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
        x = float(xs[index])
        difference = float(ys[index]) - x
        if abs(difference) <= 1e-10:
            candidates.append((x, x))

        next_x = float(xs[index + 1])
        next_difference = float(ys[index + 1]) - next_x
        if difference * next_difference < 0.0:
            candidates.append((x, next_x))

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
        except Exception as error:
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


def calculate_txy(
    temperature_min_K,
    temperature_max_K,
    pressure_Pa,
    n_points=51,
    mixture="ETHANOL_WATER",
    model="PR",
    kij=None,
):
    """
    Расчёт диаграммы T–x–y при заданном давлении.

    temperature_min_K, temperature_max_K — границы диапазона температур
    диаграммы, K (используются для проверки аргументов; расчётные точки
    строятся по составу жидкости).

    pressure_Pa — давление, Pa.
    n_points — количество точек по составу жидкости.
    mixture — код смеси: ETHANOL_WATER, ACETONE_CHLOROFORM или
    AMMONIA_BUTANOL (для неё доступна только модель PR).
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
    kij = _resolve_kij(mixture, model, kij)

    constants, properties = ChemicalConstantsPackage.from_IDs(
        list(components)
    )

    temperature_guess = _temperature_guess(properties)

    temperatures = []
    xs = []
    ys = []
    current_guess = temperature_guess
    current_y_guess = 0.0
    previous_x = 0.0

    for point_index, x1 in enumerate(_composition_grid(n_points)):
        try:
            if point_index == 0 or point_index == n_points - 1:
                # Оба чистых компонента рассчитываются отдельным flash:
                # на концах состава переменная y вырождается в 0 или 1.
                temperature, y1 = _bubble_temperature(
                    constants, properties, model, pressure_Pa, x1,
                    current_guess, kij=kij,
                )
            else:
                # Продолжаем предыдущую bubble-point ветвь напрямую.
                # Повторный FlashVL на каждой сеточной точке способен
                # перескочить на другую корневую ветвь для полярных смесей.
                vapor_guess = (
                    x1 if previous_x <= 1e-12
                    else current_y_guess * x1 / previous_x
                )
                vapor_guess = min(max(vapor_guess, 1e-8), 1.0 - 1e-8)
                temperature, y1 = _bubble_temperature_from_guess(
                    constants, properties, model, pressure_Pa, x1,
                    current_guess, vapor_guess, kij=kij,
                )
        except Exception as error:
            raise RuntimeError(
                "Диаграмма T–x–y не построена: недостоверная или "
                "несошедшаяся точка при x1={:.6f}: {}".format(x1, error)
            ) from error

        temperatures.append(temperature)
        xs.append(float(x1))
        ys.append(float(y1))
        current_guess = temperature
        current_y_guess = y1
        previous_x = x1

    def evaluate_azeotrope_temperature(x):
        # Начальное приближение берём между соседними уже рассчитанными
        # температурами, а не с последнего конца диаграммы.
        right = next(i for i, value in enumerate(xs) if value >= x)
        left = max(0, right - 1)
        if xs[right] == xs[left]:
            guess = temperatures[left]
        else:
            fraction = (x - xs[left]) / (xs[right] - xs[left])
            guess = temperatures[left] + fraction * (
                temperatures[right] - temperatures[left]
            )
        y_guess = ys[left] + fraction * (ys[right] - ys[left])
        return _bubble_temperature_from_guess(
            constants, properties, model, pressure_Pa, x,
            guess, y_guess, kij=kij
        )

    azeotrope = _detect_azeotrope(
        xs, ys, temperatures, evaluate_azeotrope_temperature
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
    kij=None,
):
    """
    Расчёт диаграммы P–x–y при заданной температуре.

    temperature_K — температура, K.
    pressure_min_Pa, pressure_max_Pa — границы диапазона давлений
    диаграммы, Pa (используются для проверки аргументов; расчётные точки
    строятся по составу жидкости).

    n_points — количество точек по составу жидкости.
    mixture — код смеси: ETHANOL_WATER, ACETONE_CHLOROFORM или
    AMMONIA_BUTANOL (для неё доступна только модель PR).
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
    kij = _resolve_kij(mixture, model, kij)

    constants, properties = ChemicalConstantsPackage.from_IDs(
        list(components)
    )

    pressures = []
    xs = []
    ys = []
    current_pressure_guess = 101325.0
    current_y_guess = 0.0
    previous_x = 0.0

    for point_index, x1 in enumerate(_composition_grid(n_points)):
        try:
            if point_index == 0 or point_index == n_points - 1:
                # Чистые компоненты рассчитываются отдельным flash:
                # на концах состава переменная y вырождается в 0 или 1.
                pressure, y1 = _bubble_pressure(
                    constants, properties, model, temperature_K, x1,
                    pressure_guess=current_pressure_guess, kij=kij,
                )
            else:
                # Продолжаем ту же ветвь равновесия от предыдущего состава,
                # не позволяя FlashVL выбирать несвязанный корень заново.
                vapor_guess = (
                    x1 if previous_x <= 1e-12
                    else current_y_guess * x1 / previous_x
                )
                vapor_guess = min(max(vapor_guess, 1e-8), 1.0 - 1e-8)
                pressure, y1 = _bubble_pressure_from_guess(
                    constants, properties, model, temperature_K, x1,
                    pressure_guess=current_pressure_guess,
                    vapor_guess=vapor_guess, kij=kij,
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
        current_y_guess = y1
        previous_x = x1

    def evaluate_azeotrope_pressure(x):
        right = next(i for i, value in enumerate(xs) if value >= x)
        left = max(0, right - 1)
        if xs[right] == xs[left]:
            guess = pressures[left]
        else:
            fraction = (x - xs[left]) / (xs[right] - xs[left])
            guess = pressures[left] + fraction * (
                pressures[right] - pressures[left]
            )
        y_guess = ys[left] + fraction * (ys[right] - ys[left])
        return _bubble_pressure_from_guess(
            constants, properties, model, temperature_K, x,
            pressure_guess=guess, vapor_guess=y_guess, kij=kij,
        )

    azeotrope = _detect_azeotrope(
        xs, ys, pressures, evaluate_azeotrope_pressure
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
    kij=None,
):
    """
    Расчёт равновесия в одной точке для выбранной смеси и модели.

    T — температура, K.
    P — давление, Pa.
    x1 — мольная доля первого компонента в исходном составе.
    mixture — код смеси: ETHANOL_WATER, ACETONE_CHLOROFORM или
    AMMONIA_BUTANOL (для неё доступна только модель PR).
    model — код модели: PR или UNIFAC_PR.
    kij — параметр бинарного взаимодействия для Peng–Robinson.

    Возвращает словарь с параметрами состояния и составами фаз.
    """
    _validate_number(T, "Температура")
    _validate_number(P, "Давление")

    if not 0.0 < x1 < 1.0:
        raise ValueError("Мольная доля должна быть между 0 и 1")

    components = _validate_mixture_and_model(mixture, model)
    kij = _resolve_kij(mixture, model, kij)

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
    kij=None,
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
