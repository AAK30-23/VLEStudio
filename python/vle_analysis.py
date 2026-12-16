"""
Сравнение расчётных диаграмм с экспериментальными данными
и оценка точности моделей.
"""

from functools import partial
from pathlib import Path
import os

from scipy.optimize import differential_evolution, minimize_scalar

from experimental_data import EXPERIMENTAL_VLE, get_experimental_data
from vle_calc import (
    MIXTURES,
    MIXTURE_MODELS,
    ChemicalConstantsPackage,
    _bubble_temperature,
    _temperature_guess,
    calculate_txy,
    _resolve_kij,
    _resolve_mixture_spec,
    _validate_mixture_and_model,
    available_models,
)


def _select_points(points, max_points):
    """Равномерно выбирает не более max_points экспериментальных точек."""
    if max_points is None or max_points >= len(points):
        return list(points)

    if max_points < 2:
        raise ValueError("max_points должно быть не меньше 2")

    step = (len(points) - 1) / (max_points - 1)

    indices = sorted({
        round(i * step)
        for i in range(max_points)
    })

    return [points[index] for index in indices]


def compare_with_experiment(
    mixture,
    model,
    kij=None,
    max_points=None,
):
    """
    Сравнивает расчёт T–x–y с экспериментальными данными.

    mixture — код смеси.
    model — код модели.
    kij — параметр бинарного взаимодействия для Peng–Robinson.
    max_points — ограничение числа экспериментальных точек
    (для ускорения расчёта), None — использовать все точки.

    Для каждой экспериментальной точки состава жидкости вычисляется
    температура начала кипения и состав пара при экспериментальном
    давлении. Возвращаются отклонения по температуре и составу пара.
    """
    components = _validate_mixture_and_model(mixture, model)
    kij = _resolve_kij(mixture, model, kij)

    _, builtin_code = _resolve_mixture_spec(mixture)
    data_key = builtin_code if builtin_code is not None else mixture
    data = get_experimental_data(data_key)
    pressure = data["pressure_Pa"]

    constants, properties = ChemicalConstantsPackage.from_IDs(
        list(components)
    )

    temperature_guess = _temperature_guess(properties)

    rows = []

    for temperature_exp, x1, y1_exp in _select_points(
        data["points"],
        max_points,
    ):
        row = {
            "x1": x1,
            "temperature_exp_K": temperature_exp,
            "y1_exp": y1_exp,
        }

        try:
            temperature_calc, y1_calc = _bubble_temperature(
                constants,
                properties,
                model,
                pressure,
                x1,
                temperature_guess,
                kij=kij,
            )
        except Exception as error:
            row["error"] = str(error)
            rows.append(row)
            continue

        row["temperature_calc_K"] = temperature_calc
        row["y1_calc"] = y1_calc
        row["delta_temperature_K"] = temperature_calc - temperature_exp
        row["delta_y1"] = y1_calc - y1_exp
        rows.append(row)

    calculated = [
        row for row in rows
        if "delta_temperature_K" in row
    ]

    if calculated:
        temperature_errors = [
            abs(row["delta_temperature_K"])
            for row in calculated
        ]
        y1_errors = [
            abs(row["delta_y1"])
            for row in calculated
        ]

        temperature_mad = sum(temperature_errors) / len(temperature_errors)
        temperature_max = max(temperature_errors)
        y1_mad = sum(y1_errors) / len(y1_errors)
        y1_max = max(y1_errors)
    else:
        temperature_mad = None
        temperature_max = None
        y1_mad = None
        y1_max = None

    return {
        "mixture": mixture,
        "model": model,
        "kij": kij,
        "pressure_Pa": pressure,
        "source": data["source"],
        "point_count": len(calculated),
        "requested_point_count": len(rows),
        "temperature_mad_K": temperature_mad,
        "temperature_max_error_K": temperature_max,
        "y1_mad": y1_mad,
        "y1_max_error": y1_max,
        "points": rows,
    }


def evaluate_models(mixture, max_points=None):
    """Сравнивает с экспериментом доступные модели для выбранной смеси."""
    if mixture not in MIXTURES:
        # Для произвольной смеси проверяем корректность спецификации.
        _resolve_mixture_spec(mixture)

    return {
        model: compare_with_experiment(
            mixture,
            model,
            max_points=max_points,
        )
        for model in available_models(mixture)
    }


def _kij_objective_worker(kij, mixture, model, max_points):
    """Целевая функция для параллельного поиска k_ij."""
    try:
        stats = compare_with_experiment(
            mixture,
            model,
            kij=float(kij),
            max_points=max_points,
        )
    except Exception:
        return 1e6

    value = stats["temperature_mad_K"]
    return float(value) if value is not None else 1e6


def fit_binary_interaction_parameter(
    mixture,
    model="PR",
    max_points=12,
    lower_bound=-0.5,
    upper_bound=0.5,
):
    """
    Подбирает параметр бинарного взаимодействия k_ij по эксперименту.

    Минимизируется среднее абсолютное отклонение температуры
    начала кипения. Возвращает подобранное значение и показатели
    точности до и после подбора.
    """
    _validate_mixture_and_model(mixture, model)

    if lower_bound >= upper_bound:
        raise ValueError("Нижняя граница k_ij должна быть меньше верхней")

    # Для спецификации CAS приводим смесь к встроенному коду, если она
    # совпадает с одной из известных смесей (иначе экспериментальных
    # данных для неё нет).
    _, builtin_code = _resolve_mixture_spec(mixture)
    data_mixture = builtin_code if builtin_code is not None else mixture

    # Проверяем наличие экспериментальных данных до запуска оптимизации.
    get_experimental_data(data_mixture)

    # Differential Evolution использует несколько независимых кандидатов
    # на каждой итерации. Несколько процессов распределяют вычисление
    # невязок по ядрам CPU; deferred updating требуется SciPy для
    # воспроизводимого параллельного режима.
    objective = partial(
        _kij_objective_worker,
        mixture=data_mixture,
        model=model,
        max_points=max_points,
    )
    worker_count = max(2, min(4, os.cpu_count() or 2))
    global_result = differential_evolution(
        objective,
        bounds=[(lower_bound, upper_bound)],
        strategy="best1bin",
        maxiter=20,
        popsize=10,
        tol=1e-4,
        mutation=(0.5, 1.0),
        recombination=0.7,
        seed=42,
        workers=worker_count,
        updating="deferred",
        polish=True,
    )

    # Дополнительное одномерное уточнение на полном интервале.
    # Оно защищает от преждевременной сходимости глобального поиска
    # на сложном рельефе невязки flash-расчётов.
    local_result = minimize_scalar(
        objective,
        bounds=(lower_bound, upper_bound),
        method="bounded",
        options={"xatol": 1e-4},
    )
    candidates = [
        float(global_result.x[0]),
        float(local_result.x),
    ]
    best_kij = min(candidates, key=objective)

    initial = compare_with_experiment(
        data_mixture,
        model,
        kij=0.0,
        max_points=max_points,
    )

    fitted = compare_with_experiment(
        data_mixture,
        model,
        kij=best_kij,
        max_points=max_points,
    )

    return {
        "mixture": mixture,
        "model": model,
        "kij": best_kij,
        "point_count": fitted["point_count"],
        "initial_temperature_mad_K": initial["temperature_mad_K"],
        "fitted_temperature_mad_K": fitted["temperature_mad_K"],
        "initial_y1_mad": initial["y1_mad"],
        "fitted_y1_mad": fitted["y1_mad"],
    }


def plot_fit_comparison(mixture, model, fitted_kij, output_path):
    """
    Строит T-x-y до и после подбора k_ij с экспериментальными точками.
    Слева — исходная PR-модель (k_ij=0), справа — модель после подбора.
    """
    import matplotlib.pyplot as plt

    data = get_experimental_data(mixture)
    pressure = data["pressure_Pa"]

    before = calculate_txy(
        temperature_min_K=250.0,
        temperature_max_K=700.0,
        pressure_Pa=pressure,
        n_points=81,
        mixture=mixture,
        model=model,
        kij=0.0,
    )
    after = calculate_txy(
        temperature_min_K=250.0,
        temperature_max_K=700.0,
        pressure_Pa=pressure,
        n_points=81,
        mixture=mixture,
        model=model,
        kij=fitted_kij,
    )

    fig, axes = plt.subplots(1, 2, figsize=(13, 5), sharey=True)
    for axis, result, title in (
        (axes[0], before, "До подбора (k_ij = 0)"),
        (axes[1], after, "После подбора (k_ij = {:.4f})".format(fitted_kij)),
    ):
        axis.plot(result["x1"], result["temperature_K"], label="Расчёт: жидкость")
        axis.plot(result["y1"], result["temperature_K"], label="Расчёт: пар")
        axis.scatter(
            [point[1] for point in data["points"]],
            [point[0] for point in data["points"]],
            marker="o",
            label="Эксперимент: жидкость",
        )
        axis.scatter(
            [point[2] for point in data["points"]],
            [point[0] for point in data["points"]],
            marker="x",
            label="Эксперимент: пар",
        )
        axis.set_title(title)
        axis.set_xlabel("Мольная доля первого компонента")
        axis.grid(True, alpha=0.3)
        axis.legend(fontsize=8)

    axes[0].set_ylabel("Температура, K")
    fig.suptitle("{} — {}".format(mixture, model))
    fig.tight_layout()
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=160, bbox_inches="tight")
    plt.close(fig)
    return str(output_path)


def _format_number(value, digits=3):
    if value is None:
        return "—"

    return "{:.{}f}".format(value, digits)


if __name__ == "__main__":
    for mixture in MIXTURES:
        print("=" * 70)
        print("Смесь:", mixture)

        if mixture not in EXPERIMENTAL_VLE:
            print(
                "  Нет экспериментальных данных — сравнение с экспериментом "
                "и подбор k_ij пропущены."
            )
            continue

        for model in MIXTURE_MODELS[mixture]:
            stats = compare_with_experiment(mixture, model)

            print(
                "  {:10s} точек: {:2d}  MAD(T) = {:>6s} K  "
                "max|dT| = {:>6s} K  MAD(y1) = {:>6s}".format(
                    model,
                    stats["point_count"],
                    _format_number(stats["temperature_mad_K"]),
                    _format_number(stats["temperature_max_error_K"]),
                    _format_number(stats["y1_mad"]),
                )
            )

        fit = fit_binary_interaction_parameter(mixture, model="PR")

        print(
            "  k_ij ({}) = {:+.4f}: MAD(T) {:s} -> {:s} K".format(
                fit["model"],
                fit["kij"],
                _format_number(fit["initial_temperature_mad_K"]),
                _format_number(fit["fitted_temperature_mad_K"]),
            )
        )

        plot_path = (
            Path(__file__).resolve().parents[1]
            / "data"
            / "fit_comparison_{}.png".format(mixture.lower())
        )
        saved_plot = plot_fit_comparison(
            mixture,
            fit["model"],
            fit["kij"],
            plot_path,
        )
        print("  График сравнения сохранён:", saved_plot)
