"""
Запуск параллельного подбора k_ij из интерфейса приложения.

Скрипт вызывается отдельным процессом Python (через QProcess), чтобы
рабочие процессы Differential Evolution одинаково работали в Windows
и Linux. Результат записывается в JSON-файл, переданный в --output.
"""

import argparse
import json
import sys
from pathlib import Path

PROJECT_PYTHON_DIR = Path(__file__).resolve().parent
if str(PROJECT_PYTHON_DIR) not in sys.path:
    sys.path.insert(0, str(PROJECT_PYTHON_DIR))


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Параллельный подбор параметра k_ij по VLE-данным"
    )
    parser.add_argument("--mixture", required=True)
    parser.add_argument("--model", default="PR")
    parser.add_argument("--max-points", type=int, default=12)
    parser.add_argument("--lower", type=float, default=-0.5)
    parser.add_argument("--upper", type=float, default=0.5)
    parser.add_argument("--output", required=True)
    arguments = parser.parse_args(argv)

    try:
        from vle_analysis import fit_binary_interaction_parameter

        result = fit_binary_interaction_parameter(
            arguments.mixture,
            model=arguments.model,
            max_points=arguments.max_points,
            lower_bound=arguments.lower,
            upper_bound=arguments.upper,
        )
    except Exception as error:
        print(
            "Ошибка подбора k_ij: {}".format(error),
            file=sys.stderr,
        )
        return 1

    output_path = Path(arguments.output)
    output_path.write_text(
        json.dumps(result, ensure_ascii=False),
        encoding="utf-8",
    )

    return 0


if __name__ == "__main__":
    sys.exit(main())
