import sys
import unittest
from pathlib import Path

# Добавляем папку python в путь поиска модулей
PROJECT_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_DIR / "python"))

from vle_calc import (
    calculate_pr,
    calculate_txy,
    calculate_pxy,
    _detect_azeotrope,
)

class TestVLECalculation(unittest.TestCase):

    def test_result_contains_expected_fields(self):
        result = calculate_pr()

        expected_fields = {
            "temperature_K",
            "pressure_Pa",
            "phase_count",
            "feed",
            "liquid",
            "vapor",
            "vapor_fraction",
        }

        self.assertTrue(expected_fields.issubset(result.keys()))

    def test_temperature_and_pressure(self):
        result = calculate_pr()

        self.assertAlmostEqual(result["temperature_K"], 350.0)
        self.assertAlmostEqual(result["pressure_Pa"], 101325.0)

    def test_feed_composition_sums_to_one(self):
        result = calculate_pr()

        self.assertAlmostEqual(sum(result["feed"]), 1.0)

    def test_phase_compositions_are_valid(self):
        result = calculate_pr()

        for phase_name in ("liquid", "vapor"):
            composition = result[phase_name]

            if composition is not None:
                self.assertAlmostEqual(sum(composition), 1.0)

                for fraction in composition:
                    self.assertGreaterEqual(fraction, 0.0)
                    self.assertLessEqual(fraction, 1.0)

    def test_vapor_fraction_is_in_valid_range(self):
        result = calculate_pr()
        vapor_fraction = result["vapor_fraction"]

        self.assertGreaterEqual(vapor_fraction, 0.0)
        self.assertLessEqual(vapor_fraction, 1.0)

    def test_invalid_feed_composition_is_rejected(self):
        for x in (0.0, 1.0, -0.1, 1.1):
            with self.subTest(x_ethanol=x):
                with self.assertRaises(ValueError):
                    calculate_pr(x_ethanol=x)

class TestTxyCalculation(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.result = calculate_txy(
            temperature_min_K=300.0,
            temperature_max_K=450.0,
            pressure_Pa=101325.0,
            n_points=21,
            mixture="ETHANOL_WATER",
            model="UNIFAC_PR",
        )

    def test_result_contains_expected_fields(self):
        expected_fields = {
            "temperature_K",
            "x1",
            "y1",
            "azeotrope",
        }

        self.assertEqual(set(self.result.keys()), expected_fields)

    def test_arrays_have_equal_lengths(self):
        self.assertEqual(
            len(self.result["temperature_K"]),
            len(self.result["x1"]),
        )

        self.assertEqual(
            len(self.result["temperature_K"]),
            len(self.result["y1"]),
        )

    def test_composition_grid_covers_full_range(self):
        x1 = self.result["x1"]

        self.assertAlmostEqual(x1[0], 0.0)
        self.assertAlmostEqual(x1[-1], 1.0)

        for left, right in zip(x1, x1[1:]):
            self.assertLess(left, right)

    def test_values_are_physical(self):
        for temperature in self.result["temperature_K"]:
            self.assertGreater(temperature, 300.0)
            self.assertLess(temperature, 450.0)

        for y1 in self.result["y1"]:
            self.assertGreaterEqual(y1, 0.0)
            self.assertLessEqual(y1, 1.0)

    def test_azeotrope_is_found_for_ethanol_water(self):
        azeotrope = self.result["azeotrope"]

        self.assertIsNotNone(azeotrope)
        self.assertAlmostEqual(azeotrope["x1"], 0.91, delta=0.03)
        self.assertAlmostEqual(
            azeotrope["temperature_K"],
            350.9,
            delta=1.0,
        )

    def test_pr_model_is_supported(self):
        result = calculate_txy(
            temperature_min_K=300.0,
            temperature_max_K=450.0,
            pressure_Pa=101325.0,
            n_points=11,
            mixture="ETHANOL_WATER",
            model="PR",
        )

        self.assertEqual(len(result["x1"]), 11)
        self.assertEqual(len(result["temperature_K"]), 11)

    def test_kij_parameter_changes_result(self):
        arguments = dict(
            temperature_min_K=300.0,
            temperature_max_K=450.0,
            pressure_Pa=101325.0,
            n_points=7,
            mixture="ETHANOL_WATER",
            model="PR",
        )

        without_kij = calculate_txy(**arguments)
        with_kij = calculate_txy(**arguments, kij=-0.09)

        self.assertNotEqual(
            without_kij["temperature_K"],
            with_kij["temperature_K"],
        )

    def test_invalid_arguments_are_rejected(self):
        with self.assertRaises(ValueError):
            calculate_txy(450.0, 300.0, 101325.0)

        with self.assertRaises(ValueError):
            calculate_txy(300.0, 450.0, -1.0)

        with self.assertRaises(ValueError):
            calculate_txy(300.0, 450.0, 101325.0, n_points=1)

        with self.assertRaises(ValueError):
            calculate_txy(
                300.0,
                450.0,
                101325.0,
                mixture="UNKNOWN",
            )

        with self.assertRaises(ValueError):
            calculate_txy(
                300.0,
                450.0,
                101325.0,
                model="UNKNOWN",
            )


class TestPxyCalculation(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.result = calculate_pxy(
            temperature_K=350.0,
            pressure_min_Pa=10000.0,
            pressure_max_Pa=1000000.0,
            n_points=21,
            mixture="ETHANOL_WATER",
            model="UNIFAC_PR",
        )

    def test_result_contains_expected_fields(self):
        expected_fields = {
            "pressure_Pa",
            "x1",
            "y1",
            "azeotrope",
        }

        self.assertEqual(set(self.result.keys()), expected_fields)

    def test_arrays_have_equal_lengths(self):
        self.assertEqual(
            len(self.result["pressure_Pa"]),
            len(self.result["x1"]),
        )

        self.assertEqual(
            len(self.result["pressure_Pa"]),
            len(self.result["y1"]),
        )

    def test_composition_grid_covers_full_range(self):
        x1 = self.result["x1"]

        self.assertAlmostEqual(x1[0], 0.0)
        self.assertAlmostEqual(x1[-1], 1.0)

    def test_values_are_physical(self):
        for pressure in self.result["pressure_Pa"]:
            self.assertGreater(pressure, 0.0)

        for y1 in self.result["y1"]:
            self.assertGreaterEqual(y1, 0.0)
            self.assertLessEqual(y1, 1.0)

    def test_azeotrope_is_found_for_ethanol_water(self):
        azeotrope = self.result["azeotrope"]

        self.assertIsNotNone(azeotrope)
        self.assertAlmostEqual(azeotrope["x1"], 0.91, delta=0.03)
        self.assertAlmostEqual(
            azeotrope["pressure_Pa"],
            97800.0,
            delta=2000.0,
        )

    def test_invalid_arguments_are_rejected(self):
        with self.assertRaises(ValueError):
            calculate_pxy(350.0, 1000000.0, 10000.0)

        with self.assertRaises(ValueError):
            calculate_pxy(350.0, 10000.0, 1000000.0, n_points=1)

    def test_pr_model_is_supported(self):
        result = calculate_pxy(
            temperature_K=350.0,
            pressure_min_Pa=10000.0,
            pressure_max_Pa=1000000.0,
            n_points=11,
            mixture="ETHANOL_WATER",
            model="PR",
        )

        self.assertEqual(len(result["x1"]), 11)
        self.assertEqual(len(result["pressure_Pa"]), 11)


class TestAcetoneChloroform(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.result = calculate_txy(
            temperature_min_K=300.0,
            temperature_max_K=450.0,
            pressure_Pa=101325.0,
            n_points=21,
            mixture="ACETONE_CHLOROFORM",
            model="UNIFAC_PR",
        )

    def test_all_points_are_calculated(self):
        self.assertEqual(len(self.result["x1"]), 21)

    def test_azeotrope_is_found(self):
        azeotrope = self.result["azeotrope"]

        self.assertIsNotNone(azeotrope)
        self.assertAlmostEqual(azeotrope["x1"], 0.36, delta=0.03)
        self.assertAlmostEqual(
            azeotrope["temperature_K"],
            336.6,
            delta=1.0,
        )



class TestAzeotropeRefinement(unittest.TestCase):
    def test_azeotrope_is_refined_with_equilibrium_evaluator(self):
        xs = [0.0, 0.25, 0.5, 0.75, 1.0]
        ys = [0.0, 0.40, 0.60, 0.70, 1.0]

        def evaluate(x):
            return 300.0 + x, 0.60

        result = _detect_azeotrope(
            xs,
            ys,
            [300.0, 300.25, 300.5, 300.75, 301.0],
            evaluate,
        )

        self.assertIsNotNone(result)
        value, x_azeotrope = result
        self.assertAlmostEqual(x_azeotrope, 0.60, places=7)
        self.assertAlmostEqual(value, 300.60, places=7)

    def test_no_interpolated_azeotrope_without_evaluator(self):
        result = _detect_azeotrope(
            [0.0, 0.5, 1.0],
            [0.0, 0.6, 1.0],
            [300.0, 301.0, 302.0],
        )
        self.assertIsNone(result)


class TestBubblePointBranchContinuity(unittest.TestCase):
    """Регрессия: PR не должен перескакивать на другую ветвь у x1=0."""

    def test_ethanol_water_pr_txy_starts_continuously(self):
        result = calculate_txy(
            temperature_min_K=300.0,
            temperature_max_K=450.0,
            pressure_Pa=101325.0,
            n_points=51,
            mixture="ETHANOL_WATER",
            model="PR",
        )
        self.assertLess(
            abs(result["temperature_K"][1] - result["temperature_K"][0]),
            20.0,
            "T-x-y: скачок температуры между x1=0 и первой внутренней точкой",
        )
        temperature_steps = [
            abs(b - a)
            for a, b in zip(result["temperature_K"], result["temperature_K"][1:])
        ]
        largest_step_index, largest_step = max(
            enumerate(temperature_steps), key=lambda item: item[1]
        )
        self.assertLess(
            largest_step, 10.0,
            "T-x-y: скачок {:.4f} K между x={:.4f} (T={:.4f} K) "
            "и x={:.4f} (T={:.4f} K)".format(
                largest_step,
                result["x1"][largest_step_index],
                result["temperature_K"][largest_step_index],
                result["x1"][largest_step_index + 1],
                result["temperature_K"][largest_step_index + 1],
            ),
        )
        self.assertLess(
            abs(result["y1"][1] - result["y1"][0]),
            0.5,
            "T-x-y: скачок состава пара у чистого второго компонента",
        )

    def test_ethanol_water_pr_pxy_starts_continuously(self):
        result = calculate_pxy(
            temperature_K=325.0,
            pressure_min_Pa=10000.0,
            pressure_max_Pa=1000000.0,
            n_points=51,
            mixture="ETHANOL_WATER",
            model="PR",
        )
        self.assertLess(
            result["pressure_Pa"][1],
            2.5 * result["pressure_Pa"][0],
            "P-x-y: давление первой внутренней точки несовместимо "
            "с давлением насыщения чистой воды",
        )
        pressure_ratios = [
            max(a, b) / min(a, b)
            for a, b in zip(result["pressure_Pa"], result["pressure_Pa"][1:])
        ]
        self.assertLess(
            max(pressure_ratios), 2.5,
            "P-x-y: обнаружен скачок давления внутри расчётной кривой",
        )
        self.assertLess(
            abs(result["y1"][1] - result["y1"][0]),
            0.5,
            "P-x-y: скачок состава пара у чистого второго компонента",
        )


    def test_acetone_chloroform_pr_curves_are_continuous(self):
        t_result = calculate_txy(
            temperature_min_K=250.0,
            temperature_max_K=400.0,
            pressure_Pa=101325.0,
            n_points=51,
            mixture="ACETONE_CHLOROFORM",
            model="PR",
        )
        t_steps = [
            abs(b - a)
            for a, b in zip(t_result["temperature_K"], t_result["temperature_K"][1:])
        ]
        self.assertLess(max(t_steps), 5.0)

        p_result = calculate_pxy(
            temperature_K=335.0,
            pressure_min_Pa=1000.0,
            pressure_max_Pa=1000000.0,
            n_points=51,
            mixture="ACETONE_CHLOROFORM",
            model="PR",
        )
        p_ratios = [
            max(a, b) / min(a, b)
            for a, b in zip(p_result["pressure_Pa"], p_result["pressure_Pa"][1:])
        ]
        self.assertLess(max(p_ratios), 2.5)


class TestFullDiagramMatrix(unittest.TestCase):
    """Smoke-тесты всех 8 комбинаций смеси, модели и типа диаграммы."""

    def test_txy_for_every_mixture_and_model(self):
        for mixture in ("ETHANOL_WATER", "ACETONE_CHLOROFORM"):
            for model in ("PR", "UNIFAC_PR"):
                with self.subTest(mixture=mixture, model=model):
                    result = calculate_txy(
                        temperature_min_K=300.0,
                        temperature_max_K=450.0,
                        pressure_Pa=101325.0,
                        n_points=7,
                        mixture=mixture,
                        model=model,
                    )
                    self.assertEqual(len(result["x1"]), 7)
                    self.assertEqual(len(result["x1"]), len(result["y1"]))
                    self.assertEqual(
                        len(result["x1"]),
                        len(result["temperature_K"]),
                    )
                    for value in result["y1"]:
                        self.assertGreaterEqual(value, 0.0)
                        self.assertLessEqual(value, 1.0)

    def test_pxy_for_every_mixture_and_model(self):
        temperatures = {
            "ETHANOL_WATER": 350.0,
            "ACETONE_CHLOROFORM": 335.0,
        }
        for mixture, temperature in temperatures.items():
            for model in ("PR", "UNIFAC_PR"):
                with self.subTest(mixture=mixture, model=model):
                    result = calculate_pxy(
                        temperature_K=temperature,
                        pressure_min_Pa=10000.0,
                        pressure_max_Pa=1000000.0,
                        n_points=7,
                        mixture=mixture,
                        model=model,
                    )
                    self.assertEqual(len(result["x1"]), 7)
                    self.assertEqual(len(result["x1"]), len(result["y1"]))
                    self.assertEqual(
                        len(result["x1"]),
                        len(result["pressure_Pa"]),
                    )
                    for value in result["y1"]:
                        self.assertGreaterEqual(value, 0.0)
                        self.assertLessEqual(value, 1.0)


if __name__ == "__main__":
    unittest.main()
