import sys
import unittest
from pathlib import Path

# Добавляем папку python в путь поиска модулей
PROJECT_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_DIR / "python"))

from vle_analysis import compare_with_experiment

from vle_calc import (
    calculate_pr,
    calculate_txy,
    calculate_pxy,
    _detect_azeotrope,
    ChemicalConstantsPackage,
    _create_flasher,
    _find_pr_bubble_temperature,
    _find_pr_bubble_pressure,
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
        self.assertLess(
            abs(result["y1"][1] - result["y1"][0]),
            0.5,
            "P-x-y: скачок состава пара у чистого второго компонента",
        )


class TestTemporaryPRKijDiagnostic(unittest.TestCase):
    def test_print_kij_sweep_at_first_interior_composition(self):
        from types import SimpleNamespace
        constants, properties = ChemicalConstantsPackage.from_IDs(
            ["ethanol", "water"]
        )
        x1 = 0.02
        print("\\nPR KIJ SWEEP x1=0.02")
        for kij in (-0.20, -0.10, -0.05, 0.0, 0.05, 0.10, 0.20):
            t_fl = _create_flasher(
                constants, properties, "PR", 374.5, 101325.0,
                [x1, 1.0 - x1], kij=kij,
            )
            try:
                T, y = _find_pr_bubble_temperature(
                    t_fl, SimpleNamespace(T=374.5), 101325.0,
                    x1, constants,
                )
                t_result = "T={:.4f}, y={:.6f}".format(T, y)
            except Exception as error:
                t_result = "ERROR {}".format(error)
            p_fl = _create_flasher(
                constants, properties, "PR", 325.0, 12066.2,
                [x1, 1.0 - x1], kij=kij,
            )
            try:
                P, y = _find_pr_bubble_pressure(
                    p_fl, SimpleNamespace(P=12066.2), 325.0,
                    x1, constants,
                )
                p_result = "P={:.4f}, y={:.6f}".format(P, y)
            except Exception as error:
                p_result = "ERROR {}".format(error)
            print("kij={:+.3f}: {} | {}".format(kij, t_result, p_result))


class TestTemporaryPRKijFitDiagnostic(unittest.TestCase):
    def test_print_ethanol_water_fit_candidates(self):
        print("\\nPR ETHANOL-WATER EXPERIMENTAL KIJ FIT")
        for kij in (-0.30, -0.25, -0.22, -0.20, -0.18, -0.16, -0.14, -0.12, -0.10):
            stats = compare_with_experiment(
                "ETHANOL_WATER", "PR", kij=kij, max_points=9
            )
            print(
                "kij={:+.3f}: n={}, MAD(T)={}, MAD(y)={}".format(
                    kij, stats["point_count"],
                    stats["temperature_mad_K"], stats["y1_mad"]
                )
            )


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
