import math
import unittest

from tests.lu_yang_reference import I0Table, turbulent_burning_velocity, xi_from_speeds


class LuYangModelTests(unittest.TestCase):
    def setUp(self):
        self.table = I0Table(((0.0, 1.0), (1.0, 1.2), (2.0, 0.8)))

    def test_interpolates_stretch_factor(self):
        self.assertAlmostEqual(self.table(0.5), 1.1)
        self.assertAlmostEqual(self.table(1.5), 1.0)

    def test_rejects_lookup_coordinates_outside_table(self):
        with self.assertRaises(ValueError):
            self.table(-0.1)
        with self.assertRaises(ValueError):
            self.table(2.1)

    def test_zero_turbulence_reduces_to_laminar_speed(self):
        speed = turbulent_burning_velocity(
            sL0=0.4,
            u_prime=0.0,
            integral_length=0.01,
            nu=1.5e-5,
            deltaL0=0.001,
            lewis_number=1.0,
            rho_unburnt=1.2,
            rho_burnt=0.2,
            pressure=101325.0,
            i0_table=I0Table(((0.0, 1.0), (1.0, 1.0))),
        )
        self.assertAlmostEqual(speed, 0.4)

    def test_model_grows_with_moderate_turbulence(self):
        speed = turbulent_burning_velocity(
            sL0=0.4,
            u_prime=1.0,
            integral_length=0.01,
            nu=1.5e-5,
            deltaL0=0.001,
            lewis_number=1.0,
            rho_unburnt=1.2,
            rho_burnt=0.2,
            pressure=101325.0,
            i0_table=I0Table(((0.0, 1.0), (100.0, 1.0))),
        )
        self.assertGreater(speed, 0.4)
        self.assertTrue(math.isfinite(speed))

    def test_xi_is_ratio_and_is_bounded_by_one(self):
        self.assertEqual(xi_from_speeds(0.4, 0.5), 1.0)
        self.assertAlmostEqual(xi_from_speeds(1.0, 0.5), 2.0)


if __name__ == "__main__":
    unittest.main()

