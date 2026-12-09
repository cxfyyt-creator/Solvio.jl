import unittest

from tools.dat2json import attr_dh, parse_llnl


class EnthalpyUnitTests(unittest.TestCase):
    def test_cal(self):
        self.assertAlmostEqual(attr_dh(["-delta_h 1 cal"]), 0.004184)

    def test_kcal(self):
        self.assertAlmostEqual(attr_dh(["-delta_h 1 kcal"]), 4.184)

    def test_joule(self):
        self.assertAlmostEqual(attr_dh(["-delta_h 1 J"]), 0.001)

    def test_kilojoule(self):
        self.assertAlmostEqual(attr_dh(["-delta_h 1 kJ"]), 1.0)


class LLNLParameterTests(unittest.TestCase):
    def test_signed_coefficients(self):
        parsed = parse_llnl([
            "-temperatures", "0.01 25 60", "-co2_coefs", "-1.0312 0.0012806",
            "255.9 0.4445", "-0.001606",
        ])
        self.assertEqual(parsed["co2_coefs"], [-1.0312, 0.0012806, 255.9, 0.4445, -0.001606])
