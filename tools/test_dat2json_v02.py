import unittest

from tools.dat2json import attr_dh


class EnthalpyUnitTests(unittest.TestCase):
    def test_cal(self):
        self.assertAlmostEqual(attr_dh(["-delta_h 1 cal"]), 0.004184)

    def test_kcal(self):
        self.assertAlmostEqual(attr_dh(["-delta_h 1 kcal"]), 4.184)

    def test_joule(self):
        self.assertAlmostEqual(attr_dh(["-delta_h 1 J"]), 0.001)

    def test_kilojoule(self):
        self.assertAlmostEqual(attr_dh(["-delta_h 1 kJ"]), 1.0)
