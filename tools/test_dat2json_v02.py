import unittest

from tools.dat2json import attr_dh, parse_llnl, parse_rxn_ordered


class EnthalpyUnitTests(unittest.TestCase):
    def test_unitless_delta_h_defaults_to_kilojoules(self):
        self.assertEqual(attr_dh(["delta_h -6.169"]), -6.169)
        self.assertEqual(attr_dh(["log_k 0; -delta_H +1.25e1"]), 12.5)

    def test_explicit_units_are_case_insensitive(self):
        for unit, expected in (("KCAL/mol", 4.184), ("CAL/MOL", 0.004184),
                               ("j/MOL", 0.001), ("KJ/mol", 1.0)):
            with self.subTest(unit=unit):
                self.assertAlmostEqual(attr_dh([f"-delta_H 1 {unit}"]), expected)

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
class ReactionTokenTests(unittest.TestCase):
    def test_parenthesized_uranium_product(self):
        reactants, products = parse_rxn_ordered("2 UO2+2 + 2 H2O = (UO2)2(OH)2+2 + 2 H+")
        self.assertEqual(reactants, [("UO2+2", 2.0), ("H2O", 2.0)])
        self.assertEqual(products, {"(UO2)2(OH)2+2": 1.0, "H+": 2.0})

    def test_polysulfide_inline_comment(self):
        self.assertEqual(parse_rxn_ordered("HS- = S5-2 + H+ # (lhs) +4S"),
                         ([("HS-", 1.0)], {"S5-2": 1.0, "H+": 1.0}))

    def test_parenthesized_uranium_phase_reactant(self):
        reactants, _ = parse_rxn_ordered("(UO2)3(PO4)2:4w = 3 UO2+2 + 2 PO4-3 + 4 H2O")
        self.assertEqual(reactants, [("(UO2)3(PO4)2:4w", 1.0)])
