import unittest

from prepare_spacing import native_axis


class BearingTests(unittest.TestCase):
    def test_compass_and_reference_axes(self):
        self.assertEqual([native_axis(x) for x in (0,90,150)], [90,0,120])

    def test_reciprocal_and_full_turns(self):
        for bearing in range(0,180,30):
            for turn in (-360,-180,180,360):
                self.assertEqual(native_axis(bearing),native_axis(bearing+turn))

    def test_unknown_bearing_is_not_north(self):
        for value in (float("nan"),float("inf")):
            with self.assertRaises(ValueError):
                native_axis(value)
