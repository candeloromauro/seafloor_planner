import unittest

from check_t2_flat_plane import Image, connected_images, supported_area


class FlatMosaicTest(unittest.TestCase):
    def test_half_overlap_meets_threshold(self):
        images = [Image(0, 0, 0, 0), Image(0, 1, 0, 1)]
        self.assertEqual(len(connected_images(images, 2, 2, .5, .6)), 1)
        self.assertEqual(len(connected_images(images, 2, 2, .51, .6)), 2)
        self.assertAlmostEqual(supported_area(images, 2, 2, 2), 2)

    def test_cross_strip_threshold_is_independent(self):
        images = [Image(0, 0, 0, 0), Image(1, 0, 1, 0)]
        self.assertEqual(len(connected_images(images, 2, 2, .8, .5)), 1)
        self.assertEqual(len(connected_images(images, 2, 2, .8, .6)), 2)

    def test_two_disconnected_strips_do_not_make_one_mosaic(self):
        images = [Image(x, y, strip, i) for strip, x in enumerate((-2, 2))
                  for i, y in enumerate((0, .5))]
        groups = connected_images(images, 2, 2, .7, .5)
        self.assertEqual(len(groups), 2)
        self.assertAlmostEqual(max(supported_area(g, 2, 2, 2) for g in groups), 3)
        self.assertAlmostEqual(supported_area(images, 2, 2, 2), 6)

    def test_empty_and_clipped_footprints(self):
        self.assertEqual(connected_images([], 2, 2, .8, .6), [])
        self.assertEqual(supported_area([], 2, 2, 2), 0)
        self.assertEqual(supported_area([Image(6, 2, 0, 0)], 2, 2, 1), 1)
