import unittest

from wind_skill import evaluate


class StationSkillTests(unittest.TestCase):
    def test_signed_errors_do_not_cancel_absolute_error(self):
        scores = evaluate([(1, 0, None, None), (1, 2, None, None)])
        self.assertEqual(scores["bias_m_s"], 0)
        self.assertEqual(scores["nmae_ratio"], 1)
        self.assertFalse(scores["meets_project_speed_target_on_sample"])

    def test_calm_threshold_and_circular_bearings(self):
        scores = evaluate([(0.5, 0.5, 359, 1), (0.4, 1, 180, 90), (1, 0.4, 100, None)])
        self.assertEqual(scores["direction_pairs"], 1)
        self.assertEqual(scores["direction_mae_deg"], 2)
        self.assertEqual((scores["misses"], scores["false_alarms"]), (1, 1))

    def test_zero_observations_keep_the_absolute_error(self):
        scores = evaluate([(0, 0.2, None, None), (0, 0.6, None, None)])
        self.assertAlmostEqual(scores["mae_m_s"], 0.4)
        self.assertIsNone(scores["nmae_ratio"])
        self.assertIsNone(scores["meets_project_speed_target_on_sample"])
        self.assertEqual(scores["calm_recall"], 0.5)

    def test_no_calm_events_is_not_perfect_calm_recall(self):
        scores = evaluate([(2, 2, None, None)])
        self.assertIsNone(scores["calm_recall"])
        self.assertIsNone(scores["false_alarm_ratio"])
        self.assertTrue(scores["meets_project_speed_target_on_sample"])


if __name__ == "__main__":
    unittest.main()
