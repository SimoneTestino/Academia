"""Regression cases for archive timestamp precision and censoring, without observation data."""
import unittest
from window_metadata import compare_samples

TAB = ("Sample ID", "Date/Time (sampling start)", "Date/Time (sampling end)",
       "Method comm (VB: vacuum-filled glass bottl...)", "SF6 [pptv]")
ORIG = ("ID", "SamplingStart", "SamplingEnd", "Method", "SF6 [ppt]")


def sample(fields, name, second, value):
    return dict(zip(fields, (name, "2017-02-14T08:12" + second, "2017-02-14T08:23", "PB", value)))


class WindowMetadataTest(unittest.TestCase):
    def test_exact_and_minute_keys(self):
        tab = [sample(TAB, "A", "", ""), sample(TAB, "B", "", "42"), sample(TAB, "C", "", "11")]
        orig = [sample(ORIG, "A", ":00", ""), sample(ORIG, "B", ":21", "42"),
                sample(ORIG, "C", ":00", "12"), sample(ORIG, "D", ":00", "")]
        result = compare_samples(tab, orig)
        self.assertEqual((result["common_key_count"], result["key_precision"]), (3, "minute"))
        self.assertEqual(result["exact_support"], {"common_key_count":2, "only_original_count":2,
                                                  "only_tabular_count":1, "mismatched_values_count":1})
        diff, = result["timing_differences_at_shared_minute_keys"]
        self.assertEqual((diff["original_minus_tabular_start_s"], diff["original_minus_tabular_end_s"],
                          diff["same_reported_value"]), (21, 0, True))
        self.assertEqual([x["key"][0] for x in result["mismatched_values"]], ["C"])

    def test_ambiguous_rounding(self):
        with self.assertRaisesRegex(ValueError, "Ambiguous sample"):
            compare_samples([], [sample(ORIG, "A", ":12", ""), sample(ORIG, "A", ":38", "40")])


if __name__ == "__main__":
    unittest.main()
