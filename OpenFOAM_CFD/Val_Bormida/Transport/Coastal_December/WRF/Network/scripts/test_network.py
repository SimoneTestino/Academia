"""Run offline with Python from the Network directory or the project root."""
import json
import itertools
import math
import os
from pathlib import Path
import unittest

from check_piemonte import check, summary
from network import HERE, TARGET, TRANSFORM, build, compact, location, pair, read
from piemonte import expanded, valid

DATA = HERE / "data"
PUBLIC = HERE.parent.name == "WRF"


class TestNetwork(unittest.TestCase):
    def test_domain_and_station_uniqueness(self):
        points = []
        for source, n in (("stations", 19), ("piemonte", 12), ("context", 6)):
            stations = read(DATA / (source + ".json"))["stations"]
            self.assertEqual(len(stations), n)
            for s in stations.values():
                pos = (s["x_m"], s["y_m"])
                self.assertLess(math.dist(pos, TRANSFORM(s["longitude"], s["latitude"])), .001)
                self.assertLessEqual(min(s["distance_m"].values()), 50000)
                points.append(pos)
        self.assertGreater(min(math.dist(a, b) for a, b in itertools.combinations(points, 2)), 1)
        with self.assertRaises(ValueError):
            location(-4.35610965, 0, 0)
        self.assertIsNone(location(8.5, 45.9, 0))

    def test_omirl(self):
        station = read(DATA / "stations.json")["stations"]
        for s in station.values():
            self.assertIsNone(s["anemometer_height_m"])
            self.assertTrue(s["eligible"])
            self.assertEqual(s["qa"]["provider_rows"]["speed"]["Dati validi"], 96)
            self.assertEqual(s["qa"]["provider_rows"]["bearing"]["Dati validi"], 96)
            self.assertTrue(set(TARGET).issubset(s["hours"]))
        self.assertEqual(station["ME00338"]["hours"][TARGET[0]], pair(.8, 90))
        self.assertEqual(station["ME00338"]["hours"][TARGET[1]], pair(3.4, 113))
        self.assertEqual(station["ME00200"]["hours"][TARGET[0]], pair(8.1, 293))
        self.assertEqual(station["ME00045"]["hours"][TARGET[1]], pair(2.2, 90))
        for t, count in zip(TARGET, (15, 19)):
            self.assertEqual(sum(r["hours"][t]["from_deg"] is not None for r in station.values()), count)

    def test_no_missing_as_calm(self):
        self.assertIsNone(pair(None, 42)["speed_m_s"])
        self.assertIsNone(pair(.4, 42)["from_deg"])
        self.assertIsNone(pair(1, -1)["from_deg"])
        self.assertIsNone(pair(1, 0)["from_deg"])
        self.assertEqual(pair(.5, 360)["from_deg"], 360)
        for key, value in (("MMM", None), ("VSD", 0), ("AIC", 8)):
            self.assertIsNone(valid(dict(valid_type=key, flag_type="0", value=value)))
        self.assertEqual(valid(dict(valid_type="OK", flag_type="0", value=0)), 0)

    def test_rolling_window(self):
        stations = expanded(read(DATA / "piemonte.json"))["stations"]
        self.assertEqual(sum(s["eligible"] for s in stations.values()), 8)
        self.assertFalse(any(s["hours"][TARGET[0]]["speed_m_s"] is not None for s in stations.values()))
        self.assertEqual(sum(s["hours"][TARGET[1]]["speed_m_s"] is not None for s in stations.values()), 10)
        self.assertEqual(stations["PIE-004201900"]["hours"][TARGET[1]]["speed_flag"], "MMM/1")
        self.assertEqual(stations["PIE-005074900"]["hours"][TARGET[1]]["speed_flag"], "VSD/0")
        self.assertFalse(stations["PIE-004124900"]["eligible"])
        self.assertEqual(stations["PIE-004124900"]["anemometer_height_m"], 2.3)
        check_data = read(DATA / "piemonte-check.json")
        self.assertEqual(len(check_data["stations"]), 6)
        for method, result in check_data["target_scores"].items():
            records = check_data["stations"].values()
            expected = summary([(v["observed"], v["predicted"][method]) for v in records])
            self.assertEqual({k: result[k] for k in expected}, expected)
            self.assertEqual(result["shared_bearings"], 4)

    def test_auxiliary_exclusions(self):
        aux = read(DATA / "context.json")["stations"]
        self.assertFalse(any(s["eligible"] for s in aux.values()))
        self.assertEqual(aux["1043"]["valid_pairs"], 96)
        self.assertEqual(sum(s.get("valid_pairs", 0) > 0 for s in aux.values()), 1)
        self.assertEqual(aux["1043"]["hours"][TARGET[0]], pair(.9, 322.4))

    def test_archive_replay(self):
        path = os.environ.get("OMIRL_CAPTURE")
        if not path:
            self.skipTest("Pass OMIRL_CAPTURE for a full archive replay")
        reference = read(DATA / "stations.json")
        data = build(Path(path), reference)
        self.assertEqual(json.loads(json.dumps(compact(data))), compact(reference))
        stations = data["stations"]
        for row in stations.values():
            self.assertEqual(len(row["hours"]), 96)
        records = [v for s in stations.values() for v in s["hours"].values()]
        self.assertEqual(sum(v["speed_m_s"] is not None for v in records), 1824)
        self.assertEqual(sum(v["from_deg"] is not None for v in records), 1721)
        self.assertEqual(sum(v["speed_m_s"] < .5 for v in records), 36)
        if not PUBLIC:
            baseline = read(HERE.parent / "results/hourly-check.json")
            for site, code in (("Dego", "ME00338"), ("Cadibona", "ME00200"), ("Savona", "ME00045")):
                for v in baseline[site]["cases"]:
                    self.assertEqual(stations[code]["hours"][v["start_utc"]],
                                     pair(v["obs_m_s"], v["obs_from_deg"]))

    def test_piemonte_replay(self):
        # The original six station vectors permit an offline independent replay.
        wrf = HERE.parent / ("data" if PUBLIC else "results")
        coastal = HERE.parents[1] if PUBLIC else Path(os.environ.get("COASTAL", "."))
        if not (coastal / "scripts/regional_results.py").exists():
            self.skipTest("Set COASTAL to the public coastal project")
        obs = expanded(read(DATA / "piemonte.json"))
        sample = read(DATA / "piemonte-openfoam.json")
        series = (wrf / "surface-series.npz").exists()
        actual = check(coastal, wrf, obs, sample, series)
        recorded = read(DATA / "piemonte-check.json")
        for mode, score in actual["target_scores"].items():
            for key, value in score.items():
                self.assertAlmostEqual(value, recorded["target_scores"][mode][key], places=7)
        if series:
            self.assertEqual(actual["wrf10_all_points"]["n"], recorded["wrf10_all_points"]["n"])
            self.assertAlmostEqual(actual["wrf10_all_points"]["nmae_percent"],
                                   recorded["wrf10_all_points"]["nmae_percent"], places=7)


if __name__ == "__main__":
    unittest.main()
