"""Public offline tests for accepted inputs, interpolation boundaries and refusal of unsupported cases."""
import copy
import json
from pathlib import Path
import unittest
from query import HERE, predict

class ConditionalWindTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result=json.loads((HERE/"results.json").read_bytes())
        chosen=cls.result["training_record"]
        cls.obs={site:dict(hour_start=chosen["observed_hour_utc"],speed_m_s=chosen[site][0],from_deg=chosen[site][1])
                 for site in ("cadibona","mazzucca")}

    def test_native_point_and_clock_equivalence(self):
        obs=copy.deepcopy(self.obs)
        obs["mazzucca"]["hour_start"]="2026-11-04T15:00:00+01:00"
        output=predict(self.result,obs)
        self.assertEqual(output["field_velocity_multiplier"],1)
        self.assertAlmostEqual(output["stations"]["Dego"]["estimated_speed_m_s"],1.3855205823380696)
        self.assertEqual(output["stations"]["Dego"]["comparison_hours"],123)

    def test_response_scales_with_valley_driver_only(self):
        obs=copy.deepcopy(self.obs)
        obs["mazzucca"]["speed_m_s"]*=2
        obs["cadibona"]["speed_m_s"]=4.
        output=predict(self.result,obs)
        self.assertEqual(output["field_velocity_multiplier"],2.)
        self.assertAlmostEqual(output["stations"]["Dego"]["estimated_speed_m_s"],2*1.3855205823380696)

    def test_outside_regime(self):
        for site,key,value in [("cadibona","hour_start","2026-11-04T13:00:00Z"),
                               ("mazzucca","hour_start","2026-11-04T14:00:00"),
                               ("mazzucca","from_deg",337.5),("cadibona","from_deg",270),
                               ("mazzucca","speed_m_s",0.1),("cadibona","speed_m_s",25),
                               ("mazzucca","speed_m_s",float('nan')),("cadibona","from_deg",float('inf'))]:
            with self.subTest(site=site,key=key,value=value):
                obs=copy.deepcopy(self.obs)
                obs[site][key]=value
                with self.assertRaises(ValueError): predict(self.result,obs)
        for t in ("2026-07-14T01:00:00Z","2026-11-14T00:30:00Z"):
            with self.subTest(timestamp=t):
                obs=copy.deepcopy(self.obs)
                for record in obs.values(): record["hour_start"]=t
                with self.assertRaises(ValueError): predict(self.result,obs)

if __name__=="__main__":
    unittest.main()
