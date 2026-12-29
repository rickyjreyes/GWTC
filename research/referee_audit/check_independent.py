"""Independent numerical smoke checks; run with audit dependencies installed."""
import unittest
from independent import *
from verify_receipts import numerical_verdict

class AuditChecks(unittest.TestCase):
    def test_frozen_model(self):
        t,h5,h6=mass_split()
        self.assertEqual([len(t),len(h5),len(h6)],[173,104,67])
        self.assertAlmostEqual(stat(h6),5.501922928433937,places=11)
        self.assertAlmostEqual(stat(h5),9.950185579607101,places=11)
        weights=phase_weights([K],t,H)[0]
        self.assertAlmostEqual(float(weights.sum()),1.,places=14)
        self.assertAlmostEqual(float(weights@np.exp(a*C+b*S)),Z,places=7)
    def test_coordinate_change(self):
        t,_,x=mass_split()
        q0=kde_log(x,t,H);q1=q0+a*np.cos(K*x)+b*np.sin(K*x)-np.log(Z)
        self.assertAlmostEqual(2*np.sum((q1-x)-(q0-x)),stat(x),places=12)
    def test_machine_rule(self):
        primary=json.loads((V6/"results/future_result_GWTC-6.0.json").read_text())
        config=json.loads((V6/"frozen_inputs/protocols/future_gwtc_v1.json").read_text())
        v=numerical_verdict(primary,config)
        self.assertEqual(v["evaluator_verdict"],"PASS_FUTURE_FROZEN_MODE")
        self.assertAlmostEqual(v["p"],84/10001,places=15)
if __name__=="__main__": unittest.main()
