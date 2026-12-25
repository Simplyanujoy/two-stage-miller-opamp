import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))
import opamp as o

def test_ac_specs():
    *_, gain, ugf, pm = o.metrics(o.BASE)
    assert gain >= 60
    assert 9e6 <= ugf <= 11e6
    assert pm >= 60

def test_output_bias():
    v, _ = o.bias_point(o.BASE)
    assert abs(v[o.I['out']]-o.VCM) < 1e-3
