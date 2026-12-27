"""Check the locked CPU binding and ensure the alias is temporary."""
from unittest.mock import patch
import broad_launch as wrapper


def test_dispatch():
    base = wrapper.cli.cli
    def check(*args):
        assert base.sim.pin_cores is base.cli.sim.pin_cores
        return args
    with patch.object(wrapper.broad_cli,"run",check):
        assert wrapper.launch("R704-p0",0,"stamp")==("R704-p0",0,"stamp")
    assert not hasattr(base,"sim")
