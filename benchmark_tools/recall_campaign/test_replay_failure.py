import pytest

from replay_failure import trace


def test_require_failed_boundary_not_just_equal_groups():
    layers = [dict(i=i) for i in range(4)]
    prefix = "\n".join("stock pass " + repr(row) for row in layers)
    status = ("\nFatal Python error: Segmentation fault\nGarbage-collecting\n"
              "read_index_clusters\nline 47 in recover_families\n")
    assert trace(prefix+status, layers) == layers
    with pytest.raises(ValueError):
        trace(prefix, layers)
    with pytest.raises(ValueError):
        trace(prefix+status, layers[::-1])
