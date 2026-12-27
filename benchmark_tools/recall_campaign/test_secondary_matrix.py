from types import SimpleNamespace as Obj

import numpy as np
import pytest

import secondary_matrix as m


def sample():
    query = Obj(lengths=np.array([2, 4], np.int32))
    target = Obj(lengths=np.array([5, 6, 8], np.int32))
    pending = np.array([[1, -1], [0, 2]], np.int32)
    result = Obj(query_indices=np.array([0, 1, 1]), target_indices=np.array([1, 0, 2]),
                 candidate_count=3, scores=np.array([0, 3, 5])/np.sqrt([12, 20, 32]),
                 evalues=np.array([1., .01, .009]))
    return query, target, pending, result, np.array([0, 3, 5], np.int32), .01


def test_check_keeps_zero_and_equality_but_counts_strict_threshold():
    row = m.check_scores(*sample())
    assert [row[k] for k in ("width", "proposals", "significant", "max_raw")] == [2, 3, 1, 5]


@pytest.mark.parametrize("field", ["scores", "query_indices", "target_indices", "evalues"])
def test_reject_change_even_for_nonsignificant_pair(field):
    args = sample()
    arr = getattr(args[3], field)
    arr[0] = np.nan if field == "evalues" else arr[0]+1
    with pytest.raises(ValueError):
        m.check_scores(*args)


@pytest.mark.parametrize("mode", ["native", "scalar"])
def test_kernel_path_is_explicit(mode, tmp_path, monkeypatch):
    monkeypatch.setattr(m, "task_cpus", lambda: 4)
    paths = []
    def native(*args, **kwargs):
        paths.append(("native", kwargs))
    def scalar(*args, **kwargs):
        paths.append(("scalar", kwargs))
    monkeypatch.setattr(m.viterbi, "batch_viterbi_multipair_c", native)
    monkeypatch.setattr(m.viterbi, "batch_viterbi_c", scalar)
    wrapper = m.Monitor(tmp_path, mode, .01)
    wrapper.score_block(n_threads=4)
    with pytest.raises(ValueError):
        wrapper.score_block(n_threads=2)
    assert paths == [(mode, dict(n_threads=4) if mode == "native"
                      else dict(n_threads=4, xdrop=0, use_avx2=False))]
