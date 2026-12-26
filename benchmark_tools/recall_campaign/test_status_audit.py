import pytest
from status_audit import outcome


def test_read_log_status():
    assert outcome("Exit status: 0\n")==0
    assert outcome("Exit status: 17\n")==17
    for wrong in ("","Exit status: 0\nExit status: 0\n","Command terminated by signal 11\nExit status: 0\n"):
        with pytest.raises(ValueError):
            outcome(wrong)
