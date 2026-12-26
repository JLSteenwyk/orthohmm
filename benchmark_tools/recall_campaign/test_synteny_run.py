import pytest
import synteny_run as s


@pytest.mark.parametrize("arm",list(s.ARMS))
@pytest.mark.parametrize("mode",["seq","phy"])
def test_settings(tmp_path,arm,mode):
    method,cmd=s.command(arm,mode,tmp_path,"tool")
    assert method.endswith(mode)
    assert ("--family_recovery" in cmd)==(arm=="recovery")
    assert ("-og" in cmd)==(arm=="of" and mode=="seq")
    if arm=="of":
        assert cmd[cmd.index("-t")+1]==cmd[cmd.index("-a")+1]=="8"
        assert ("--no-fix-files" in cmd)==(mode=="seq")
    else:
        assert cmd[cmd.index("-c")+1]=="8"
        assert ("--phylogeny" in cmd)==(mode=="phy")
        assert cmd[cmd.index("--search_result_order")+1]=="canonical"
