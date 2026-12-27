import pytest
import wheel_check as w
from wheel_build import check_files
from common import digest


def example():
    digest0 = "0"*64
    pin = dict(app="exact",files={"core.py":digest0,**{f"search/csrc/{name}.so":digest0
               for name in ("kmer_prefilter","hmm_viterbi","pair_align")}})
    builds = [dict(target=t, archive=digest0,commit="exact", avx2=str(t=="native"),python_files="1",
                   kmer_prefilter=digest0,hmm_viterbi=digest0 if t=="native" else "f"*64,pair_align=digest0)
              for t in ("baseline","native")]
    records = []
    for profile, (target, n, jit) in w.PROFILES.items():
        for case, reference in w.CASES.items():
            for mode in ("seq","phy"):
                rec = dict(dataset=profile,target=target,threads=str(n),jit=str(jit),reference=reference,
                    case=case,mode=mode,**dict.fromkeys(w.SHAS,digest0),scores="5",n_groups="1",
                    precision="0.5",recall="0.5",f1="0.5",tp="2",fp="2",fn="2")
                if mode=="seq":
                    rec.update(pairs="NA",reconciliation="NA")
                records.append(rec)
    return builds, records, pin


@pytest.mark.parametrize("field,altered",[
    ("fingerprint","e"*64), ("reconciliation","a"*64), ("products",""), ("n_groups","3"),
    ("threads","6"), ("reference","R151"), ("recall","nan"), ("tp","1"), ("case","unknown")])
def test_perfect_score_agreement_is_not_sufficient(field,altered):
    builds, observations, pin = example()
    assert w.check(builds,observations,pin)==24
    observations[-1][field] = altered
    with pytest.raises(ValueError):
        w.check(builds,observations,pin)


def test_full_grid_required_and_different_viterbi_kernels():
    builds, observations, pin = example()
    for subset in (observations[:-1], observations+[observations[0]]):
        with pytest.raises(ValueError):
            w.check(builds,subset,pin)
    builds[0]["hmm_viterbi"] = builds[1]["hmm_viterbi"]
    with pytest.raises(ValueError):
        w.check(builds,observations,pin)


def test_check_wheel_missing_kernel_or_changed_python(tmp_path):
    e = {}
    for name in ("a.py","a.so","b.so","c.so"):
        (tmp_path/name).write_bytes(b"abc")
        e[name] = digest(tmp_path/name)
    assert check_files(tmp_path,e)==e
    (tmp_path/"a.py").write_bytes(b"other")
    with pytest.raises(ValueError):
        check_files(tmp_path,e)
    (tmp_path/"a.py").write_bytes(b"abc")
    (tmp_path/"a.so").unlink()
    with pytest.raises(ValueError):
        check_files(tmp_path,e)
