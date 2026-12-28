"""R959-962. Check source equivalence of the two ranking modules and the unchanged CPU build."""
from common import HERE,REC,digest,read


LOCK = "8e04d3dd1785f241f8f5bcbd50498c0ba40a8371764e8da14ff8c5ff3868688d"
BASE = "3b3f56cbefc1550a429d51b9dc00350baddb325aacd3cf9e0b070dd71e41f181"
GUARD = {"compact_recovery.py","recovery_evidence.py"}
CUDA = "search/csrc/hmm_viterbi_cuda.so"


def original():
    prior = HERE/"R540_frozen.json"
    if (digest(prior)!=BASE or digest(HERE/"GUARD_RELEASE.md")!=LOCK or
            digest(REC/"release01.json")!=BASE):
        raise ValueError("Wrong control or test protocol")
    return read(prior)


def comparison(base,trial):
    if (set(base["files"])!=set(trial["files"]) or set(base["sources"])!=set(trial["sources"])
            or any(trial[k]!=base[k] for k in ("leiden","script","python","driver"))):
        raise ValueError("Wrong environment or files")
    for group,expected in (("files",GUARD),("sources",{"orthohmm/"+k for k in GUARD})):
        changed = {k for k,v in trial[group].items() if base[group][k]!=v}
        if group=="files":
            changed.discard(CUDA)
        if changed!=expected:
            raise ValueError(("Unexpected scope",group,changed))
    if any(trial["files"][k]!=trial["sources"]["orthohmm/"+k] for k in GUARD):
        raise ValueError("Compiled source mismatch")


def build(name,stamp):
    file = REC/(name+".json")
    root = REC/name/"orthohmm"
    if digest(file)!=stamp:
        raise ValueError("Different build receipt")
    trial = read(file)
    comparison(original(),trial)
    actual = {p.relative_to(root).as_posix():digest(p) for p in root.rglob("*")
              if p.is_file() and p.suffix in (".py",".so")}
    if (trial["build"]!=name or trial["dirty"] or actual!=trial["files"]
            or trial["status"] not in ("validation","frozen")):
        raise ValueError("Different package or uncommitted trial")
    return trial
