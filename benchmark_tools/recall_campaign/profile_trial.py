"""R233. Production profiles built by the optional weighted-column fast path."""
from pathlib import Path
import sys

import profile_bank as bank
from common import REC,read,write,digest,PIN
from sim_cli import identity

BUILD="weight01"


def verify():
    if Path(bank.pe.__file__).resolve().parent!=REC/BUILD/"orthohmm/search":
        raise ValueError("Not the candidate weighting code")
    expected=read(REC/"frozen01.json")
    if digest(REC/"frozen01.json")!=PIN["production_candidate"]["freeze_sha256"]:
        raise ValueError("Unrecognized baseline")
    baseline=identity(REC/"frozen01")
    revised=identity(REC/BUILD)
    diff={f for f in set(baseline)|set(revised) if baseline.get(f)!=revised.get(f)}
    if (baseline!=expected["files"] or
        diff-{"search/csrc/hmm_viterbi_cuda.so"}!={"helpers.py","search/msa_profile.py"} or
        digest(REC/"report01/orthohmm/helpers.py")!=revised["helpers.py"]):
        raise ValueError("Unrecognized changes")
    return revised


def run(dataset,dest):
    bank.worker_check=verify
    bank.validate=verify
    bank.run(dataset,dest)
    write(dest/"verification_build.json",dict(driver=digest(__file__),
          receipt=digest(dest/"verified.json"),build=BUILD,build_files=verify()))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
