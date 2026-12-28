"""Reserve fresh output for untimed manuscript and inventory checks only."""
import os
from pathlib import Path
import re
import shutil

from common import REC, digest


GIB = 2**30


def volume(directory):
    return directory.stat().st_dev, shutil.disk_usage(directory).free


def reserve(label):
    if not re.fullmatch(r"R[0-9]+[a-z]?-all", label):
        raise ValueError("Expected an all-dataset audit label")
    primary, available = volume(REC)
    requested = os.environ.get("OH_AUDIT_STORE")
    dest = REC/"results"/label
    if dest.is_symlink() or dest.exists():
        raise FileExistsError(dest)
    if requested is None:
        base, tmp, work_free = dest.parent, REC/"tmp", available
    else:
        base = Path(requested)
        if not base.is_absolute() or base.resolve() != base or not base.is_dir():
            raise ValueError("Expected an absolute audit directory")
        other, work_free = volume(base)
        tmp = base/"tmp"
        if other == primary:
            raise ValueError("Expected an independent audit volume")
        for name, folder in [("TMPDIR", tmp), ("NUMBA_CACHE_DIR", base/"cache")]:
            if (os.environ.get(name) != str(folder) or not folder.is_dir()
                    or folder.resolve() != folder or volume(folder)[0] != other):
                raise ValueError("Place "+name+" on the audit volume")
    if work_free < 200*GIB or available < 190*GIB:
        raise ValueError("Insufficient space for audit")
    target = base/label
    target.mkdir(mode=0o700)
    if requested is not None:
        dest.symlink_to(target, target_is_directory=True)
        if not dest.samefile(target):
            raise ValueError("Wrong receipt directory")
    return target, tmp, dict(separate=requested is not None, primary_free=available,
                             output_free=work_free, policy=digest(__file__))
