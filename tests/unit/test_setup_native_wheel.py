from pathlib import Path
import runpy
import subprocess
import ctypes
import shutil
import os
import platform
import shlex

import setuptools
from setuptools.command.build_py import build_py
import pytest


@pytest.mark.parametrize("target", [None, "native", "baseline"])
@pytest.mark.parametrize("host_flags", [False, True])
@pytest.mark.parametrize("generic_x86", [False, True])
def test_cpu_target_controls_flags(tmp_path, monkeypatch, target, host_flags, generic_x86):
    monkeypatch.delenv("ORTHOHMM_CPU_TARGET", raising=False)
    if target is not None:
        monkeypatch.setenv("ORTHOHMM_CPU_TARGET", target)
    monkeypatch.setattr(setuptools, "setup", lambda **kwargs: None)
    namespace = runpy.run_path(str(Path(__file__).resolve().parents[2] / "setup.py"))
    builder = namespace["build_cpu_kernels"]
    probes, commands = [], []

    def supports(flag, cc):
        probes.append(flag)
        if flag == "-march=x86-64":
            return generic_x86
        return host_flags if flag == "-march=native" else True

    monkeypatch.setitem(builder.__globals__, "_have_gcc", lambda: True)
    monkeypatch.setitem(builder.__globals__, "_gcc_supports", supports)
    monkeypatch.setitem(builder.__globals__, "_run", lambda cmd: commands.append(cmd) or True)
    built = builder(tmp_path)
    baseline = target == "baseline"
    assert len(built) == 3
    assert "hmm_viterbi.so" in built
    assert all(("-march=native" in cmd) == (not baseline and host_flags) for cmd in commands)
    assert all("-mavx2" not in cmd for cmd in commands)
    if baseline:
        assert probes == ["-fopenmp", "-march=x86-64"]
    else:
        assert probes == ["-fopenmp", "-march=native"]
    assert all(("-march=x86-64" in cmd) == (baseline and generic_x86) for cmd in commands)


@pytest.mark.skipif(platform.machine().lower() not in {"x86_64", "amd64"}, reason="x86 compiler-default regression")
def test_baseline_overrides_a_real_avx2_compiler_default(tmp_path, monkeypatch):
    compiler = shutil.which("gcc")
    if compiler is None:
        pytest.skip("Native GCC required")
    tools = tmp_path / "tools"
    tools.mkdir()
    wrapper = tools / "gcc"
    wrapper.write_text("#!/bin/sh\nexec " + shlex.quote(compiler) + ' -march=x86-64-v3 "$@"\n')
    wrapper.chmod(0o755)
    monkeypatch.setenv("PATH", str(tools) + os.pathsep + os.defpath)
    monkeypatch.setenv("ORTHOHMM_CPU_TARGET", "baseline")
    monkeypatch.setattr(setuptools, "setup", lambda **kwargs: None)
    root = Path(__file__).resolve().parents[2]
    namespace = runpy.run_path(str(root / "setup.py"))
    if not namespace["_gcc_supports"]("-fopenmp", cc="gcc"):
        pytest.skip("GCC with OpenMP required")
    macros = subprocess.check_output([str(wrapper), "-dM", "-E", "-"], input="", text=True)
    assert "#define __AVX2__ 1" in macros
    source = tmp_path / "csrc"
    source.mkdir()
    for name, _ in namespace["CPU_KERNELS"]:
        shutil.copyfile(root / "orthohmm/search/csrc" / name, source / name)
    assert len(namespace["build_cpu_kernels"](source)) == 3
    library = ctypes.CDLL(str(source / "hmm_viterbi.so"))
    library.hmm_have_avx2.restype = ctypes.c_int32
    assert library.hmm_have_avx2() == 0


@pytest.mark.skipif(platform.machine().lower() not in {"x86_64", "amd64"}, reason="x86 target substitution")
def test_native_build_respects_non_avx2_target(tmp_path, monkeypatch):
    monkeypatch.setenv("ORTHOHMM_CPU_TARGET", "native")
    monkeypatch.setattr(setuptools, "setup", lambda **kwargs: None)
    root = Path(__file__).resolve().parents[2]
    namespace = runpy.run_path(str(root / "setup.py"))
    if not shutil.which("gcc") or not namespace["_gcc_supports"]("-fopenmp"):
        pytest.skip("GCC with OpenMP required")
    for name, _ in namespace["CPU_KERNELS"]:
        shutil.copyfile(root / "orthohmm/search/csrc" / name, tmp_path / name)

    # Simulate a pre-AVX2 host on a compiler capable of emitting AVX2.
    builder = namespace["build_cpu_kernels"]
    def compile_for_old_cpu(cmd):
        flags = ["-march=x86-64" if arg == "-march=native" else arg for arg in cmd]
        subprocess.run(flags, check=True)
        return True

    monkeypatch.setitem(builder.__globals__, "_run", compile_for_old_cpu)
    assert len(builder(tmp_path)) == 3
    lib = ctypes.CDLL(str(tmp_path / "hmm_viterbi.so"))
    assert lib.hmm_have_avx2() == 0
    assert lib.hmm_multipair_width() == 1


@pytest.mark.parametrize("target", ["", "generic", "NATIVE", "baseline "])
def test_invalid_cpu_target_fails_before_compilation(tmp_path, monkeypatch, target):
    monkeypatch.setenv("ORTHOHMM_CPU_TARGET", target)
    monkeypatch.setattr(setuptools, "setup", lambda **kwargs: None)
    namespace = runpy.run_path(str(Path(__file__).resolve().parents[2] / "setup.py"))
    builder = namespace["build_cpu_kernels"]
    monkeypatch.setitem(builder.__globals__, "_have_gcc", lambda: pytest.fail("compiler probed"))
    with pytest.raises(ValueError, match="ORTHOHMM_CPU_TARGET"):
        builder(tmp_path)


def test_baseline_cpu_libraries_compile_and_load(tmp_path, monkeypatch):
    monkeypatch.setenv("ORTHOHMM_CPU_TARGET", "baseline")
    monkeypatch.setattr(setuptools, "setup", lambda **kwargs: None)
    root = Path(__file__).resolve().parents[2]
    namespace = runpy.run_path(str(root / "setup.py"))
    cc = "gcc" if shutil.which("gcc") else "cc"
    if not namespace["_have_gcc"]() or not namespace["_gcc_supports"]("-fopenmp", cc=cc):
        pytest.skip("C compiler with OpenMP required")
    for name, _ in namespace["CPU_KERNELS"]:
        shutil.copyfile(root / "orthohmm/search/csrc" / name, tmp_path / name)
    built = namespace["build_cpu_kernels"](tmp_path)
    assert set(built) == {"hmm_viterbi.so", "kmer_prefilter.so", "pair_align.so"}
    for name in built:
        lib = ctypes.CDLL(str(tmp_path / name))
        if name == "hmm_viterbi.so":
            lib.hmm_have_avx2.restype = ctypes.c_int32
            assert lib.hmm_have_avx2() == 0


def test_ctypes_distribution_is_not_platform_independent(monkeypatch):
    captured = {}
    monkeypatch.setattr(setuptools, "setup", lambda **kwargs: captured.update(kwargs))
    runpy.run_path(str(Path(__file__).resolve().parents[2] / "setup.py"))
    distribution = captured["distclass"]()
    assert distribution.has_ext_modules()
    assert not distribution.is_pure()
    command = distribution.get_command_obj("bdist_wheel")
    command.ensure_finalized()
    assert command.root_is_pure is False
    assert command.get_tag()[2] != "any"
    assert captured["entry_points"]["console_scripts"] == [
        "orthohmm = orthohmm.orthohmm:main"
    ]


@pytest.mark.parametrize("compiler_available", [False, True])
def test_wheel_build_excludes_stale_native_files(tmp_path, monkeypatch, compiler_available):
    captured = {}
    monkeypatch.setattr(setuptools, "setup", lambda **kwargs: captured.update(kwargs))
    runpy.run_path(str(Path(__file__).resolve().parents[2] / "setup.py"))
    command_class = captured["cmdclass"]["build_py"]
    command = command_class(captured["distclass"]())
    command.build_lib = str(tmp_path / "build")
    source = tmp_path / "source"
    source.mkdir()
    (source / "hmm_viterbi.so").write_bytes(b"stale source binary")
    target = Path(command.build_lib) / "orthohmm" / "search" / "csrc"
    target.mkdir(parents=True)
    (target / "old_kernel.so").write_bytes(b"stale build binary")

    def copy_package(_command):
        (target / "hmm_viterbi.c").write_text("/* source */\n")
        (target / "hmm_viterbi.so").write_bytes(b"stale copied binary")

    calls = []

    def compile_cpu(directory):
        assert directory == target
        assert not list(directory.glob("*.so"))
        assert (directory / "hmm_viterbi.c").is_file()
        calls.append("cpu")
        if compiler_available:
            (directory / "hmm_viterbi.so").write_bytes(b"fresh binary")
        return ["hmm_viterbi.so"] if compiler_available else []

    def compile_cuda(directory):
        assert directory == target
        calls.append("cuda")
        return []

    monkeypatch.setattr(build_py, "run", copy_package)
    monkeypatch.setitem(command_class.run.__globals__, "CSRC", source)
    monkeypatch.setitem(command_class.run.__globals__, "build_cpu_kernels", compile_cpu)
    monkeypatch.setitem(command_class.run.__globals__, "build_cuda_kernels", compile_cuda)
    command.run()
    assert calls == ["cpu", "cuda"]
    assert (source / "hmm_viterbi.so").read_bytes() == b"stale source binary"
    assert not (target / "old_kernel.so").exists()
    if compiler_available:
        assert (target / "hmm_viterbi.so").read_bytes() == b"fresh binary"
    else:
        assert not list(target.glob("*.so"))


@pytest.mark.parametrize("backend", ["cpu", "cuda"])
@pytest.mark.parametrize("outcome", ["success", "partial_failure", "no_output_failure"])
def test_kernel_build_discards_failed_outputs(tmp_path, monkeypatch, backend, outcome):
    monkeypatch.setattr(setuptools, "setup", lambda **kwargs: None)
    namespace = runpy.run_path(str(Path(__file__).resolve().parents[2] / "setup.py"))
    builder = namespace[f"build_{backend}_kernels"]
    globals_ = builder.__globals__
    monkeypatch.setitem(globals_, "_have_gcc", lambda: True)
    monkeypatch.setitem(globals_, "_have_nvcc", lambda: True)
    monkeypatch.setitem(globals_, "_gcc_supports", lambda *args, **kwargs: True)
    kernels = namespace[f"{backend.upper()}_KERNELS"]
    expected = []
    for kernel in kernels:
        (tmp_path / kernel[0]).write_text("/* fixture */\n")
        expected.append(Path(kernel[0]).with_suffix(".so").name)

    def compile_command(argv, cwd=None):
        target = Path(argv[argv.index("-o") + 1])
        if outcome != "no_output_failure":
            target.write_bytes(b"complete" if outcome == "success" else b"partial")
        if outcome != "success":
            raise subprocess.CalledProcessError(1, argv)

    monkeypatch.setattr(subprocess, "check_call", compile_command)
    built = builder(tmp_path)
    if outcome == "success":
        assert built == expected
        assert all((tmp_path / name).read_bytes() == b"complete" for name in expected)
    else:
        assert built == []
        assert not list(tmp_path.glob("*.so"))
    assert all((tmp_path / kernel[0]).is_file() for kernel in kernels)
