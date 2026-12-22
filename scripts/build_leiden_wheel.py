"""Build an optional Linux Leiden wheel without modifying the active environment."""
import argparse
import hashlib
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from urllib.request import urlopen


# Versions used together by the upstream leidenalg 0.11.0 Linux build.
IGRAPH = (
    "https://github.com/igraph/igraph/releases/download/1.0.0/igraph-1.0.0.tar.gz",
    "91e23e080634393dec4dfb02c2ae53ac4e3837172bb9047d32e39380b16c0bb0",
)
LEIDEN_CORE = (
    "https://codeload.github.com/vtraag/libleidenalg/tar.gz/7ce12032cd61a38caebc52881ce1f1a1be4f0d28",
    "204977fe0ff81d2850643537ab6b622e25177c121b230ea60abf4912985846ab",
)
LEIDEN_PYTHON = (
    "https://files.pythonhosted.org/packages/5d/a5/853e93441aed7f82b0389f86f37e19413e817ba0c54cc790895935256968/leidenalg-0.11.0.tar.gz",
    "f454be96bbc8089ea2a90ca853d8d389ab646de964a03bd58417f8b29ff8ef5d",
)


def unpack(source, directory):
    url, expected = source
    directory.mkdir()
    archive = directory.with_suffix(".tar.gz")
    digest = hashlib.sha256()
    with urlopen(url, timeout=90) as response, archive.open("xb") as out:
        while chunk := response.read(1 << 20):
            digest.update(chunk)
            out.write(chunk)
    if digest.hexdigest() != expected:
        raise ValueError(f"Source checksum mismatch: {url}")
    subprocess.run(["cmake", "-E", "tar", "xzf", str(archive)], cwd=directory, check=True)
    root, = directory.iterdir()
    return root


def build_library(source, build, prefix, jobs, *options):
    # Link both native libraries into the extension, with no runtime
    # dependency on a temporary build directory or a system libigraph.
    subprocess.run([
        "cmake", "-S", str(source), "-B", str(build),
        f"-DCMAKE_INSTALL_PREFIX={prefix}", "-DCMAKE_INSTALL_LIBDIR=lib",
        "-DCMAKE_BUILD_TYPE=Release", "-DCMAKE_POSITION_INDEPENDENT_CODE=ON",
        "-DBUILD_SHARED_LIBS=OFF", "-DBUILD_TESTING=OFF", *options,
    ], check=True)
    subprocess.run(["cmake", "--build", str(build), "--target", "install",
                    "--parallel", str(jobs)], check=True)


def build_wheel(root, output, jobs):
    wrapper = unpack(LEIDEN_PYTHON, root / "wrapper")
    igraph = unpack(IGRAPH, root / "igraph")
    leiden = unpack(LEIDEN_CORE, root / "leiden")
    prefix = wrapper / "build-deps" / "install"
    build_library(igraph, root / "build-igraph", prefix, jobs,
                  "-DIGRAPH_GLPK_SUPPORT=OFF", "-DIGRAPH_GRAPHML_SUPPORT=OFF",
                  "-DIGRAPH_OPENMP_SUPPORT=OFF", "-DIGRAPH_USE_INTERNAL_BLAS=ON",
                  "-DIGRAPH_USE_INTERNAL_LAPACK=ON", "-DIGRAPH_USE_INTERNAL_ARPACK=ON",
                  "-DIGRAPH_USE_INTERNAL_GMP=ON", "-DIGRAPH_WARNINGS_AS_ERRORS=OFF")
    build_library(leiden, root / "build-leiden", prefix, jobs,
                  f"-Digraph_DIR={prefix}/lib/cmake/igraph",
                  "-DCMAKE_DISABLE_FIND_PACKAGE_Git=ON")
    subprocess.run([sys.executable, "-m", "pip", "wheel", "--no-deps", "--no-cache-dir",
                    "--wheel-dir", str(output), str(wrapper)], check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=2, help="parallel build jobs")
    parser.add_argument("--output-dir", type=Path, default=Path("dist/leiden"))
    args = parser.parse_args()
    if sys.platform != "linux" or sys.implementation.name != "cpython":
        parser.error("Use the standard leidenalg package outside Linux CPython")
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    with TemporaryDirectory() as tmp:
        build_wheel(Path(tmp).resolve(), args.output_dir.resolve(), args.jobs)


if __name__ == "__main__":
    main()
