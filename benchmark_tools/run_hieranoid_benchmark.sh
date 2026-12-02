#!/usr/bin/env bash
set -euo pipefail

if [[ $# != 8 ]]; then
    echo "Usage: $0 HIERANOID_SOURCE CONDA_ENV LEGACY_BLAST_BIN INPUT_DIR INPUT_HASHES GUIDE_TREE OUTPUT_DIR CONDA_EXE" >&2
    exit 2
fi
source_dir=$(realpath -e "$1")
export HIERANOID_ENV=$(realpath -e "$2")
export HIERANOID_BLAST=$(realpath -e "$3")
input=$(realpath -e "$4")
hashes=$(realpath -e "$5")
guide=$(realpath -e "$6")
export HIERANOID_WORK=$(realpath -m "$7")
conda=$(realpath -e "$8")
script_dir=$(dirname "$(realpath "${BASH_SOURCE[0]}")")
export LC_ALL=C PERL_HASH_SEED=0 PERL_PERTURB_KEYS=0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLASTMAT="$(dirname "$HIERANOID_BLAST")/data"
[[ $(git -C "$source_dir" rev-parse HEAD) == a4e20664efbff86d2747f17728a04541cad88749 ]]
[[ -x "$HIERANOID_ENV/bin/perl" && -x "$HIERANOID_ENV/bin/muscle" && -x "$HIERANOID_BLAST/blastall" ]]
openssh_modules="$(dirname "$HIERANOID_ENV")/hieranoid-perl-overlay/usr/share/perl5"
test -f "$openssh_modules/Net/OpenSSH.pm"
export PERL5LIB="$openssh_modules"

mkdir "$HIERANOID_WORK"
cd "$HIERANOID_WORK"
mkdir native
git -C "$source_dir" archive HEAD | tar -x -C native
mkdir -p native/mkad/log
python3 "$script_dir/stage_hieranoid_benchmark.py" "$input" "$hashes" "$guide" "$HIERANOID_WORK" > stage.log
cp "$hashes" input.sha256
sha256sum "$guide" guide.nwk native/lib/Configurations/Configuration.pm > guides-and-config.sha256
git -C "$source_dir" rev-parse HEAD > source.commit
"$conda" list --explicit -p "$HIERANOID_ENV" > runtime.lock
sha256sum "$openssh_modules/Net/OpenSSH.pm" "$HIERANOID_BLAST"/{blastall,formatdb} > runtime-extra.sha256

cd native
cmd=("$HIERANOID_ENV/bin/perl" -I lib hieranoid.pl)
printf '%q ' "${cmd[@]}" > ../command.txt
printf '\n' >> ../command.txt
/usr/bin/time -v -o ../time.txt "${cmd[@]}" > ../native.log 2>&1
# The legacy entry point can exit successfully after incomplete inference.
python3 "$script_dir/hieranoid_benchmark_outputs.py" "$HIERANOID_WORK" > ../output-validation.tsv
