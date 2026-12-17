#!/usr/bin/env bash
set -euo pipefail

if [[ $# != 8 && $# != 9 ]]; then
    echo "Usage: $0 HIERANOID_SOURCE CONDA_ENV LEGACY_BLAST_BIN INPUT_DIR INPUT_HASHES GUIDE_TREE OUTPUT_DIR CONDA_EXE [COMPLETED_NODE_SOURCE]" >&2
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
export HIERANOID_PYTHON=$(command -v python3)
export HIERANOID_MAFFT=$(realpath -e "${HIERANOID_MAFFT:-$(command -v mafft)}")
export HIERANOID_LONG_ALIGNER="$script_dir/hieranoid_long_alignment.py"
[[ -x "$HIERANOID_MAFFT" ]]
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
"$HIERANOID_MAFFT" --version > mafft-version.txt 2>&1
sha256sum "$HIERANOID_MAFFT" "$HIERANOID_LONG_ALIGNER" native/lib/Hieranoid/{Comparison.pm,Comparison/Summarizer.pm} > alignment-runtime.sha256
sha256sum native/lib/Hieranoid/Comparison/OrthologySearch/{SimilaritySearch.pm,SimilaritySearch/SequenceSearch.pm} > search-runtime.sha256

if [[ $# == 9 ]]; then
    previous=$(realpath -e "$9")
    printf '%s\n' "$previous" > resumed-from.txt
    PYTHONPATH="$(dirname "$script_dir")" python3 -m benchmark_tools.resume_hieranoid_benchmark \
        "$HIERANOID_WORK" "$previous" > remaining-nodes.txt 2> resume.log
fi

cd native
cmd=("$HIERANOID_ENV/bin/perl" -I lib hieranoid.pl)
if [[ $# == 9 ]]; then
    while IFS= read -r node; do
        [[ -n "$node" ]] || continue
        printf '%q ' "${cmd[@]}" -n "$node" >> ../command.txt
        printf '\n' >> ../command.txt
        /usr/bin/time -a -v -o ../time.txt "${cmd[@]}" -n "$node" >> ../native.log 2>&1
        test -s "mkad/nodes/$node/$node.expandedGroups.txt"
    done < ../remaining-nodes.txt
else
    printf '%q ' "${cmd[@]}" > ../command.txt
    printf '\n' >> ../command.txt
    /usr/bin/time -v -o ../time.txt "${cmd[@]}" > ../native.log 2>&1
fi
# The legacy entry point can exit successfully after incomplete inference.
workers=$(( ${SLURM_CPUS_PER_TASK:-1} / ${HIERANOID_BLAST_THREADS:-1} ))
python3 "$script_dir/hieranoid_benchmark_outputs.py" "$HIERANOID_WORK" --workers "$workers" > ../output-validation.tsv
