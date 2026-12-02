#!/usr/bin/env bash
set -euo pipefail

if [[ $# != 6 ]]; then
    echo "Usage: $0 qfo|three-kingdoms TOOL_ROOT SOFTWARE_ROOT INPUT_DIR INPUT_HASHES OUTPUT_DIR" >&2
    exit 2
fi
dataset=$1
tools=$(realpath -e "$2")
software=$(realpath -e "$3")
input=$(realpath -e "$4")
hashes=$(realpath -e "$5")
output=$(realpath -m "$6")
threads=${SLURM_CPUS_PER_TASK:-2}
source_dir="$tools/broccoli-v1.2"
[[ $(git -C "$source_dir" rev-parse HEAD) == f5667d7d67d3ac0b13033dbcb07e67134fa765d4 ]]
export PYTHONHASHSEED=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export LC_ALL=C

cmd=("$tools/broccoli-venv/bin/python" "$source_dir/broccoli.py"
    -dir "$output/input" -ext .fasta -threads "$threads"
    -path_diamond "$software/diamond-linux64/diamond"
    -path_fasttree "$software/FastTree_v220/FastTree")
case "$dataset" in
    qfo) cmd+=(-not_same_sp); expected=78 ;;
    three-kingdoms) cmd+=(-steps 1,2,3); expected=12 ;;
    *) echo "Unsupported dataset: $dataset" >&2; exit 2 ;;
esac

mkdir "$output"
cd "$output"
mkdir input
files=("$input"/*.fasta)
[[ ${#files[@]} == "$expected" ]]
cp -- "${files[@]}" input/
(cd input && sha256sum --strict -c "$hashes") > input-verification.txt
[[ $(wc -l < input-verification.txt) == "$expected" ]]
cp "$hashes" input.sha256
git -C "$source_dir" rev-parse HEAD > source.commit
"${cmd[0]}" -m pip freeze > python-dependencies.txt
printf '%q ' "${cmd[@]}" > command.txt
printf '\n' >> command.txt
/usr/bin/time -v -o time.txt "${cmd[@]}" > native.log 2>&1

test -s dir_step3/orthologous_groups.txt
awk '/^#/ { next } { sub(/\t/, ": "); print }' dir_step3/orthologous_groups.txt > orthogroups.txt
if [[ "$dataset" == qfo ]]; then
    test -s dir_step4/orthologous_pairs.txt
fi
