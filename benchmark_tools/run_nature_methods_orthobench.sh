#!/usr/bin/env bash
set -euo pipefail

# Local matched-input pilots, not exact reproductions of the paper's runs.
if [[ $# != 5 ]]; then
    echo "Usage: $0 METHOD TOOL_ROOT SOFTWARE_ROOT BENCHMARK_DIR OUTPUT_DIR" >&2
    exit 2
fi
method=$1
tools=$(realpath -e "$2")
software=$(realpath -e "$3")
benchmark=$(realpath -e "$4")
output=$(realpath -m "$5")
threads=${SLURM_CPUS_PER_TASK:-2}
script_dir=$(dirname "$(realpath "${BASH_SOURCE[0]}")")
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONHASHSEED=0
export PATH="$software/diamond-linux64:$software/FastTree_v220:$software/mafft-7.525-with-extensions/bin:$software/famsa_v2.5.2:$PATH"

case "$method" in
    broccoli)
        source_dir="$tools/broccoli-v1.2"
        [[ $(git -C "$source_dir" rev-parse HEAD) == f5667d7d67d3ac0b13033dbcb07e67134fa765d4 ]]
        cmd=("$tools/broccoli-venv/bin/python" "$source_dir/broccoli.py"
            -dir "$output/input" -ext .fa -threads "$threads" -steps 1,2,3
            -path_diamond "$software/diamond-linux64/diamond"
            -path_fasttree "$software/FastTree_v220/FastTree")
        ;;
    orthofinder2-dendroblast)
        source_dir="$tools/orthofinder-2.5.5"
        [[ $(git -C "$source_dir" rev-parse HEAD) == c85ab1df311fb4fe8d11c613382ad8914de8d896 ]]
        cmd=("$tools/broccoli-venv/bin/python" "$source_dir/orthofinder.py"
            -f "$output/input" -M dendroblast -S diamond -t "$threads" -a "$threads" -n matched)
        ;;
    *)
        echo "Unsupported method: $method" >&2
        exit 2
        ;;
esac

# Never let methods write into the reference directory or a previous run.
mkdir "$output"
cd "$output"
mkdir input
cp "$benchmark"/Input/*.fa input/
sha256sum input/*.fa > input.sha256
git -C "$source_dir" rev-parse HEAD > source.commit
"${cmd[0]}" -m pip freeze > python-dependencies.txt
printf '%q ' "${cmd[@]}" > command.txt
printf '\n' >> command.txt
/usr/bin/time -v -o time.txt "${cmd[@]}" > native.log 2>&1

case "$method" in
    broccoli)
        groups=dir_step3/orthologous_groups.txt
        test -s "$groups"
        awk '/^#/ { next } { sub(/\t/, ": "); print }' "$groups" > orthogroups.txt
        ;;
    orthofinder2-dendroblast)
        groups=input/OrthoFinder/Results_matched/Orthogroups/Orthogroups.txt
        test -s "$groups"
        python3 "$script_dir/restore_orthofinder_ids.py" input "$groups" orthogroups.txt
        ;;
esac

# The official scorer assumes each protein belongs to at most one group.
awk '!/^#/ { for (i=2; i<=NF; i++) print $i }' orthogroups.txt |
    LC_ALL=C sort | uniq -d > overlapping_members.txt
if [[ -s overlapping_members.txt ]]; then
    printf 'Overlapping groups require a scoring policy; native outputs retained.\n' >&2
    exit 3
fi
python3 "$benchmark/benchmark.py" orthogroups.txt > orthobench_score.txt
