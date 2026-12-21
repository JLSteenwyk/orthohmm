"""Single-core CPU time and occupancy by SIMD run, including padding and tails."""
import argparse
import ctypes
import json
from pathlib import Path

import numpy as np

from kernel_trial import compile_kernel, score
from profile_cli import inputs, pin_cores
from viterbi_proteomes import assemble, subset, SpeciesSequences


def instrument(code):
    probes = [
        ("int32_t g = run_start;", "double start_cpu = now();"),
        ("if (!hmm_viterbi_batch32(emit", "double started = now();"),
        ("g += count;", """
            if (count < 1 || count > 32) abort();
            time_by_width[count] += now() - started;
            pairs_by_width[count] += count;
            if (tlens[0] != tlens[31]) heterogeneous[count]++;
            calls[count]++;
        """),
        ("if (g < run_end) {", """
            time_by_width[0] += now() - start_cpu;
            pairs_by_width[0] += g - run_start;
            pairs_by_width[33] += run_end - g;
            start_cpu = now();
        """),
    ]
    head, body = code.split("static void batch_hmm_viterbi_multipair_avx2_impl(")
    if "if (count == 1)" in body:
        probes.extend([
            ("if (count == 1)", "double isolated_start = now();"),
            ("g++;", """
                time_by_width[1] += now() - isolated_start;
                pairs_by_width[1]++;
                calls[1]++;
            """),
        ])
    for marker, addition in probes:
        if body.count(marker) != 1:
            raise ValueError("Source layout changed: " + marker)
        body = body.replace(marker, addition+"\n"+marker)
    end = "            }\n        }\n    }\n    free(run_starts);"
    if body.count(end) != 1:
        raise ValueError("Tail layout changed")
    body = body.replace(end, """
                time_by_width[33] += now() - start_cpu;
""" + end)
    return head + """
#include <time.h>
double time_by_width[34], pairs_by_width[34], calls[34], heterogeneous[34];
static double now(void) {
    struct timespec ts;
    clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}
static void batch_hmm_viterbi_multipair_avx2_impl(""" + body


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("archive","source","out"):
        p.add_argument(name, type=Path)
    p.add_argument("--count", type=int, default=480)
    args = p.parse_args()
    pin_cores(1)
    args.out.mkdir()
    src = args.out/"probe.c"
    src.write_text(instrument(args.source.read_text()))
    ref, _ = compile_kernel(args.source, args.out/"ref.so", [])
    probe, _ = compile_kernel(src, args.out/"probe.so", [])
    if probe.hmm_multipair_width() != 32:
        raise RuntimeError("Requires the 32-lane backend")
    stats = {name:(ctypes.c_double*34).in_dll(probe, name)
             for name in ("time_by_width","pairs_by_width","calls","heterogeneous")}
    for size in (3, 12):
        source, files = inputs(args.archive, size)
        a, b = sorted(files)[:2]
        for first, second in ((a,b),(b,a)):
            q = subset(SpeciesSequences.from_fasta(str(source/first),first),args.count)
            query = SpeciesSequences(first,q.ids,np.concatenate([q.get_sequence(i) for i in range(len(q.ids))]),
                                     q.lengths.cumsum(dtype=np.int64)-q.lengths,q.lengths)
            target = SpeciesSequences.from_fasta(str(source/second),second)
            data = assemble(query,target)
            expected, baseline = score(ref.batch_hmm_viterbi_multipair_avx2_c, data,64)
            for buf in stats.values():
                buf[:] = [0]*34
            actual, measured = score(probe.batch_hmm_viterbi_multipair_avx2_c, data,64)
            np.testing.assert_array_equal(actual, expected)
            if sum(stats["pairs_by_width"][::33]) != len(actual):
                raise ValueError("Incomplete counts")
            print(json.dumps(dict(query=first, size=size, baseline=baseline, measured=measured,
                                  **{k:list(v) for k,v in stats.items()})),flush=True)


if __name__ == "__main__":
    main()
