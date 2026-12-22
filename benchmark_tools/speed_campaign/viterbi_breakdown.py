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
    wide = "hmm_viterbi_batch64(" in code
    width = 64 if wide else 32
    if wide:
        retry = "scores[l] = result[l] < INT8_MAX ?"
        if code.count(retry) != 1:
            raise ValueError("Retry layout changed")
        code = "double byte_retries, byte_replans;\n" + code.replace(
            retry, "byte_retries += result[l] == INT8_MAX;\n" + retry)
        replan = "if (!hmm_viterbi_batch64("
        if replan in code:
            marker = "plan_batches(pairs + 2*g, target_lengths, run_end-g, band_width,\n"
            if code.count(marker) != 1:
                raise ValueError("Replan layout changed")
            code = code.replace(marker, "byte_replans++;\n" + marker)
    batch = "int width = count > 32 ?" if wide else "if (!hmm_viterbi_batch32(emit"
    probes = [
        ("int32_t g = run_start;", "double start_cpu = now();"),
        (batch, "double started = now();"),
        ("g += count;", f"""
            if (count < 1 || count > {width}) abort();
            time_by_width[count] += now() - started;
            pairs_by_width[count] += count;
            if (tlens[0] != tlens[count-1]) heterogeneous[count]++;
            calls[count]++;
        """),
        ("if (g < run_end) {", f"""
            time_by_width[0] += now() - start_cpu;
            pairs_by_width[0] += g - run_start;
            pairs_by_width[{width+1}] += run_end - g;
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
    body = body.replace(end, f"""
                time_by_width[{width+1}] += now() - start_cpu;
""" + end)
    return head + f"\n#define BINS {width+2}\n" + """
#include <time.h>
double time_by_width[BINS], pairs_by_width[BINS], calls[BINS], heterogeneous[BINS];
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
    width = probe.hmm_multipair_width()
    if width not in (32, 64):
        raise RuntimeError("Requires the 32- or 64-lane backend")
    retries = ctypes.c_double.in_dll(probe, "byte_retries") if width == 64 else ctypes.c_double()
    replans = ctypes.c_double.in_dll(probe, "byte_replans") if width == 64 else ctypes.c_double()
    stats = {name:(ctypes.c_double*(width+2)).in_dll(probe, name)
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
            retries.value = replans.value = 0
            for buf in stats.values():
                buf[:] = [0]*(width+2)
            actual, measured = score(probe.batch_hmm_viterbi_multipair_avx2_c, data,64)
            np.testing.assert_array_equal(actual, expected)
            pairs = stats["pairs_by_width"]
            if pairs[0]+pairs[-1] != len(actual) or retries.value > sum(pairs[33:-1]):
                raise ValueError("Incomplete counts")
            print(json.dumps(dict(query=first, size=size, baseline=baseline, measured=measured,
                                  width=width, byte_retries=int(retries.value), byte_replans=int(replans.value),
                                  **{k:list(v) for k,v in stats.items()})),flush=True)


if __name__ == "__main__":
    main()
