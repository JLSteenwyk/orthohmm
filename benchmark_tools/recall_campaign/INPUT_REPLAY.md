# Reconstruct the protein inputs without redistributing the data

R696 already checked the inputs to individual runs. The test here
starts one step earlier. Can a reader with the source downloads
produce exactly these inputs without running the inference or
loading this machine's private manifests?

R1022: link all 118 protein files in the four biological panels
to fixed source records. Distinguish raw archives from staged
proteome hashes. Bind the matched SonicParanoid Three Kingdoms
input and prediction to R667 and R827. The older comparison had
a different Danio file and must not be used here. Use the 12
OrthoBench FASTAs at the documented Git revision, the corrected
QfO archive, the twelve retained Three Kingdoms downloads and the
three YGOB v7 files. Do not substitute an earlier QfO release.

R1023: rebuild all four inference inputs and both nested subsets in
an empty temporary directory on the same host. Use the existing
YGOB preparation code, and require the pillar reference as well as
the FASTAs. Require SHA-256 agreement with R696 for every file,
the species counts and protein totals, and the registered yeast
reference. Never rerun a method with altered inputs. Retain the
receipt, not another copy of the staged data. On the original
layout the compressed files, OrthoBench checkout inputs and YGOB
files stay untouched. Budget under 2 GiB transient storage,
one physical CPU and 8 GiB memory.

R1024: the historical Three Kingdoms file for Xenopus laevis
(UP000186698, 8355) is from a moving URL. This is not the QfO
correction for Xenopus tropicalis (UP000008143, 8364). Its
compressed size already differs in a 2026-12-28 header check.
Check the current public file separately, including decompressed
FASTA identity, without replacing the study input. Record the
release descriptor at retrieval, size, SHA-256 and header count.
A gzip timestamp and the local file's modification time alone
cannot identify the original release. Do not assign a date on that
basis. Neither a provider check nor a local reconstruction implies
permission to deposit raw data.

R1025: verify the link from sources to observed output hashes,
file counts, source status and nested input membership with only
compact receipts. Keep the moving URL visible. No data release,
changes to scores or new analysis of biological accuracy.
