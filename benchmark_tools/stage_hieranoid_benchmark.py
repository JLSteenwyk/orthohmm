"""Stage verified proteomes and a guide tree for a local Hieranoid 2 run."""

import argparse
import csv
import hashlib
import os
from pathlib import Path
import re

from Bio import Phylo


def write_guide(tree, target):
    taxa = {node.name for node in tree.get_terminals()}
    nodes = tree.get_nonterminals(order="preorder")
    last = len(nodes) - 1
    for index, node in enumerate(nodes):
        if len(node.clades) != 2:
            raise ValueError("Hieranoid requires a bifurcating guide tree")
        # Hieranoid appends the group number without a separator. Pad only
        # prefixes of other labels so e.g. Node6:111 and Node61:11 stay distinct.
        number = str(index).zfill(len(str(last))) if index * 10 <= last else str(index)
        node.name = "Root" if index == 0 else f"Node{number}"
        if node.name in taxa:
            raise ValueError(f"Guide-tree node label collides with a taxon: {node.name}")
        node.confidence = None
    Phylo.write(tree, target, "newick", format_branch_length="%1.12g")


def stage(inputs, hashes, tree_path, work):
    expected = {}
    for line in hashes.read_text().splitlines():
        digest, name = line.split()
        if Path(name).name != name or name in expected:
            raise ValueError(f"Invalid or duplicate proteome filename: {name}")
        expected[name] = digest
    files = sorted(p for p in inputs.iterdir() if p.suffix in (".fa", ".fasta"))
    if {p.name for p in files} != expected.keys():
        raise ValueError("FASTA filenames differ from the input manifest")
    taxa = {p.stem for p in files}
    tree = Phylo.read(tree_path, "newick")
    leaves = [node.name for node in tree.get_terminals()]
    if len(leaves) != len(taxa) or set(leaves) != taxa:
        raise ValueError("Guide-tree leaves and proteome names differ")
    write_guide(tree, work / "guide.nwk")

    # Use reversible IDs for legacy BLAST and Newick; copy residue lines verbatim.
    target = work / "input"
    target.mkdir()
    seen = set()
    index = 0
    with (work / "protein_ids.tsv").open("x", newline="") as mapping:
        writer = csv.writer(mapping, delimiter="\t", lineterminator="\n")
        writer.writerow(("staged_id", "species", "original_id"))
        for path in files:
            digest = hashlib.sha256()
            with path.open("rb") as source, (target / (path.stem + ".fa")).open("xb") as dest:
                for line in source:
                    digest.update(line)
                    if line.startswith(b">"):
                        identifier = line[1:].split()[0].decode("ascii")
                        key = (path.stem, identifier)
                        if key in seen:
                            raise ValueError(f"Duplicate protein ID in {path.name}: {identifier}")
                        seen.add(key)
                        index += 1
                        short = f"H{index:09d}"
                        writer.writerow((short, *key))
                        dest.write(f">{short}\n".encode("ascii"))
                    else:
                        dest.write(line)
            if digest.hexdigest() != expected[path.name]:
                raise ValueError(f"FASTA content differs from the input manifest: {path.name}")
    print(f"Verified {len(files)} proteomes and staged {index:,} sequences")


def search_workers(cpus, threads):
    # Changing the shard count changes the mini-databases for the second pass.
    if cpus < 1 or threads < 1 or cpus % threads:
        raise ValueError("BLAST threads must evenly divide the available CPUs")
    return cpus // threads


def configure(work):
    config = work / "native/lib/Configurations/Configuration.pm"
    text = config.read_text()
    cpus = int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))
    threads = int(os.environ.get("HIERANOID_BLAST_THREADS", "1"))
    workers = search_workers(cpus, threads)
    blast = "/blastall" if threads == 1 else f"/blastall -a {threads}"
    replacements = {
        "rootDirectory": '$ENV{HIERANOID_WORK} . "/native/"',
        "available_nodes": str(workers) if threads > 1 else '$ENV{SLURM_CPUS_PER_TASK} // 1',
        "computationMode": '"multi"',
        "sshCluster": '["localhost"]',
        "pathCluster": '$rootDirectory',
        "libCluster": '$rootDirectory . "lib/"',
        "speciesFilesDirectory": '$ENV{HIERANOID_WORK} . "/input/"',
        "treeFile": '$ENV{HIERANOID_WORK} . "/guide.nwk"',
        "muscle": '$ENV{HIERANOID_ENV} . "/bin/muscle"',
        "perl": '$ENV{HIERANOID_ENV} . "/bin/perl"',
        "blast": '$ENV{HIERANOID_BLAST} . "' + blast + '"',
        "formatdb": '$ENV{HIERANOID_BLAST} . "/formatdb"',
        "similaritySearchTool": '"blast"',
        "tempDir": '$ENV{HIERANOID_WORK} . "/tmp/"',
        "tmpDir": '$ENV{HIERANOID_WORK} . "/tmp/"',
    }
    for key, value in replacements.items():
        pattern = rf"(?m)^([ \t]*\${key}[ \t]*=[ \t]*)([^;]+);"
        text, count = re.subn(pattern, lambda match: match[1] + value + ";", text, count=1)
        if count != 1:
            raise ValueError(f"Cannot set Hieranoid configuration variable {key}")
    config.write_text(text)
    print(f"CPUs: {cpus}; Hieranoid workers: {workers}; BLAST threads per worker: {threads}")


def replace(path, old, new):
    text = path.read_text()
    if text.count(old) != 1:
        raise ValueError(f"Unexpected Hieranoid source in {path}")
    path.write_text(text.replace(old, new, 1))


def configure_parallel_search(work):
    path = work / "native/lib/Hieranoid/Comparison/OrthologySearch/SimilaritySearch.pm"
    # A .pin file can exist before formatdb finishes. Build each shared database
    # synchronously in the local master before it dispatches any BLAST workers.
    replace(path, "my @jobStarted_files;", r'''my @jobStarted_files;
        if ($self->configuration->similaritySearchTool eq 'blast') {
            my %prepared;
            for my $comparison (@comparison_order) {
                my $target = $comparisons_hash{$comparison}{rightDaughter};
                my $db = $target->fileInformation->sequenceSearchInputFile;
                next if $prepared{$db}++;
                system($self->configuration->formatdb, "-i", $db) == 0
                    or die "formatdb failed for $db: $?\n";
                for my $ext (qw(pin phr psq)) {
                    die "Missing BLAST index $db.$ext\n" unless -s "$db.$ext";
                }
                INFO("Prepared BLAST database $db");
            }
        }''')
    # The native worker can signal completion after a failed search.
    replace(path, "my @findResultFiles = `$findResultFiles_cmd`;", r'''my @findResultFiles = `$findResultFiles_cmd`;
            for my $worker (1 .. $self->configuration->available_nodes) {
                my $part = $comparisons_hash{$currentComparison}{outputFile} . ".job" . $worker;
                die "Missing or empty search output: $part\n" unless -s $part;
            }''')


def configure_long_alignment(work):
    base = work / "native/lib/Hieranoid"
    replace(base / "Comparison/Summarizer.pm", "my $alignment_ret = system($alignment_call);", r'''my $alignment_ret;
    # MUSCLE 3.8.31 produced invalid output on a group above 32767 residues.
    if (grep { !/^>/ && length($_) > 32767 } split(/\n/, $current_sequences)) {
        $alignment_ret = system($ENV{HIERANOID_PYTHON}, $ENV{HIERANOID_LONG_ALIGNER},
                                $seq_in_file, $alignment_tmp_file);
        die "Long-group alignment failed: $alignment_ret\n" if $alignment_ret != 0;
    } else {
        $alignment_ret = system($alignment_call);
    }''')
    replace(base / "Comparison.pm", "$self->summarizer->summarizeInformation($self->nodeObject,$jobNumber);",
            r'''eval { $self->summarizer->summarizeInformation($self->nodeObject,$jobNumber); 1 } or do {
                my $error = $@ || "Unknown summarization error";
                if ($jobNumber && $type_of_analysis eq 'summarize') {
                    my $failed = $self->nodeObject->fileInformation->outputDirectory
                               . "/process_prepareAnalysis_failed.$jobNumber";
                    open(my $fh, '>', $failed) or die "Cannot record worker failure: $!";
                    print {$fh} $error;
                    close($fh);
                }
                die $error;
        };''')
    replace(base / "Comparison/Summarizer.pm", "my $currentFile = $jobFinished_files[$i];",
            r'''my $currentFile = $jobFinished_files[$i];
                (my $failed = $currentFile) =~ s/process_prepareAnalysis_finished\./process_prepareAnalysis_failed./;
                die "Consensus worker failed: $failed\n" if -e $failed;''')


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("hashes", type=Path)
    parser.add_argument("tree", type=Path)
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    stage(args.input, args.hashes, args.tree, args.work)
    configure(args.work)
    configure_parallel_search(args.work)
    if os.environ.get("HIERANOID_MAFFT"):
        configure_long_alignment(args.work)
