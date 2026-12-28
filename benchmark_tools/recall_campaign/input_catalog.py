"""R1022. Extract portable source and transformation records for the study inputs."""
from pathlib import Path
from urllib.parse import urlsplit

from common import HERE, digest, read
from panel import rows
from report import table

PINS = {
    "orthobench_public_input_chain_20260929":
        "59bdedeea2e60ee81bd39b7124a5cc49ed54d77b3929d73eadc2831ae6a4cdbb",
    "qfo_corrected_staged_inventory_20260918":
        "c86c2d6337928938a5a682de0761cc0d293143a1fc5760fe39e5e0c8065e97ca",
    "qfo_corrected_staging_manifest_20260918":
        "07a890eb816944f946d46039559a6046c2a3664f033eaa0f30f35bb25b9c9ab8",
    "three_kingdoms_sources_20260918":
        "a79bf83e1ea28a9790e4597ea50a44d6409f4f36404a35e660d56a0b754fc1f3",
    "three_kingdoms_provider_reacquisition_20260928":
        "3dbd6b0e96322922005a560bc4bfda465ae0e3d81b4ec2db44b7bffef7554536",
    "ygob_validation_inputs_20260916":
        "70f8a7c2248500065325f8970663b48962dc20ef2499b23cc6ae0948a0f3a00d",
    "ygob_source_reacquisition_20260923":
        "bebb19a50071d2f69fad779920d913d3f0deffd884e1f7eae9153e5863eda617",
    "qfo_corrected_archive_comparison_20260917":
        "72cd351a835ee445a64388c2e292919d8d6b70b79afe48e6c2d696dde5f37ba6",
    "three_kingdoms_sonic_matched_assessment_21796":
        "aeddd422a5c733ac40bef0c4953a6bda12ab2a751baeeae9e9c28cac472e9653",
}
QFO = ("https://ftp.ebi.ac.uk/pub/databases/reference_proteomes/previous_releases/"
       "qfo_release-2020_04_with_updated_UP000008143/QfO_release_2020_04_with_updated_UP000008143.tar.gz")
OB = "872d6f30592ab5ff837224db16a514b3f2bb916a"


def receipt(name):
    path = HERE.parent / "results" / (name + ".json")
    if digest(path) != PINS[name]:
        raise ValueError("Changed receipt: " + name)
    return read(path)


def verified_sonic(sonic, files):
    # The receipt covers both sets of inputs and 66 pair results also ending in .fasta.
    for folder in ("three_kingdoms", "three_kingdoms_sonic_matched_v1"):
        inputs = [rec for rec in sonic["checked_records"]
                  if Path(rec["path"]).parts[-3:-1] == (folder, "input")]
        matches = {Path(r["path"]).name: r["sha256"] for r in inputs}
        if len(inputs) != len(files) or matches != files or not sonic["accuracy_admitted"]:
            raise ValueError("Not the matched-input run of SonicParanoid")
    data = {"study":"three", "configuration":"SonicParanoid"}
    evidence = []
    for name, field in (("R667_inventory", "sha256"), ("R827_scores", "prediction")):
        r, = [r for r in rows(HERE / (name + ".tsv")) if all(r[k]==v for k,v in data.items())]
        if r[field] != sonic["normalized"]["sha256"]:
            raise ValueError("Different prediction")
        evidence.append(r[field])
    c = sonic["counts"]
    for k, count in (("tp", "true_positive_gene_pairs"), ("fp", "false_positive_gene_pairs"),
                     ("fn", "false_negative_gene_pairs")):
        if int(r[k]) != c[count]:
            raise ValueError("Different SonicParanoid counts")
    return dict(**data, files=len(inputs), normalized=evidence[0], tp=r["tp"], fp=r["fp"], fn=r["fn"])


def catalog():
    sources, staged = [], []
    def add(study, url, record, status):
        name = Path(urlsplit(url).path).name
        sources.append(dict(study=study, name=name, url=url, status=status,
                            bytes=record["bytes"], sha256=record["sha256"]))
        return name

    def fasta(study, name, accession, source, operation, record):
        staged.append(dict(study=study, filename=name, identifier=accession, source=source,
                           operation=operation, bytes=record["bytes"], sha256=record["sha256"]))

    ob = receipt("orthobench_public_input_chain_20260929")
    if (not ob["ordered_input_identities_equal"] or ob["acquisition"]["upstream_revision"] != OB
            or ob["acquisition"]["upstream_url"] != "https://github.com/davidemms/Open_Orthobench.git"):
        raise ValueError("OrthoBench provenance")
    for row in ob["acquisition"]["files"]:
        key = row["relative_path"]
        if not key.startswith("BENCHMARKS/Input/"):
            continue
        name = add("ob", f"https://raw.githubusercontent.com/davidemms/Open_Orthobench/{OB}/{key}",
                   row, "git_commit")
        fasta("ob", name, name.split(".")[0], name, "unchanged", row)

    q = receipt("qfo_corrected_staging_manifest_20260918")
    one, other = (q["sources"][k] for k in (0,4))
    if one != other or q["inputs_normalized"] or Path(one["path"]).name != Path(QFO).name:
        raise ValueError("QfO release")
    name = add("qfo", QFO, one, "corrected_archive")
    qat = receipt("qfo_corrected_archive_comparison_20260917")["canonical_files"]
    official = receipt("qfo_corrected_staged_inventory_20260918")
    checked = {Path(r["path"]).name: r["sha256"] for r in q["input_fastas"]}
    for item in official["files"]:
        rec = item["file"]
        key = Path(rec["path"]).name
        raw = qat[key]
        if (raw["sha256"] != rec["sha256"] or checked[key] != rec["sha256"]
                or raw["bytes"] != rec["bytes"] or raw["sequences"] != item["sequences"]):
            raise ValueError(f"Mismatch for {key}")
        fasta("qfo", key, item["reference_species"], name, raw["archive_member"], rec)

    three = receipt("three_kingdoms_sources_20260918")
    provider = receipt("three_kingdoms_provider_reacquisition_20260928")
    for item in three["inputs"]:
        code = item["code"]
        fresh, = [a for a in provider["rows"] if a["code"] == code]
        if fresh["source_url"] != item["source_url"]:
            raise ValueError("Changed provider")
        compressed = item["files"]["compressed"]
        if item["moving_release_url"]:
            if fresh["status"] != "unresolved_moving_release" or code != "Xeno":
                raise ValueError("Moving provider")
            status = "historical_copy_required"
        else:
            fetch = fresh["fresh_download"]
            if (fresh["status"] != "matched" or not fetch["exact_retained_bytes"]
                    or fetch["file"]["sha256"] != compressed["sha256"]):
                raise ValueError("Provider file changed")
            status = "versioned_match"
        source = add("three", item["source_url"], compressed, status)
        action = "gzip"
        if not item["raw_staged_byte_match"]:
            delta = item["sequence_changes"]
            if (code != "Dani" or len(delta) != 7 or sum(r["raw_stop_markers"] for r in delta) != 29
                    or any(not r["exactly_explained_by_removing_stop_markers"]
                           or r["in_scored_reference"] for r in delta)):
                raise ValueError("Unexpected edit")
            action += "_remove_stops"
        fasta("three", code+".fasta", item["species"], source, action, item["files"]["staged"])
    sonic = verified_sonic(receipt("three_kingdoms_sonic_matched_assessment_21796"),
                           {r["filename"]:r["sha256"] for r in staged if r["study"]=="three"})

    for row in receipt("ygob_source_reacquisition_20260923")["files"]:
        if row["status"]!="verified" or row["expected_sha256"]!=row["sha256"]:
            raise ValueError("YGOB provider")
        add("ygob", row["url"], dict(bytes=row["downloaded_bytes"], sha256=row["sha256"]), "v7_match")
    for row in receipt("ygob_validation_inputs_20260916")["inputs"]:
        p = Path(row["path"])
        fasta("ygob", p.name, p.stem, "AA.fsa", "v7_pillars", row)

    expected = {(r["dataset"],r["filename"]):r["sha256"] for r in rows(HERE/"R696_inputs.tsv")
                if r["dataset"] not in ("ob4", "ob8")}
    if (len(sources)!=28 or len({r["name"] for r in sources})!=28 or len(staged)!=118
            or len(expected)!=118 or {(r["study"],r["filename"]):r["sha256"] for r in staged}!=expected):
        raise ValueError("Source or staged coverage")
    return sources, staged, sonic


def run():
    sources, staged, sonic = catalog()
    table(HERE/"R1022_downloads.tsv", sources)
    table(HERE/"R1022_files.tsv", staged)
    table(HERE/"R1022_comparator.tsv", [sonic])


if __name__ == "__main__":
    run()
