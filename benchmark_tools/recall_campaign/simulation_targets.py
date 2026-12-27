"""Bind portable test targets to the path-sensitive checksums of R147/R148."""
import simulate_check as sim
from report import table
from reserve_panel import HERE, REC, digest, read


def run():
    targets = []
    for phase in sim.PHASES:
        folder = REC / "simulation" / phase
        row, = sim.rows("confirmation_generation", phase)
        proof = folder / "verified.json"
        receipt = read(proof)
        labels, cases = sim.selection(folder, phase)
        if (digest(proof) != row["sha256"] or receipt["stage"] != phase or
                receipt["manifest"] != row["manifest"] or digest(folder / "manifest.json") != row["manifest"] or
                receipt["runner"] != digest(sim.recipe.__file__) or set(labels) != set(receipt["generation"])):
            raise ValueError("Changed original generation receipt")
        expected = [dict(item, truth_sha256=design["truth"]) for item, design in cases]
        if receipt["datasets"] != expected:
            raise ValueError("Unbound dataset")
        for item, design in cases:
            if digest(item["truth"]) != design["truth"]:
                raise ValueError("Changed original truth")
            targets.append(sim.case(folder, phase, item, design))
    table(HERE / "R714_cases.tsv", targets)
    for phase in sim.PHASES:
        sim.run(REC / "simulation" / phase, phase)


if __name__ == "__main__":
    run()
