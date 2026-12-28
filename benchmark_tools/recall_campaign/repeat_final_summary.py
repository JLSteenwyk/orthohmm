"""R987. Check the stable integer sort against both prior ranking comparisons."""
from common import HERE
from repeat_alternate_summary import matched
from repeat_summary import result
from report import table
from validation_register import records


def run():
    for earlier in ("R946", "R957"):
        matched(records(earlier+"_runs"), records("R986_runs"))
    table(HERE/"R987_effects.tsv", list(result("R986")))


if __name__=="__main__":
    run()
