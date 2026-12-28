"""R958 check the alternate rule on exactly the same input and output as R946."""
from common import HERE
from endpoint_tables import keyed
from report import table
from repeat_summary import result
from validation_register import records


def matched(base,other):
    a,b = (keyed(rows,"sample","block","implementation") for rows in (base,other))
    if len(a)!=20 or a.keys()!=b.keys():
        raise ValueError("Different comparison")
    fields = ("position","genes","primary","secondary","ranked","inputs","ranks")
    for k in a:
        if any(a[k][f]!=b[k][f] for f in fields):
            raise ValueError(("Changed input or result",k))


def run():
    matched(records("R946_runs"),records("R957_runs"))
    table(HERE/"R958_effects.tsv",list(result("R957")))


if __name__=="__main__":
    run()
