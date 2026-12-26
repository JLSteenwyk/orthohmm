"""R203: every residual component must have consistent evidence for its placement."""
import sys
from screen_parallel import Dataset,REC,run
import residual_votes


if __name__=="__main__":
    run(Dataset(sys.argv[1]),REC/"results"/sys.argv[2],residual_votes)
