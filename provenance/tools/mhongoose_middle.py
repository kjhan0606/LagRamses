"""Exploratory intermediate weighting at the three frozen apertures."""
from pathlib import Path
import sys
from mhongoose_deep import main

if __name__=='__main__':
    main(Path(sys.argv[1]),Path(sys.argv[2]),configs=('r05_t00',))
