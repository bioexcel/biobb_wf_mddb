import sys
import numpy as np
if not hasattr(np, "int"):
    np.int = int
from fatslimlib import main
sys.exit(main(sys.argv[1:]))
