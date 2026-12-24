import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "src"))
collect_ignore = ["test_noria_legacy.py"]        # a script, not a pytest suite; run it by hand
