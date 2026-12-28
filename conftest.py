"""Each variant imports local modules with the same names. Isolate their tests."""
import os

os.environ.setdefault("NUMBA_NUM_THREADS", "4")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
collect_ignore = ["continuous", "spring_z0", "tapered", "redwood_1500"]
