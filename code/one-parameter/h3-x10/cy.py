"""Threefold for the drivers (only X10 is included in this folder).  Sets the engine geometry and returns
(name, data module, results directory results/)."""
import os, sys, importlib

HERE = os.path.dirname(os.path.abspath(__file__))
MODULES = {"X10": "x10data"}


def load(name=None):
    if name is None:
        args = [a for a in sys.argv[1:] if a in MODULES]
        name = args[0] if args else os.environ.get("CY", "X10")
    src = importlib.import_module(MODULES[name])
    import wc
    wc.set_cy(src.KAPPA, src.C2)
    out = os.path.join(HERE, "results")
    os.makedirs(out, exist_ok=True)
    return name, src, out
