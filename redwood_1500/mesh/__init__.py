"""Public mesh API with output routing independent of the numerical model."""
from pathlib import Path

_study = Path(__file__).resolve().parents[1]
__path__.append(str(_study.parent))
from .output_paths import load_reader, results_for

_reader = load_reader(_study, __name__)
from ._reader import HERE, ROOT, REFINED, CORNERS, Mesh, read, parents, require

RESULTS = _reader.RESULTS = results_for("redwood_1500", REFINED, create=True)
