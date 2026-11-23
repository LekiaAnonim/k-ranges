import json
from pathlib import Path
from urllib.request import Request, urlopen

PROMETHEUS = "https://pr.omethe.us"
MECHANISMS = {"Burke H2": 9, "Glarborg 2018": 37, "GRI-Mech 3.0": 41}
LOCAL_FILES = {"GRI-Mech 3.0": Path("gri30.yaml")}
SOURCES = Path(__file__).resolve().parent / "results" / "core" / "sources"


def prometheus(path):
    """Return the reply of Prometheus to an API path."""
    with urlopen(Request(f"{PROMETHEUS}{path}", headers={"User-Agent": "k_ranges"}), timeout=120) as reply:
        return reply.read()


def source_file(name):
    """Return the Cantera file of a mechanism. The function uses a local file if there is one; otherwise it
    downloads the file from Prometheus one time and keeps it in results/core/sources."""
    if name in LOCAL_FILES:
        return LOCAL_FILES[name]
    path = SOURCES / f"{MECHANISMS[name]}_{name.replace(' ', '_')}.yaml"
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(prometheus(f"/kineticmodel/{MECHANISMS[name]}/download/cantera"))
    return path


def species_ids(name):
    """Return the Prometheus species ID of each species name of a mechanism."""
    names = json.loads(prometheus(f"/api/kineticmodel/{MECHANISMS[name]}/?fields=speciesname_set"))["speciesname_set"]
    return {s["name"]: s["species"] for s in names if s["species"]}

