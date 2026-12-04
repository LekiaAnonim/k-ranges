import json
from pathlib import Path
from urllib.request import Request, urlopen

from minimal import job

PROMETHEUS = "https://pr.omethe.us"
MECHANISMS = {name: source["prometheus"] for name, source in job.JOB["mechanisms"].items()}     # name -> Prometheus ID
# a local file relative to k_ranges when it is there, else a file that comes with Cantera (for example gri30.yaml)
LOCAL_FILES = {name: (job.path_of(source["file"]) if job.path_of(source["file"]).exists() else Path(source["file"]))
               for name, source in job.JOB["mechanisms"].items() if "file" in source}
SOURCES = job.RESULTS / "core" / "sources"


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
