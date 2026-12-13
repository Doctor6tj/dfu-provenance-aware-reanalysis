"""Extract versioned dependencies from a local Git clone. No network or checkout."""
import csv, hashlib, subprocess, sys
from pathlib import Path
commit = "ff9d28fb9610a0995c05d3fc8592d7de17e85fd7"
base = Path(__file__).resolve().parents[1]
if len(sys.argv) != 3:
    raise SystemExit("Usage: python code/prepare_sources.py LOCAL_CLONE NEW_DIRECTORY")
clone, destination = [Path(x).resolve() for x in sys.argv[1:]]
def git(*args):
    return subprocess.check_output(["git", "-C", str(clone), *args])
def digest(content):
    return hashlib.sha256(content).hexdigest()
paths = {digest(p): p.decode("utf-8") for p in git("ls-tree", "-rz", "--name-only", commit).split(b"\0") if p}
with (base / "data/archive_inputs.csv").open(encoding="utf-8") as source:
    inventory = list(csv.DictReader(source))
destination.mkdir(parents=True, exist_ok=False)
for record in inventory:
    name = paths[record["git_path_sha256"]]
    target = (destination / name).resolve()
    if destination not in target.parents:
        raise ValueError(name)
    blob = git("show", commit + ":" + name)
    if digest(blob) != record["sha256"]:
        # Some versioned inputs were originally exported with CRLF line endings.
        # Accept that representation only when the expected digest matches.
        win_blob = blob.replace(b"\r\n", b"\n").replace(b"\n", b"\r\n")
        if digest(win_blob) != record["sha256"]:
            raise ValueError("Digest mismatch for " + name)
        blob = win_blob
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_bytes(blob)
print(len(inventory), "versioned dependencies verified and extracted")


