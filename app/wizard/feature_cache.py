"""
Compact copies of a panel's gene/transcript structure for the isoform
selection page.

The full ``*.genes.transcripts.json`` of an exome can reach several hundred
MB, almost all of it exon coordinates that are only needed when the user
opens the viewer of one transcript. Three side files are derived from it:

* ``*.light.json.gz``  same structure without exons (what the page loads)
* ``*.exons.jsonl``    one full gene per line (with exons)
* ``*.exons.idx.json`` {gene_name: [byte offset, byte length]} into the above

They are written when a panel is annotated and rebuilt on demand for panels
annotated before they existed or whose features file changed.
"""
import gzip
import json
import os
import threading
from functools import lru_cache

_build_lock = threading.Lock()


def _paths(features_json):
    base = features_json[:-5] if features_json.endswith(".json") else features_json
    return (
        base + ".light.json.gz",
        base + ".exons.jsonl",
        base + ".exons.idx.json",
    )


def write_feature_caches(features_json, structure):
    """Write the three side files from an in-memory {"genes": [...]} dict."""
    light_path, exons_path, idx_path = _paths(features_json)
    idx = {}
    light = {"genes": []}
    with open(exons_path + ".tmp", "wb") as f:
        for gene in structure["genes"]:
            line = json.dumps(gene).encode("utf-8") + b"\n"
            idx[gene["gene_name"]] = [f.tell(), len(line)]
            f.write(line)
            light_gene = {k: v for k, v in gene.items() if k != "transcripts"}
            light_gene["transcripts"] = {
                tid: {k: v for k, v in t.items() if k != "exons"}
                for tid, t in gene["transcripts"].items()
            }
            light["genes"].append(light_gene)
    with open(idx_path + ".tmp", "w") as f:
        f.write(json.dumps(idx))
    with gzip.open(light_path + ".tmp", "wt", compresslevel=4) as f:
        f.write(json.dumps(light, separators=(",", ":")))
    # The light file goes last: its presence marks a complete set.
    os.replace(exons_path + ".tmp", exons_path)
    os.replace(idx_path + ".tmp", idx_path)
    os.replace(light_path + ".tmp", light_path)
    _read_index.cache_clear()


def ensure_feature_caches(features_json):
    """Return the side file paths, (re)building them if missing or stale."""
    paths = _paths(features_json)
    source_mtime = os.path.getmtime(features_json)
    if all(os.path.exists(p) and os.path.getmtime(p) >= source_mtime for p in paths):
        return paths
    with _build_lock:
        if not all(
            os.path.exists(p) and os.path.getmtime(p) >= source_mtime for p in paths
        ):
            with open(features_json) as jf:
                write_feature_caches(features_json, json.load(jf))
    return paths


def load_light_features(features_json):
    """Parsed light structure ({"genes": [...]} without exons)."""
    light_path = ensure_feature_caches(features_json)[0]
    with gzip.open(light_path, "rt") as f:
        return json.load(f)


@lru_cache(maxsize=8)
def _read_index(idx_path, mtime):
    with open(idx_path) as f:
        return json.load(f)


def read_transcript(features_json, gene_name, transcript_id):
    """Full transcript dict (with exons), or None when not found."""
    _, exons_path, idx_path = ensure_feature_caches(features_json)
    idx = _read_index(idx_path, os.path.getmtime(idx_path))
    if gene_name not in idx:
        return None
    offset, length = idx[gene_name]
    with open(exons_path, "rb") as f:
        f.seek(offset)
        gene = json.loads(f.read(length))
    return gene["transcripts"].get(transcript_id)
