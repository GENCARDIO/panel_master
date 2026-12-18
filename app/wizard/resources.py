"""
Annotation resources (GENCODE, MANE, LRG, gene synonyms, transcript models)
and the record of which versions each panel was annotated with.

`resource_versions(genome_version)` describes the files the app would use right
now. It is stored with a panel when it is annotated (`record_panel_resources`),
both in the PANELS table (Resources_json) and as `resources.json` in the panel
folder, so the provenance travels with the panel data.
"""
import hashlib
import json
import os
import re
import sqlite3
from datetime import datetime, timezone
from functools import lru_cache

from flask import current_app
from sqlalchemy import inspect, text

SCHEMA_VERSION = 1
PANEL_RESOURCES_FILE = "resources.json"

# Human-readable names, in display order
RESOURCE_LABELS = {
    "gencode": "GENCODE",
    "mane": "MANE",
    "transcript_models": "Models de transcrits (RefSeq)",
    "lrg": "LRG",
    "gene_synonyms": "Sinònims de gens (HGNC)",
}


# --------------------------------------------------------------------------- #
# Describing the resource files
# --------------------------------------------------------------------------- #
@lru_cache(maxsize=64)
def _md5(path, mtime, size):
    digest = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _file_info(path, version):
    info = {"version": version, "file": os.path.basename(path) if path else None}
    if path and os.path.isfile(path):
        st = os.stat(path)
        info["md5"] = _md5(path, st.st_mtime, st.st_size)
        info["modified"] = datetime.fromtimestamp(st.st_mtime, timezone.utc).strftime(
            "%Y-%m-%d"
        )
    else:
        info["missing"] = True
    return info


def _match(pattern, value, default="."):
    m = re.search(pattern, value or "")
    return m.group(1) if m else default


def _genes_db_path():
    uri = current_app.config["SQLALCHEMY_BINDS"]["gene_panels"]
    return uri.replace("sqlite:///", "", 1)


def _transcript_models_release():
    """Latest row of the RELEASES table of genes.db (sources of TRANSCRIPT_MODELS)."""
    path = _genes_db_path()
    release = {"file": os.path.basename(path)}
    try:
        con = sqlite3.connect("file:{}?mode=ro".format(path), uri=True)
        try:
            row = con.execute(
                "SELECT DATE, GENCODE, REFSEQ, MANE, LRG FROM RELEASES ORDER BY ID DESC LIMIT 1"
            ).fetchone()
        finally:
            con.close()
    except sqlite3.Error:
        row = None
    if row:
        date, gencode, refseq, mane, lrg = row
        release.update(
            {
                "version": refseq or ".",
                "built": date,
                "sources": {"gencode": gencode, "refseq": refseq, "mane": mane, "lrg": lrg},
            }
        )
    else:
        release["version"] = "."
    if os.path.isfile(path):
        release["modified"] = datetime.fromtimestamp(
            os.path.getmtime(path), timezone.utc
        ).strftime("%Y-%m-%d")
    return release


def resource_paths(genome_version):
    cfg = current_app.config
    hg38 = genome_version == "GRCh38/hg38"
    return {
        "gencode": cfg["GENCODE_ALL_FEATURES_HG38" if hg38 else "GENCODE_ALL_FEATURES_HG19"],
        "mane": cfg["MANE_GRCH38" if hg38 else "MANE_GRCH37"],
        "lrg": cfg["LRG_TRANSCRIPTS"],
        "gene_synonyms": cfg["GENE_SYNONYMS"],
    }


def resource_versions(genome_version):
    """Versions of the resources used to annotate a panel on `genome_version` now."""
    paths = resource_paths(genome_version)
    resources = {
        "gencode": _file_info(
            paths["gencode"], _match(r"gencode\.(v\w+)\.annotation", paths["gencode"])
        ),
        "mane": _file_info(paths["mane"], _match(r"\.(v[\d.]+?)\.\w+_genomic", paths["mane"])),
        "transcript_models": _transcript_models_release(),
        "lrg": _file_info(paths["lrg"], _match(r"/LRG/([\d.]+)/", paths["lrg"])),
        "gene_synonyms": _file_info(
            paths["gene_synonyms"], _match(r"_(\d{8})", paths["gene_synonyms"])
        ),
    }
    return {
        "schema": SCHEMA_VERSION,
        "genome_version": genome_version,
        "resources": resources,
    }


# --------------------------------------------------------------------------- #
# Per-panel provenance
# --------------------------------------------------------------------------- #
def _panel_dir(panel):
    return os.path.join(current_app.config["WORKING_DIRECTORY"], panel.Panel_id)


def _store(panel, record):
    panel.Resources_json = json.dumps(record)
    panel_dir = _panel_dir(panel)
    if os.path.isdir(panel_dir):
        with open(os.path.join(panel_dir, PANEL_RESOURCES_FILE), "w") as fh:
            fh.write(json.dumps(record, indent=2))


def record_panel_resources(panel, genome_version):
    """Store the resource versions used by an annotation that has just run."""
    record = resource_versions(genome_version)
    record["annotated_at"] = datetime.now().strftime("%d/%m/%Y %H:%M:%S")
    record["source"] = "recorded"
    _store(panel, record)
    return record


def panel_resources(panel):
    """The stored provenance of a panel, or None if it has none."""
    if not getattr(panel, "Resources_json", None):
        return None
    try:
        return json.loads(panel.Resources_json)
    except ValueError:
        return None


def compare_with_current(record):
    """
    Per resource: the panel's version, the current one and whether they differ.
    Differences are detected by checksum when both are known, else by version.
    """
    if not record or not record.get("resources"):
        return []
    if not record.get("genome_version"):
        return []
    current = resource_versions(record.get("genome_version"))["resources"]
    rows = []
    for key, label in RESOURCE_LABELS.items():
        used = record["resources"].get(key) or {}
        now = current.get(key) or {}
        if used.get("unknown"):
            changed = None
        elif used.get("md5") and now.get("md5"):
            changed = used["md5"] != now["md5"]
        else:
            changed = used.get("version") != now.get("version")
        rows.append(
            {
                "key": key,
                "label": label,
                "used": used.get("version") or ".",
                "used_file": used.get("file"),
                "current": now.get("version") or ".",
                "changed": changed,
            }
        )
    return rows


# --------------------------------------------------------------------------- #
# Schema migration and backfill (run once at start-up, idempotent)
# --------------------------------------------------------------------------- #
def _annotation_time(panel):
    """When the panel was last annotated: mtime of its features JSON."""
    if not panel.Features_json:
        return None
    path = os.path.join(_panel_dir(panel), os.path.basename(panel.Features_json))
    return os.path.getmtime(path) if os.path.isfile(path) else None


def _file_time(key, genome_version):
    path = _genes_db_path() if key == "transcript_models" else resource_paths(genome_version).get(key)
    return os.path.getmtime(path) if path and os.path.isfile(path) else None


def infer_panel_resources(panel):
    """
    Best guess for a panel annotated before provenance was recorded: a resource
    counts as used only if its current file is older than the annotation;
    otherwise it is marked unknown.
    """
    annotated = _annotation_time(panel)
    current = resource_versions(panel.Genome_version)
    resources = {}
    for key, info in current["resources"].items():
        file_time = _file_time(key, panel.Genome_version)
        if file_time is not None and annotated >= file_time:
            resources[key] = info
        else:
            resources[key] = {"version": ".", "unknown": True}
    known = sum(1 for r in resources.values() if not r.get("unknown"))
    current["resources"] = resources
    current["source"] = "inferred" if known else "unknown"
    current["annotated_at"] = datetime.fromtimestamp(annotated).strftime("%d/%m/%Y %H:%M:%S")
    return current


def ensure_schema_and_backfill(db, Panel):
    """
    Add PANELS.RESOURCES_JSON if missing, then give every annotated panel with
    no provenance an inferred record (see infer_panel_resources). Records made
    at annotation time ("recorded") are never touched.
    """
    engine = db.engine
    columns = {c["name"].lower() for c in inspect(engine).get_columns("PANELS")}
    if "resources_json" not in columns:
        with engine.begin() as con:
            con.execute(text("ALTER TABLE PANELS ADD COLUMN RESOURCES_JSON VARCHAR"))

    changed = False
    for panel in Panel.query.filter(Panel.Resources_json.is_(None)).all():
        if _annotation_time(panel) is None:
            continue
        if panel.Genome_version not in ("GRCh37/hg19", "GRCh38/hg38"):
            continue
        _store(panel, infer_panel_resources(panel))
        changed = True
    if changed:
        db.session.commit()
