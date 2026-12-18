import os
import sys
from collections import defaultdict
from flask import Flask, current_app
from flask import (
    request,
    jsonify,
    render_template,
    url_for,
    redirect,
    flash,
    make_response,
)
from flask_sqlalchemy import SQLAlchemy
from app.models import db, Panel, TranscriptModels
import gzip
from functools import lru_cache
from config import Config


@lru_cache(maxsize=4)
def _read_gene_synonyms_cached(gene_synonyms_file: str, mtime: float) -> dict:
    gene_synonyms_dict = {}
    with gzip.open(gene_synonyms_file, "rt") as f:
        for line in f:
            tmp = line.rstrip("\n").split("\t")
            if len(tmp) > 1:
                gene_synonyms_dict[tmp[1]] = tmp[0]
    return gene_synonyms_dict


def read_gene_synonyms(gene_synonyms_file: str) -> dict:
    """Return {synonym: official_symbol}. Cached until the file changes."""
    return _read_gene_synonyms_cached(
        gene_synonyms_file, os.path.getmtime(gene_synonyms_file)
    )


_TRANSCRIPT_INDEX = {"key": None, "data": None}


def _gene_db_path():
    uri = current_app.config["SQLALCHEMY_BINDS"]["gene_panels"]
    return uri.replace("sqlite:///", "", 1)


def get_transcript_index():
    """
    In-memory index of TRANSCRIPT_MODELS (about 100k rows, one scan):
      by_symbol: {gene symbol: [(symbol, enst, refseq, mane_select, mane_plus), ...]}
      by_enst:   {enst id: row with all columns}
    Rebuilt only when the database file changes.
    """
    path = _gene_db_path()
    key = (path, os.path.getmtime(path))
    if _TRANSCRIPT_INDEX["key"] == key:
        return _TRANSCRIPT_INDEX["data"]
    by_symbol = defaultdict(list)
    by_enst = {}
    rows = db.session.query(
        TranscriptModels.Gene_symbol,
        TranscriptModels.Enst_id,
        TranscriptModels.Refseq_cds_complete,
        TranscriptModels.Mane_select,
        TranscriptModels.Mane_plus_clinical,
        TranscriptModels.Lrg_id,
        TranscriptModels.Lrg_transcript,
    ).all()
    for row in rows:
        by_symbol[row[0]].append(row[:5])
        if row[1] and row[1] not in by_enst:
            by_enst[row[1]] = row
    data = {"by_symbol": by_symbol, "by_enst": by_enst}
    _TRANSCRIPT_INDEX["key"], _TRANSCRIPT_INDEX["data"] = key, data
    return data


def _strip_version(identifier: str) -> str:
    return identifier.split(".")[0]


def _isoform_matches(isoform: str, known_ids) -> bool:
    """Exact match; a version-less input also matches any version."""
    if isoform in known_ids:
        return True
    if "." not in isoform:
        return any(_strip_version(k) == isoform for k in known_ids)
    return False


def validate_gene_isoforms(gene_list):
    """
    Given a list of genes and isoforms in the following format:
        GENE1;ISOFORM1
        GENE1;ISOFORM2
    Validate that each gene-isoform pair is correct.
    """
    input_genes_isoforms = defaultdict(list)
    for row in gene_list:
        tmp = [x.strip() for x in row.split(";")]
        gene = tmp[0]
        if not gene:
            continue
        isoforms = input_genes_isoforms[gene]
        for isoform in tmp[1:]:
            if isoform and isoform not in isoforms:
                isoforms.append(isoform)

    errors_dict = {"genes": [], "isoforms": []}
    if not input_genes_isoforms:
        return input_genes_isoforms, errors_dict

    transcripts_by_symbol = get_transcript_index()["by_symbol"]

    # Genes with no hit may be synonyms: retry with the official symbol
    resolved = {}
    missing = [g for g in input_genes_isoforms if g not in transcripts_by_symbol]
    if missing:
        synonyms = read_gene_synonyms(Config.GENE_SYNONYMS)
        for gene in missing:
            if gene in synonyms:
                resolved[gene] = synonyms[gene]

    for gene, isoforms in input_genes_isoforms.items():
        rows = transcripts_by_symbol.get(gene) or transcripts_by_symbol.get(
            resolved.get(gene), []
        )
        if not rows:
            # Unknown gene: kept lenient as before (not reported as an error)
            continue
        known_ids = {x for row in rows for x in row[1:] if x}
        for isoform in isoforms:
            if not _isoform_matches(isoform, known_ids):
                errors_dict["isoforms"].append(isoform)
    return input_genes_isoforms, errors_dict


def validate_gene_isoforms2(gene_list):
    """
    Deprecated
    """
    # The first step is to iterate throught the gene list and populate
    # the following dict with gene symbols as keys and a list of isoforms as values
    input_genes_isoforms = defaultdict(dict)
    for gene in gene_list:
        # Each row is expected to be formatted as GENE1;ISOFORM1(optional);ISOFORM2(optional)
        tmp = gene.split(";")
        if len(tmp) > 1:
            gene = tmp[0]
            isoform = tmp[1]
            if not gene in input_genes_isoforms:
                input_genes_isoforms[gene] = []
                input_genes_isoforms[gene].append(isoform)
        else:
            if not gene in input_genes_isoforms:
                input_genes_isoforms[gene] = []

    # Join gene names in a string separated by comma
    genes_str = ",".join(input_genes_isoforms.keys())

    # Now request for gene isoform availability using ensembl's biomart
    client = BiomartClient(species="hsapiens_gene_ensembl", genome_version="hg19")
    biomart_data = client.query_gene_name(genes_str)

    # Errors may arise when a gene or an isoform are not found (e.g. due to a type)
    # We will report errors by categories: genes and isoforms.
    errors_dict = {"genes": [], "isoforms": []}
    for gene in input_genes_isoforms:
        if gene not in biomart_data:
            errors_dict["genes"].append(gene)
            continue

        # Get all ENST and RefSeq id's that are associated with the input gene
        enst_list = []
        refseq_list = []
        for item in biomart_data[gene]:
            refseq_list.append(item["refseq_id"])
            enst_list.append(item["enst_id"])
        for isoform in input_genes_isoforms[gene]:
            if not isoform in refseq_list and not isoform in enst_list:
                errors_dict["isoforms"].append(isoform)
    return input_genes_isoforms, errors_dict
