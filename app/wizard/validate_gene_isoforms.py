import os
import sys
from collections import defaultdict
from flask import Flask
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
from app.models import Panel, TranscriptModels
import gzip
from config import Config


def read_gene_synonyms(gene_synonyms_file: str) -> dict:
    """ """
    gene_synonyms_dict = {}
    with gzip.open(gene_synonyms_file, "rt") as f:
        for line in f:
            line = line.rstrip("\n")
            tmp = line.split("\t")
            gene_name = tmp[0]

            if len(tmp) > 1:
                synonym = tmp[1]
                gene_synonyms_dict[synonym] = gene_name
    f.close()
    return gene_synonyms_dict


def validate_gene_isoforms(gene_list):
    """
    Given a list of genes and isoforms in the following format:
        GENE1;ISOFORM1
        GENE1:ISOFORM2
    Validate that each gene-isoform pair is correct.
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


    gene_synonyms_dict = read_gene_synonyms(Config.GENE_SYNONYMS)

    errors_dict = {
        "genes": [], 
        "isoforms": []
    }
    for gene in input_genes_isoforms:
        gene_transcripts = TranscriptModels.query.filter_by(Gene_symbol=gene).all()

        if not gene_transcripts:
            is_found = False
            if gene not in gene_synonyms_dict:
                continue

            for gene_synonym in gene_synonyms_dict[gene]:
                gene_transcripts = TranscriptModels.query.filter_by(Gene_symbol=gene).all()
                if gene_transcripts:
                    is_found = True
            if not is_found:
                # errors_dict["genes"].append(gene)
                continue

        # Get all ENST and RefSeq id's that are associated with the input gene
        enst_list = []
        refseq_list = []
        for item in gene_transcripts:
            refseq_list.append(item.Refseq_cds_complete)
            refseq_list.append(item.Mane_select)
            refseq_list.append(item.Mane_plus_clinical)

            enst_list.append(item.Enst_id)
        for isoform in input_genes_isoforms[gene]:
            found_refseq = next(filter(lambda x: isoform in x, refseq_list), None)
            found_ensembl = next(filter(lambda x: isoform in x, enst_list), None)
            if not found_refseq and not found_ensembl:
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
