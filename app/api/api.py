import requests
import json
import os
import gzip
from flask import Flask, current_app
from flask import request, jsonify, make_response
from flask_restx import Api, Resource, fields
from flask import Blueprint
from collections import defaultdict
from app.models import db, Panel, Subpanel, TranscriptModels
from app.wizard.resources import panel_resources, compare_with_current, resource_versions
from config import Config, PANEL_DB_DATA
from app.wizard.feature_cache import (
    ensure_feature_caches,
    load_light_features,
    read_transcript,
)
import re

api_bp = Blueprint("api_bp", __name__)


@api_bp.route("/api/gene_panels/<panel_name>/delete_panel", methods=["DELETE"])
def delete_panel(panel_name):
    """
    Delete a panel

    ..http:get:: /api/gene_panels/delete_panel

    *** Example request ***
    ..sourcecode:: http
        GET /api/gene_panels/<panel_name>/delete_panel HTTP/1.1
        Host: 172.19.1.80:5800
        Accept: application/json, text/javascript

    *** Example response ***
    ..sourcecode:: http
        HTTP/1.1 200 OK
        Content-type: text/javascript
    """
    info = {"success": "", "errors": ""}
    if request.method == "DELETE":
        # The URL is authoritative; a different name in the body is refused
        body_name = request.form.get("panel_name")
        if body_name and body_name != panel_name:
            info["errors"] = "El nom del panell no coincideix"
            return make_response(jsonify(info), 400)
        panel = Panel.query.filter_by(Panel_id=panel_name).first()
        if panel:
            db.session.delete(panel)
            db.session.commit()
            info["success"] = ("S'ha eliminat correctament el panell {}").format(
                panel_name
            )
            return make_response(jsonify(info), 200)
        info["errors"] = ("No s'ha pogut eliminar el panell {}").format(panel_name)
        return make_response(jsonify(info), 404)


@api_bp.route("/api/gene_panels/show_all", methods=["GET"])
def gene_panels():
    """
    Get all available gene panels
    """
    panels = Panel.query.all()
    return make_response(jsonify(panels=[p.serialize() for p in panels]), 200)


@api_bp.route("/api/gene_panels/add_subpanel/<panel>", methods=["POST"])
def add_subpanel(panel):
    # Parse input data from the request
    data = request.get_json()

    # Assume the data includes the subpanel name, associated genes, etc.
    subpanel_name = data.get('subpanel_name')
    genes = data.get('genes')
    panel_version = data.get('panel_version')
    if genes:
        genes = ', '.join(genes)

    parent_panel = Panel.query.filter_by(Panel_id=panel).first()

    if not parent_panel:
        return make_response(jsonify({'error': 'Parent panel not found'}), 404)

    subpanel_entry = Subpanel.query.filter_by(
        Subpanel_id=subpanel_name, Origin_panel_id=panel
    ).first()
    if subpanel_entry:
        subpanel_entry.Subpanel_id=subpanel_name
        subpanel_entry.Genes=genes
        subpanel_entry.Origin_panel_id=panel
        subpanel_entry.Origin_panel_version=panel_version
        db.session.commit()
        msg = f" Subpanel {subpanel_name} udpated"
        return make_response(jsonify(msg), 200) 
    else:
        # Create new Subpanel object
        new_subpanel = Subpanel(
            Subpanel_id=subpanel_name,
            Subpanel_ext1_id=".",
            # Set other subpanel attributes here
            Genes=genes,
            # Assume Origin_panel_id is a foreign key to the Panel's Panel_id
            Origin_panel_id=panel,
            Origin_panel_version=panel_version
        )
        # Add to DB and commit
        db.session.add(new_subpanel)
        db.session.commit()
        msg = f" Subpanel {subpanel_name} created"
        return make_response(jsonify(msg), 200)
    # Return success response


@api_bp.route("/api/gene_panels/delete_subpanel/<panel_id>/<subpanel_id>", methods=["DELETE"])
def delete_subpanel(panel_id, subpanel_id):
    # Try to find the subpanel using the provided identifiers
    subpanel = Subpanel.query.filter_by(Origin_panel_id=panel_id, Subpanel_id=subpanel_id).first()

    print(panel_id, subpanel_id)
    print()

    # If the subpanel doesn't exist, return an error message
    if not subpanel:
        return make_response(jsonify({'error': 'Subpanel not found'}), 404)

    # If the subpanel exists, delete it from the database
    try:
        db.session.delete(subpanel)
        db.session.commit()
        return make_response(jsonify({'message': f"Subpanel {subpanel_id} deleted"}), 200)
    except Exception as e:
        # Handle any exceptions that occur during deletion
        return make_response(jsonify({'error': 'Failed to delete subpanel', 'details': str(e)}), 500)


@api_bp.route("/api/gene_panels/update_subpanel/<panel_id>/<subpanel_id>", methods=["POST"])
def update_subpanel(panel_id, subpanel_id):
    if request.method == "POST":
        # Parse input data from the request
        data = request.get_json()

        # Assume the data includes the subpanel name, associated genes, etc.
        old_subpanel_name = data.get('old_subpanel_name')
        new_subpanel_name = data.get('new_subpanel_name')
        genes = data.get('genes')
        panel_version = data.get('panel_version')
        if genes:
            genes = ', '.join(genes)

        subpanel_entry = Subpanel.query.filter_by(
            Subpanel_id=old_subpanel_name, Origin_panel_id=panel_id
        ).first()
        if subpanel_entry:
            subpanel_entry.Subpanel_id = new_subpanel_name
            subpanel_entry.Genes=genes
            db.session.commit()
            msg = f" Subpanel {old_subpanel_name} updated"
            return make_response(jsonify(msg), 200)
        return make_response(jsonify({"error": "Subpanel not found"}), 404)


@api_bp.route("/api/gene_panels/<panel_name>/resources", methods=["GET"])
def panel_resource_versions(panel_name):
    """
    Versions of the annotation resources (GENCODE, MANE, LRG, ...) a panel was
    annotated with, and how they compare with the resources installed now.
    """
    panel = Panel.query.filter_by(Panel_id=panel_name).first()
    if not panel:
        return make_response(jsonify(f"Missing gene panel {panel_name}"), 404)
    record = panel_resources(panel)
    comparison = compare_with_current(record)
    return jsonify({
        "panel": panel_name,
        "genome_version": panel.Genome_version,
        "recorded": record,
        "outdated": any(r["changed"] is True for r in comparison),
        "comparison": comparison,
    })


@api_bp.route("/api/resources/<path:genome_version>", methods=["GET"])
def installed_resource_versions(genome_version):
    """Versions of the annotation resources installed for a genome version."""
    if genome_version not in ("GRCh37/hg19", "GRCh38/hg38"):
        return make_response(jsonify("Unknown genome version"), 404)
    return jsonify(resource_versions(genome_version))


@api_bp.route("/api/gene_panels/<panel_name>/latest_version", methods=["GET"])
def latest_panel_version(panel_name):
    """
    Get the latest version given a gene panel
    """
    latest_version = 0
    panels = Panel.query.filter_by(Panel_id=panel_name).all()

    for panel in panels:
        try:
            version = float(panel.Panel_version)
        except (TypeError, ValueError):
            continue
        if version >= latest_version:
            latest_version = version

    panel_version = {"panel_name": panel_name, "panel_version": latest_version}
    return make_response(jsonify(panel_version), 200)


@api_bp.route("/api/gene_panels/<panel_name>/v<panel_version>", methods=["GET"])
def gene_panel(panel_name, panel_version):
    panel = Panel.query.filter_by(
        Panel_id=panel_name, Panel_version=panel_version
    ).first()
    subpanels = Subpanel.query.filter_by(
        Origin_panel_id=panel_name, Origin_panel_version=panel_version
    ).all()
    # 
    if not panel:
        err = f"Missing gene panel {panel_name} version: {panel_version}"
        return make_response(jsonify(err), 400)

    panel_dict = panel.serialize()
    file_list = ["Capture_bed", "Analysis_bed", "Analysis_json", "Features_json",
        "Roi_json", "Sel_json", "Panel_summary_json", "QC_json"]

    for file in file_list:
        if not panel_dict[file]:
            continue
        file_name = os.path.basename(panel_dict[file])
        new_file_path = os.path.join(PANEL_DB_DATA, panel_name, file_name)
        panel_dict[file] = new_file_path

    if panel_dict["Genes"]:
        panel_dict["Genes"] = panel_dict["Genes"].replace(" ", "").split(",")
    else:
        panel_dict["Genes"] = []

    panel_dict["subpanels"] = []
    for subpanel in subpanels:
        subpanel_dict = subpanel.serialize()
        if "Genes" in subpanel_dict:
            if subpanel_dict["Genes"]:
                subpanel_dict["Genes"] = subpanel_dict["Genes"].replace(" ", "")
                tmp = subpanel_dict["Genes"].split(",")
                subpanel_dict["Genes"] = tmp
        panel_dict["subpanels"].append(subpanel_dict)

    qc_dict = defaultdict()
    panel_qc = os.path.join(current_app.config['WORKING_DIRECTORY'], 
        panel_name, os.path.basename(panel.QC_json))

    if os.path.exists(panel_qc):
        with open(panel_qc) as jf:
            qc_dict = json.load(jf)
            jf.close()
    panel_dict["QC"] = qc_dict

    return make_response(jsonify(panel_dict), 200)


@api_bp.route(
    "/api/gene_panels/<panel_name>/v<panel_version>/analysis_rois", methods=["GET"]
)
def analysis_rois(panel_name, panel_version):
    """
    Get analysis rois with associated genomic features and analysis elements
    for an specified gene panel
    """
    if request.method == "GET":
        panel_name = panel_name
        if not panel_name:
            return make_response(jsonify("Missing param_name parameter"), 400)
        pobj = Panel.query.filter_by(
            Panel_id=panel_name, Panel_version=panel_version
        ).first()
        if not pobj or not pobj.Analysis_json:
            return make_response(jsonify("Panel analysis not found"), 404)

        analysis_json = os.path.join(current_app.config['WORKING_DIRECTORY'], 
            panel_name, os.path.basename(pobj.Analysis_json))

        # analysis_json = pobj.Analysis_json
        with open(analysis_json) as jf:
            data = json.load(jf)
        return jsonify(data), 200
    return make_response(jsonify("Invalid method"), 400)


@api_bp.route("/panel_sel", methods=["GET"])
def panel_sel():
    """
    Get selected genomic features overlapping an specified gene panel
    """
    if request.method == "GET":
        panel_name = request.args.get("panel_name")
        if not panel_name:
            return make_response(jsonify("Missing param_name parameter"), 400)
        pobj = Panel.query.filter_by(Panel_id=panel_name).first()
        if not pobj or not pobj.Analysis_json:
            return make_response(jsonify("Panel analysis not found"), 404)
        # analysis_json = pobj.Analysis_json

        analysis_json = os.path.join(current_app.config['WORKING_DIRECTORY'], 
            panel_name, os.path.basename(pobj.Analysis_json))

        with open(analysis_json) as jf:
            data = json.load(jf)
        return jsonify(data), 200
    return make_response(jsonify("Invalid method"), 400)


@api_bp.route("/api/gene_panels/<panel_name>/panel_all_gene_structure", methods=["GET"])
def panel_all_gene_structure(panel_name):
    """
    Get all genomic features overlapping an specified gene panel
    """
    pobj = Panel.query.filter_by(Panel_id=panel_name).first()
    if not pobj or not pobj.Features_json:
        return make_response(jsonify("Panel or features not found"), 404)

    features_json = os.path.join(current_app.config['WORKING_DIRECTORY'], 
        panel_name, os.path.basename(pobj.Features_json))

    with open(features_json) as jf:
        data = json.load(jf)

    return jsonify(data)


@api_bp.route("/api/gene_panels/<panel_name>/gene_structure_light", methods=["GET"])
def panel_gene_structure_light(panel_name):
    """
    Same as panel_all_gene_structure but without exon coordinates, pre-compressed
    (the full file can be hundreds of MB). Exons come from panel_transcript.
    """
    pobj = Panel.query.filter_by(Panel_id=panel_name).first()
    if not pobj or not pobj.Features_json:
        return make_response(jsonify("Panel or features not found"), 404)

    features_json = os.path.join(current_app.config['WORKING_DIRECTORY'], 
        panel_name, os.path.basename(pobj.Features_json))

    light_path = ensure_feature_caches(features_json)[0]
    if "gzip" in request.headers.get("Accept-Encoding", ""):
        with open(light_path, "rb") as f:
            body = f.read()
        response = make_response(body)
        response.headers["Content-Encoding"] = "gzip"
    else:
        with gzip.open(light_path, "rb") as f:
            response = make_response(f.read())
    response.headers["Content-Type"] = "application/json"
    response.headers["Vary"] = "Accept-Encoding"
    return response


@api_bp.route(
    "/api/gene_panels/<panel_name>/transcript/<gene_name>/<transcript_id>",
    methods=["GET"],
)
def panel_transcript(panel_name, gene_name, transcript_id):
    """
    Get one transcript of a panel, including its exons
    """
    pobj = Panel.query.filter_by(Panel_id=panel_name).first()
    if not pobj or not pobj.Features_json:
        return make_response(jsonify("Panel or features not found"), 404)
    features_json = os.path.join(
        current_app.config["WORKING_DIRECTORY"],
        panel_name,
        os.path.basename(pobj.Features_json),
    )
    transcript = read_transcript(features_json, gene_name, transcript_id)
    if transcript is None:
        return make_response(jsonify("Transcript not found"), 404)
    return jsonify(transcript)


@api_bp.route(
    "/api/gene_panels/<panel_name>/v<panel_version>/analysis_genes", methods=["GET"]
)
def panel_analysis_genes(panel_name, panel_version):
    """
    Get genes that will be analyzed for an specified gene panel
    """
    if request.method == "GET":
        pobj = (
            Panel.query.filter_by(Panel_id=panel_name)
            .filter_by(Panel_version=panel_version)
            .first()
        )
        if not pobj or not pobj.Analysis_json or not pobj.Features_json:
            return make_response(jsonify("Panel analysis not found"), 404)
        # analysis_json = pobj.Analysis_json

        analysis_json = os.path.join(current_app.config['WORKING_DIRECTORY'], 
            panel_name, os.path.basename(pobj.Analysis_json))

        with open(analysis_json) as jf:
            data = json.load(jf)

        # features_json = pobj.Features_json

        features_json = os.path.join(current_app.config['WORKING_DIRECTORY'], 
            panel_name, os.path.basename(pobj.Features_json))

        features_data = load_light_features(features_json)

        gene_isoform_id_dict = defaultdict(dict)

        for item in features_data["genes"]:
            gene_name = item["gene_name"]
            if not gene_name in gene_isoform_id_dict:
                gene_isoform_id_dict[gene_name] = defaultdict(dict)
            for isoform in item["transcripts"]:
                gene_isoform_id_dict[gene_name][isoform] = item["transcripts"][isoform]

        genes_dict = defaultdict(dict)

        for num, region in enumerate(data["annotated"]):
            gene_name = region["gene_name"]
            if gene_name == ".":
                continue
            if not gene_name in genes_dict:
                genes_dict[gene_name] = defaultdict()
                genes_dict[gene_name]["transcripts"] = []

            tmp_transcript = region["transcript_id"].split("_")
            region["transcript_id"] = tmp_transcript[0]

            transcript_dict = {
                "transcript_id": region["transcript_id"],
                "refseq": gene_isoform_id_dict[gene_name][region["transcript_id"]].get(
                    "refseq"
                ),
                "mane_select": gene_isoform_id_dict[gene_name][
                    region["transcript_id"]
                ].get("MANE_Select"),
                "mane_plus_clinical": gene_isoform_id_dict[gene_name][
                    region["transcript_id"]
                ].get("MANE_Plus_Clinical"),
                "lrg": gene_isoform_id_dict[gene_name][region["transcript_id"]].get(
                    "LRG"
                ),
                "lrg_t": gene_isoform_id_dict[gene_name][region["transcript_id"]].get(
                    "LRG_t"
                ),
            }

            if not transcript_dict in genes_dict[gene_name]["transcripts"]:
                genes_dict[gene_name]["transcripts"].append(transcript_dict)

        return make_response(jsonify(genes_dict), 200)
    return make_response(jsonify("Invalid method"), 400)


@api_bp.route(
    "/api/gene_panels/<panel_name>/v<panel_version>/qc_criteria", methods=["GET"]
)
def panel_qc_criteria(panel_name, panel_version):
    """
    Get NGS QC minimum criteria for an specified gene panel
    """
    if request.method == "GET":
        pobj = (
            Panel.query.filter_by(Panel_id=panel_name)
            .filter_by(Panel_version=panel_version)
            .first()
        )
        qc_json = os.path.join(current_app.config['WORKING_DIRECTORY'], 
            panel_name, os.path.basename(pobj.QC_json))
        
        with open(qc_json) as jf:
            data = json.load(jf)
        return jsonify(data)


@api_bp.route(
    "/api/gene_panels/<panel_name>/v<panel_version>/disclaimers", methods=["GET"]
)
def panel_disclaimers(panel_name, panel_version):
    """
    Report disclaimer text
    """
    if request.method == "GET":
        pobj = (
            Panel.query.filter_by(Panel_id=panel_name)
            .filter_by(Panel_version=panel_version)
            .first()
        )
        disclaimers_json = pobj.Disclaimers_json
        # print(disclaimers_json)
        if disclaimers_json:
            with open(disclaimers_json) as jf:
                data = json.load(jf)
            return make_response(jsonify(data), 200)
        else:
            msg = " Missing disclaimers json data for panel {} version: {}".format(
                panel_name, panel_version
            )
            return make_response(msg, 400)


@api_bp.route("/api/gtex/expression/<gene_name>/<transcript_id>", methods=["GET"])
def gtex_transcript_expression(gene_name, transcript_id):
    """
    GTEX v7 transcript expression endpoint
    """
    base_transcript_id = ""
    m = re.match(r"^(.*?)\.", transcript_id)
    if m:
        base_transcript_id = m.group(1)

    # Step1. Extract gene identifiers available from gtex
    server = "https://gtexportal.org"
    ext = (
        "/rest/v1/reference/gene?geneId={}&gencodeVersion=v26&genomeBuild=GRCh38%2Fhg38&pageSize=250&format=json"
    ).format(gene_name)
    r = requests.get(server + ext, headers={"Content-Type": "application/json"})
    r.raise_for_status()
    decoded = r.json()
    gene_id = decoded["gene"][0]["gencodeId"]
    print(gene_id)
    # Step2. transcript expression
    ext = (
        "/rest/v1/expression/medianTranscriptExpression?datasetId=gtex_v8&gencodeId={}&format=json"
    ).format(gene_id)
    r = requests.get(server + ext, headers={"Content-Type": "application/json"})
    r.raise_for_status()
    decoded = r.json()
    transcript_expression = []

    for item in decoded["medianTranscriptExpression"]:
        if base_transcript_id in item["transcriptId"]:
            transcript_expression.append(item)

    transcript_expression_sorted = sorted(
        transcript_expression, key=lambda d: d["tissueSiteDetailId"]
    )
    return jsonify(transcript_expression_sorted)
