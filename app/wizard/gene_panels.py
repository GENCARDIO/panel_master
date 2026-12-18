# from app import app, db
import sys
import os
import re
import requests
from pathlib import Path
from flask import Flask
from flask import Blueprint
from flask import current_app
from flask import (
    request,
    jsonify,
    render_template,
    url_for,
    redirect,
    flash,
    make_response,
    send_file,
    abort,
)
from flask_sqlalchemy import SQLAlchemy
from werkzeug.utils import secure_filename
from werkzeug.datastructures import FileStorage
import sqlite3
import gzip
import json
from functools import lru_cache
import pybedtools
import numpy as np
import subprocess
from datetime import datetime
from collections import defaultdict, OrderedDict
from app.models import db, Panel, TranscriptModels, Subpanel
from .utils import (
    sort_bed,
    merge_bed,
    bed_to_dict,
    parse_gff_info,
    compress_bed,
    index_bed,
)
from .feature_cache import write_feature_caches, load_light_features
from .resources import record_panel_resources, panel_resources, compare_with_current, RESOURCE_LABELS
from .validate_gene_isoforms import validate_gene_isoforms, get_transcript_index
import pysam

wizard_bp = Blueprint("wizard_bp", __name__, template_folder="templates")


@wizard_bp.route("/")
@wizard_bp.route("/show_panels")
def show_panels():
    Panels = Panel.query.all()
    return render_template("panel_management.html", Panels=Panels, title="Panells")


@wizard_bp.route("/new_panel")
def new_panel():
    return render_template("new_panel.html", title="Panells")


@wizard_bp.route("/panel_register", methods=["GET", "POST"])
def panel_register():
    """ """
    panel_name = ""
    panel_bed = ""
    panel_path = ""
    panel_version = "."
    panel_ext1_id = "."
    panel_ext2_id = "."
    capture_kit = "."
    elid = "."

    main_panel_folder = str(Path(current_app.config["WORKING_DIRECTORY"]))
    if not os.path.isdir(main_panel_folder):
        os.mkdir(main_panel_folder)

    errors = {"messages": []}

    is_ok = True
    if request.method == "POST":
        if request.form["panel_name"]:
            panel_name = request.form["panel_name"]
            # Check if panel exists. Dump a message indicating that the panel has
            # been registered previously if applicable
            panel_exists = Panel.query.filter_by(Panel_id=panel_name).first()
            if panel_exists:
                msg = (" El panell amb el nom {} ja existeix").format(panel_name)
                errors["messages"].append(msg)
        else:
            errors["messages"].append("Es requereix el nom del panell!")
            is_ok = False
        if panel_name and (
            panel_name != secure_filename(panel_name) or panel_name.startswith(".")
        ):
            errors["messages"].append("El nom del panell conté caràcters no vàlids")
            is_ok = False
        if request.form["panel_ext1_id"]:
            panel_ext1_id = request.form["panel_ext1_id"]
        if request.form["panel_ext2_id"]:
            panel_ext2_id = request.form["panel_ext2_id"]
        if request.form["panel_version"]:
            panel_version = request.form["panel_version"]
        if request.form["elid"]:
            elid = request.form["elid"]
        if not request.files or "panel_bed" not in request.files:
            errors["messages"].append("Es requereix un fitxer BED de captura!")
            is_ok = False
        elif is_ok:
            panel_bed = request.files["panel_bed"]
            panel_bed_filename = secure_filename(panel_bed.filename or "")
            if not panel_bed_filename:
                errors["messages"].append("Es requereix un fitxer BED de captura!")
                is_ok = False
            else:
                panel_dir = str(Path(main_panel_folder) / panel_name)
                os.makedirs(panel_dir, exist_ok=True)
                if panel_bed_filename.endswith(".bed"):
                    panel_bed.save(os.path.join(panel_dir, panel_bed_filename))
                    panel_path = "".join([panel_dir, "/", panel_bed_filename])
                    # Sort bed by chromosome position
                    panel_path = sort_bed(panel_path)
                    # Merge overlapping regions
                    panel_path = merge_bed(panel_path)
                else:
                    errors["messages"].append("El fitxer entrat no és un BED")
                    is_ok = False
    if is_ok == True:
        panel_summary_dict = summarize_capture_regions(panel_path)
        panel_summary_dict["panel_name"] = panel_name
        panel_summary_dict["panel_version"] = panel_version
        panel_summary_dict["capture_kit"] = capture_kit
        panel_summary_dict["panel_ext1_id"] = panel_ext1_id
        panel_summary_dict["panel_ext2_id"] = panel_ext2_id
        panel_summary_str = json.dumps(panel_summary_dict)

        qc_dict = defaultdict(dict)
        qc_dict["N_MILLION_READS"] = "."
        qc_dict["PCT_TUMOR"] = "."
        qc_dict["Q30"] = "."
        qc_dict["Q20"] = "."
        qc_dict["MIN_COVERAGE"] = "."

        qc_dict["CALL_RATE"] = {
            "1X": False,
            "10X": False,
            "20X": False,
            "30X": True,
            "100X": False,
            "200X": False,
            "300X": False,
            "400X": False,
        }
        qc_dict["PCT_CALL_RATE"] = "99"

        qc_dict["LOST_EXONS"] = defaultdict(dict)
        qc_dict["LOST_EXONS"] = {
            "1X": False,
            "10X": False,
            "20X": False,
            "30X": True,
            "100X": False,
            "200X": False,
            "300X": False,
            "400X": False,
        }
        qc_dict["PCT_LOST_EXONS"] = "100"
        qc_dict["ENRICHMENT"] = "30"

        qc_json = panel_path.replace(".bed", ".qc.json")
        with open(qc_json, "w") as json_file:
            json.dump(qc_dict, json_file)

        now = datetime.now()
        dt_string = now.strftime("%d/%m/%Y %H:%M:%S")

        new_panel = Panel(
            Panel_id=panel_name,
            Panel_ext1_id=panel_ext1_id,
            Panel_ext2_id=panel_ext2_id,
            Panel_capture_bed=panel_path,
            Panel_version=panel_version,
            Genome_version="GRCh37/hg19",
            Last_modified=dt_string,
            Elid=elid,
            Panel_summary_json=panel_summary_str,
            QC_json=qc_json,
        )
        db.session.add(new_panel)
        db.session.commit()
        return make_response(jsonify(panel_summary_dict), 200)
    else:
        return make_response(jsonify(errors), 400)


@wizard_bp.route("/panel_summary", methods=["GET", "POST"])
def panel_summary():
    """ """
    panel_name = request.args.get("panel_name")
    panel = Panel.query.filter_by(Panel_id=panel_name).first()

    panel_summary_str = panel.Panel_summary_json
    panel_summary_dict = json.loads(panel_summary_str)
    title = panel_name

    return render_template(
        "panel_wizard_step1.html", panel_summary_dict=panel_summary_dict, title=title
    )


@wizard_bp.route("/annotation_results", methods=["GET", "POST"])
def annotation_results():
    """ """
    panel_name = request.args.get("panel_name")
    # panel_version = request.args.get("panel_version")
    panel = Panel.query.filter_by(Panel_id=panel_name).first()

    panel_version = panel.Panel_version

    data = {}

    if panel.Analysis_json:
        analysis_json = os.path.join(current_app.config['WORKING_DIRECTORY'], 
            panel_name, os.path.basename(panel.Analysis_json))

        with open(analysis_json) as jf:
            data = json.load(jf)

    genes_dict = defaultdict(dict)

    features_json = os.path.join(current_app.config['WORKING_DIRECTORY'], 
        panel_name, os.path.basename(panel.Features_json))

    # Light copy (no exons): only transcript identifiers are needed here
    features_data = load_light_features(features_json)

    gene_isoform_id_dict = defaultdict(dict)


    for item in features_data["genes"]:
        gene_name = item["gene_name"]
        if not gene_name in gene_isoform_id_dict:
            gene_isoform_id_dict[gene_name] = defaultdict(dict)
        for isoform in item["transcripts"]:
            gene_isoform_id_dict[gene_name][isoform] = item["transcripts"][isoform]

    if data:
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

    annotation_report = defaultdict(dict)
    return render_template(
        "panel_wizard_step2.html",
        panel_name=panel_name,
        panel_version=panel_version,
        annotation_report=annotation_report,
        gene_isoforms=genes_dict,
        title="Gens-Isoforma"
    )


@wizard_bp.route("/annotate_capture_regions", methods=["POST"])
def annotate_capture_regions():
    """ """
    panel_summary_dict = {}
    ann_options = {
        "CDS": False,
        "UTR": False,
        "filter_genes": [],
        "close_genes": False,
        "protein_coding": False,
        "lnc_rna": False,
        "pseudogenes": False,
        "intergenic_regions": False,
        "all_capture_roi": False,
        "snv_probes": False,
        "cnv_probes": False,
        "fusion_probes": False,
        "promoter_probes": False,
        "snptrack_probes": False
    }

    messages = {"gene_errors": [], "info": []}

    is_ok = True
    if request.method == "POST":
        genome_version = request.form.get("genome_version", "")
        panel_name = request.form.get("panel_name", "")
        if genome_version not in ("GRCh37/hg19", "GRCh38/hg38"):
            messages["gene_errors"].append("Versió de genoma no vàlida")
            return jsonify(messages), 400
        if (
            not panel_name
            or panel_name != secure_filename(panel_name)
            or not Panel.query.filter_by(Panel_id=panel_name).first()
        ):
            messages["gene_errors"].append("El panell no existeix")
            return jsonify(messages), 400
        panel_summary_dict["panel_name"] = panel_name
        if request.form.getlist("cds"):
            ann_options["CDS"] = True
        if request.form.getlist("utr"):
            ann_options["UTR"] = True
        if request.form.getlist("close_genes"):
            ann_options["close_genes"] = True
        if request.form.getlist("protein_coding"):
            ann_options["protein_coding"] = True
        if request.form.getlist("lnc_rna"):
            ann_options["lnc_rna"] = True
        if request.form.getlist("pseudogenes"):
            ann_options["pseudogenes"] = True

        if request.form.getlist("intergenic_regions"):
            ann_options["intergenic_regions"] = True
        for offset in ("5_prime_offset", "3_prime_offset"):
            value = request.form.get(offset, "0") or "0"
            if not value.isdigit():
                messages["gene_errors"].append(f"{offset} ha de ser un enter")
                return jsonify(messages), 400
            ann_options[offset.replace("5_prime", "five_prime").replace("3_prime", "three_prime")] = value

        if "cnv_probes" in request.form:
            if request.form["cnv_probes"]:
                ann_options["cnv_probes"] = True
        if "fusion_probes" in request.form:
            if request.form["fusion_probes"]:
                ann_options["fusion_probes"] = True

        if "promoter_probes" in request.form:
            if request.form["promoter_probes"]:
                ann_options["promoter_probes"] = True
        if "snv_probes" in request.form:
            if request.form["snv_probes"]:
                ann_options["snv_probes"] = True

        if "snptrack_probes" in request.form:
            if request.form["snptrack_probes"]:
                ann_options["snptrack_probes"] = True

        if "all_capture_roi" in request.form:
            if request.form["all_capture_roi"]:
                ann_options["all_capture_roi"] = True

        if genome_version == "GRCh37/hg19":
            gencode_only_genes = current_app.config["GENCODE_ONLY_GENES_HG19"]
            gencode_all_features = current_app.config["GENCODE_ALL_FEATURES_HG19"]
        else:
            gencode_only_genes = current_app.config["GENCODE_ONLY_GENES_HG38"]
            gencode_all_features = current_app.config["GENCODE_ALL_FEATURES_HG38"]

        genes_text = ""
        probegroup_bed = ""
        probegroups_path = ""

        if request.files:
            genes_file = request.files.get("genes_file")
            panel_dir = os.path.join(
                current_app.config["WORKING_DIRECTORY"],
                panel_summary_dict["panel_name"],
            )
            if genes_file and genes_file.filename:
                genes_filename = secure_filename(genes_file.filename)
                genes_file.save(os.path.join(panel_dir, genes_filename))
                genes_path = os.path.join(panel_dir, genes_filename)
                tmp = []
                with open(genes_path) as f:
                    for line in f:
                        line = line.rstrip("\n")
                        if line.startswith("#"):
                            continue
                        if line == "":
                            continue
                        tmp.append(line)
                genes_text = "\n".join(tmp)
            if "probegroup" in request.files:
                probegroups_file = request.files["probegroup"]
                if probegroups_file and probegroups_file.filename:
                    probegroups_filename = secure_filename(probegroups_file.filename)
                    probegroups_path = os.path.join(panel_dir, probegroups_filename)
                    probegroups_file.save(probegroups_path)

        if request.form.get("genes_text"):
            genes_text = request.form["genes_text"]
            genes_text = genes_text.rstrip("\n")

        if genes_text:
            # get a gene list from manually entered genes
            gene_list = re.split(r"[~\r\n]+", genes_text)
            gene_list_str = ",".join(gene_list)

            # Validate that all genes and isoforms are correct
            gene_isoforms, errors_dict = validate_gene_isoforms(gene_list)

            # Dump errors when found
            if errors_dict:
                for err in errors_dict["genes"]:
                    msg = ("No s'ha trobat el gen {}").format(err)
                    messages["gene_errors"].append(msg)
                    is_ok = False
                for err in errors_dict["isoforms"]:
                    msg = ("No s'ha trobat la isoforma {}").format(err)
                    messages["gene_errors"].append(msg)
                    is_ok = False
            if is_ok == True:
                msg = "La selecció de gens/isoformes s'ha realitzat correctament"
                messages["info"].append(msg)
            for gene in gene_isoforms:
                ann_options["filter_genes"].append(gene)

        if is_ok == True:
            panel = db.session.query(Panel).filter_by(Panel_id=panel_name).first()
            panel_path = panel.Panel_capture_bed

            try:
                annotation_report, gene_structure = annotate_accessible_genes(
                    genome_version=genome_version,
                    capture_bed=panel_path,
                    probegroup_bed=probegroups_path,
                    gencode_genes_gff=gencode_only_genes,
                    gencode_all_gff=gencode_all_features,
                    ann_options=ann_options,
                )
            except Exception as e:
                current_app.logger.exception("Annotation failed")
                messages["gene_errors"].append(
                    f"Error durant l'anotació: {type(e).__name__}: {e}"
                )
                return jsonify(messages), 500

            panel.Genes = gene_list_str
            db.session.commit()

            gene_struct_json = panel_path.replace(".bed", ".genes.transcripts.json")
            panel.Features_json = gene_struct_json
            db.session.commit()

            all_panel_features_json = panel_path.replace(
                ".bed", ".all.panel.features.json"
            )
            panel.Roi_json = all_panel_features_json
            panel.Genome_version = genome_version
            record_panel_resources(panel, genome_version)
            db.session.commit()

            data = {"panel_name": panel_name}
            return jsonify(data), 200
        else:
            return jsonify(messages), 400
    else:
        return redirect(url_for("new_panel"))


@wizard_bp.route("/constitute_analysis_content", methods=["POST"])
def constitute_analysis_content():
    """ """
    if request.method == "POST":
        analysis_json = ""
        qc_dict = {}
        panel_object = None
        panel_name = request.form.get("panel_name", "")
        if panel_name:
            panel_object = (
                db.session.query(Panel).filter_by(Panel_id=panel_name).first()
            )
        if not panel_object or not panel_object.Analysis_json or not panel_object.QC_json:
            flash("Panell no trobat o sense anàlisi configurada", "danger")
            return redirect(url_for("wizard_bp.show_panels"))
        if panel_name:
            analysis_json = os.path.join(current_app.config['WORKING_DIRECTORY'], 
                panel_name, os.path.basename(panel_object.Analysis_json))

            # qc_json = panel_object.QC_json

            qc_json = os.path.join(current_app.config['WORKING_DIRECTORY'], 
                panel_name, os.path.basename(panel_object.QC_json))

            with open(qc_json) as jf:
                qc_dict = json.load(jf)
                jf.close()

        custom_tags = request.form.getlist("region_identifier")
        custom_tag_dict = {}
        for tag in custom_tags:
            tmp_tag = tag.split("_")
            region = tmp_tag[0]
            tag = tmp_tag[1]
            custom_tag_dict[region] = tag

        with open(analysis_json) as jf:
            sel_data = json.load(jf)

        for item in sel_data["non_annotated"]:
            region_id = item["region_id"]
            item["analysis_tag"] = custom_tag_dict[region_id]

        with open(analysis_json, "w") as jf:
            jf.write(json.dumps(sel_data))
            jf.close()

        analysis_bed = create_analysis_bed(analysis_json)
        panel_object.Analysis_bed = analysis_bed
        db.session.commit()

        # workaround dict to display file names and other stuff
        display_dict = {
            "capture_bed": os.path.basename(panel_object.Panel_capture_bed),
            "analysis_bed": os.path.basename(panel_object.Analysis_bed),
        }
        disclaimers_dict = {}

    return render_template(
        "panel_wizard_step4.html",
        panel=panel_object,
        disclaimers_dict=disclaimers_dict,
        display_dict=display_dict,
        qc_dict=qc_dict,
        title="Configuració final",
    )


@wizard_bp.route("/save_panel_configuration", methods=["POST"])
def save_panel_configuration():
    """ """
    if request.method == "POST":
        panel_name = request.form.get("panel_name", "")
        panel = Panel.query.filter_by(Panel_id=panel_name).first() if panel_name else None
        if panel is None:
            flash("No s'ha trobat el panell {}".format(panel_name), "danger")
            return redirect(url_for("wizard_bp.show_panels"))

        panel_version = request.form.get("panel_version", "").strip()
        if panel_version:
            panel.Panel_version = panel_version

        elid = request.form.get("elid", "").replace(" ", "")
        panel.Elid = elid or "."

        panel_qc = os.path.join(current_app.config['WORKING_DIRECTORY'], 
            panel_name, os.path.basename(panel.QC_json))

        now = datetime.now()
        dt_string = now.strftime("%d/%m/%Y %H:%M:%S")

        # genome_list = request.form.get('genome_version')
        genome_version = request.form.get("genome_version")
        if genome_version in ("GRCh37/hg19", "GRCh38/hg38"):
            panel.Genome_version = genome_version

        call_rate_threshold = request.form["call_rate_filter"]
        call_rate_perc = request.form["call_rate_perc"]
        min_total_reads = request.form.get("number_reads") or "."
        min_coverage = request.form.get("min_coverage") or "."
        lost_exon_threshold = request.form["lost_exons_filter"]
        lost_exons_perc = request.form.get("lost_exons_perc")
        min_enrichment = request.form.get("enrichment_perc") or "."
        min_q30 = request.form.get("q30") or "."

        qc_dict = defaultdict(dict)
        if os.path.exists(panel_qc):
            with open(panel_qc) as jf:
                qc_dict = json.load(jf)
                jf.close()
        if qc_dict:
            qc_dict["N_MILLION_READS"] = min_total_reads
            qc_dict["MIN_COVERAGE"] = min_coverage
            qc_dict["Q30"] = min_q30
            qc_dict["PCT_ENRICHMENT"] = min_enrichment
            qc_dict["PCT_CALL_RATE"] = call_rate_perc
            if lost_exons_perc:
                qc_dict["PCT_LOST_EXONS"] = lost_exons_perc

            for call_rate in qc_dict["CALL_RATE"]:
                if call_rate != call_rate_threshold:
                    qc_dict["CALL_RATE"][call_rate] = False
                else:
                    qc_dict["CALL_RATE"][call_rate] = True

            for lost_exon in qc_dict["LOST_EXONS"]:
                if lost_exon != lost_exon_threshold:
                    qc_dict["LOST_EXONS"][lost_exon] = False
                else:
                    qc_dict["LOST_EXONS"][lost_exon] = True

            with open(panel_qc, "w") as jf:
                json.dump(qc_dict, jf)
                jf.close()
        variant_analysis = request.form.get("variant_analysis")
        panel.Variant_analysis = variant_analysis
        panel.Last_modified = dt_string
        db.session.commit()

        msg = ("S'ha configurat correctament el panell {}").format(panel_name)
        flash(msg, "success")

    return redirect(url_for("wizard_bp.show_panels"))


@wizard_bp.route("/resume_and_move_to_main", methods=["GET", "POST"])
def resume_and_move_to_main():
    """ """
    if request.method == "POST":
        panel_name = request.form["panel_name"]
        panel_version = request.form["panel_version"]
        panel = Panel.query.filter_by(Panel_id=panel_name).first()
        # panel_qc = panel.QC_json

        panel_qc = os.path.join(current_app.config['WORKING_DIRECTORY'], 
            panel_name, os.path.basename(panel.QC_json))

        genome_list = request.form.getlist("genome_version")
        genome_version = genome_list[0]
        panel.Genome_version = genome_version

        var_analysis_list = request.form.getlist("variant_analysis")
        variant_analysis = var_analysis_list[0]
        panel.Variant_analysis = variant_analysis

        call_rate_threshold = request.form["call_rate_filter"]
        call_rate_perc = request.form["call_rate_perc"]
        min_total_reads = request.form.get("number_reads")
        min_coverage = request.form.get("min_coverage")
        lost_exon_threshold = request.form["lost_exons_filter"]
        min_enrichment = request.form["enrichment_perc"]
        min_q30 = request.form["q30"]

        qc_dict = defaultdict(dict)
        if os.path.exists(panel_qc):
            with open(panel_qc) as jf:
                qc_dict = json.load(jf)
                jf.close()
        if qc_dict:
            qc_dict["N_MILLION_READS"] = min_total_reads
            qc_dict["MIN_COVERAGE"] = min_coverage
            qc_dict["PCT_ENRICHMENT"] = min_enrichment
            qc_dict["PCT_CALL_RATE"] = call_rate_perc
            qc_dict["Q30"] = min_q30
            if request.form.get("lost_exons_perc"):
                qc_dict["PCT_LOST_EXONS"] = request.form["lost_exons_perc"]
            for call_rate in qc_dict["CALL_RATE"]:
                if call_rate != call_rate_threshold:
                    qc_dict["CALL_RATE"][call_rate] = False
                else:
                    qc_dict["CALL_RATE"][call_rate] = True

            for lost_exon in qc_dict["LOST_EXONS"]:
                if lost_exon != lost_exon_threshold:
                    qc_dict["LOST_EXONS"][lost_exon] = False
                else:
                    qc_dict["LOST_EXONS"][lost_exon] = True

            with open(panel_qc, "w") as jf:
                json.dump(qc_dict, jf)
                jf.close()
        variant_analysis = request.form.get("variant_analysis")
        panel.Variant_analysis = variant_analysis

        now = datetime.now()
        dt_string = now.strftime("%d/%m/%Y %H:%M:%S")

        panel.Last_modified = dt_string
        panel.Panel_name = panel_name
        panel.Panel_version = panel_version

        qc_dict = {}
        if os.path.exists(panel_qc):
            with open(panel_qc) as jf:
                qc_dict = json.load(jf)
                jf.close()

        db.session.commit()

        msg = ("S'ha afegit correctament el panell {}").format(panel_name)
        flash(msg, "success")

        return redirect(url_for("wizard_bp.show_panels"))


@wizard_bp.route("/configure_analysis_regions", methods=["GET", "POST"])
def configure_analysis_regions():
    """ """
    if request.method != "POST":
        return redirect(url_for("wizard_bp.show_panels"))
    if request.method == "POST":
        panel_bed = ""
        panel_object = None
        panel_name = request.form.get("panel_name", "")

        if panel_name:
            panel_object = (
                db.session.query(Panel).filter_by(Panel_id=panel_name).first()
            )
        if not panel_object:
            flash("Panell no trobat", "danger")
            return redirect(url_for("wizard_bp.show_panels"))
        if panel_name:
            # panel_bed = panel_object.Panel_capture_bed
            panel_bed = os.path.join(current_app.config['WORKING_DIRECTORY'], 
                panel_name, os.path.basename(panel_object.Panel_capture_bed))

        all_panel_features_bed = panel_bed.replace(".bed", ".all.panel.features.bed")
        all_panel_features_json = panel_bed.replace(".bed", ".all.panel.features.json")

        region_features_dict = defaultdict(list)
        annotated_regions = defaultdict(dict)
        unannotated_regions = defaultdict(dict)
        summary_annotations = defaultdict(dict)

        if request.form.getlist("selected_isoforms"):
            selected_isoforms = request.form.getlist("selected_isoforms")
            selected_isoforms = set(selected_isoforms)

            selected_panel_features_dict = defaultdict(dict)
            selected_panel_features_dict["annotated"] = []
            selected_panel_features_dict["non_annotated"] = []

            summary_annotations["annotated"] = 0
            summary_annotations["non_annotated"] = 0

            with open(all_panel_features_bed) as f:
                for line in f:
                    line = line.rstrip("\n")
                    tmp = line.split("\t")
                    chr = tmp[0]
                    start = tmp[1]
                    end = tmp[2]
                    region_id = f"{chr}:{start}-{end}"
                    features_json_list = json.loads(tmp[4].replace("'", ""))
                    desired_features = []
                    other_features = []
                    for feature in features_json_list:
                        probegroup = ""
                        is_cnv = False
                        is_fusion = False
                        is_snv_tracking = False
                        is_promoter = False
                        is_snv = False
                        if "probegroup" in feature:
                            probegroup = feature["probegroup"]
                            if "_CNV" in probegroup:
                                is_cnv = True
                            if "_FUSION" in probegroup:
                                is_fusion = True
                            if "_SNP_TRACKING" in probegroup:
                                is_snv_tracking = True
                            if "_PROMOTER" in probegroup:
                                is_promoter = True
                            if "_SNV" in probegroup:
                                is_snv = True

                        transcript_id = ""
                        if "transcript_id" in feature:
                            transcript_id = feature["transcript_id"]
                        m = re.match(r"^(.*?)\_", transcript_id)
                        if m:
                            transcript_id = m.group(1)
                        if transcript_id in selected_isoforms:
                            feature["region_id"] = region_id
                            desired_features.append(feature)
                            continue
                        else:
                            if transcript_id == ".":
                                if is_cnv or is_fusion or is_promoter or is_snv:
                                    feature["region_id"] = region_id
                                    desired_features.append(feature)
                                    continue
                            else:
                                feature["region_id"] = region_id
                                # other_features.append(feature)

                    if desired_features:
                        summary_annotations["annotated"] += 1
                        for item in desired_features:
                            selected_panel_features_dict["annotated"].append(item)
                    else:
                        summary_annotations["non_annotated"] += 1
                        for item in other_features:
                            selected_panel_features_dict["non_annotated"].append(item)
            f.close()

            analysis_json = panel_bed.replace(".sorted.merged.bed", ".analysis.json")
            with open(analysis_json, "w") as jf:
                jf.write(json.dumps(selected_panel_features_dict))
                jf.close()
            panel_object.Analysis_json = analysis_json
            db.session.commit()

    return render_template(
        "panel_wizard_step3.html",
        summary_annotations=summary_annotations,
        title="Regions d'anàlisi",
        panel_name=panel_name
    )


def _panel_file(panel, path):
    """Absolute path of a panel file inside its working directory, or None."""
    if not path:
        return None
    full = os.path.join(
        current_app.config["WORKING_DIRECTORY"], panel.Panel_id, os.path.basename(path)
    )
    return full if os.path.isfile(full) else None


def _fmt_int(value):
    return "{:,}".format(int(round(float(value)))).replace(",", ".")


def _fmt_size(n_bytes):
    for unit in ("B", "KB", "MB", "GB"):
        if n_bytes < 1024 or unit == "GB":
            return "{:.0f} {}".format(n_bytes, unit) if unit == "B" else "{:.1f} {}".format(n_bytes, unit).replace(".", ",")
        n_bytes /= 1024.0


@wizard_bp.route("/show_panel_configuration", methods=["GET"])
def show_panel_configuration():
    panel_name = request.args.get("panel_name")
    panel = Panel.query.filter_by(Panel_id=panel_name).first() if panel_name else None
    if panel is None:
        flash("No s'ha trobat el panell {}".format(panel_name or ""), "warning")
        return redirect(url_for("wizard_bp.show_panels"))

    subpanels = db.session.query(Subpanel).filter_by(Origin_panel_id=panel_name).all()

    # Headline numbers
    try:
        summary = json.loads(panel.Panel_summary_json or "{}")
    except ValueError:
        summary = {}
    genes = [g for g in (panel.Genes or "").split(",") if g and g != "."]
    stats = [("Gens", _fmt_int(len(genes)), "")]
    if summary.get("n_regions") not in (None, "."):
        stats.append(("Regions", _fmt_int(summary["n_regions"]), ""))
    if summary.get("panel_size") not in (None, "."):
        kb = float(summary["panel_size"])
        stats.append(("Mida", "{:.1f}".format(kb / 1000).replace(".", ","), "Mb") if kb >= 1000
                     else ("Mida", "{:.0f}".format(kb), "kb"))
    if summary.get("mean_target_size") not in (None, "."):
        stats.append(("Mida mitjana", _fmt_int(summary["mean_target_size"]), "pb"))
    stats.append(("Subpanells", str(len(subpanels)), ""))

    # Panel files
    files = []
    for kind, label, path in (
        ("capture", "BED de captura", panel.Panel_capture_bed),
        ("analysis", "BED d'anàlisi", panel.Analysis_bed),
    ):
        full = _panel_file(panel, path)
        files.append({
            "kind": kind,
            "label": label,
            "name": os.path.basename(path) if path else None,
            "size": _fmt_size(os.path.getsize(full)) if full else None,
        })

    qc_dict = {"CALL_RATE": {}, "LOST_EXONS": {}}
    qc_json = _panel_file(panel, panel.QC_json)
    if qc_json:
        with open(qc_json) as jf:
            qc_dict = json.load(jf)

    resources_record = panel_resources(panel)

    return render_template(
        "panel_configuration.html",
        panel=panel,
        qc_dict=qc_dict,
        subpanels=subpanels,
        stats=stats,
        files=files,
        resources_record=resources_record,
        resources_rows=compare_with_current(resources_record),
        title="{} - configuració".format(panel_name),
    )


@wizard_bp.route("/download_panel_file", methods=["GET"])
def download_panel_file():
    """Download the capture or analysis BED of a panel."""
    panel = Panel.query.filter_by(Panel_id=request.args.get("panel_name", "")).first()
    if panel is None:
        abort(404)
    path = {
        "capture": panel.Panel_capture_bed,
        "analysis": panel.Analysis_bed,
    }.get(request.args.get("kind"))
    full = _panel_file(panel, path)
    if not full:
        abort(404)
    return send_file(full, as_attachment=True, download_name=os.path.basename(full))


@wizard_bp.route("/edit_analitical_report", methods=["POST"])
def edit_analitical_report():
    """ """
    data_dict = {
        "genes": ".",
        "methodology": ".",
        "analysis": ".",
        "lab_confirmation": ".",
        "technical_limitations": ".",
        "disclaimers": ".",
    }

    if request.method == "POST":
        if request.form["panel_name_report"]:
            panel_name = request.form["panel_name_report"]
        if request.form["genes"]:
            data_dict["genes"] = request.form["genes"]
        if request.form["methodology"]:
            data_dict["methodology"] = request.form["methodology"]
        if request.form["analysis"]:
            data_dict["analysis"] = request.form["analysis"]
        if request.form["lab_confirmation"]:
            data_dict["lab_confirmation"] = request.form["lab_confirmation"]
        if request.form["technical_limitations"]:
            data_dict["technical_limitations"] = request.form["technical_limitations"]
        if request.form["disclaimers"]:
            data_dict["disclaimers"] = request.form["disclaimers"]

        report_str = json.dumps(data_dict)
        panel = Panel.query.filter_by(Panel_id=panel_name).first()
        panel.Disclaimers_json = report_str
        db.session.commit()

    return make_response(jsonify("Report disclaimers successfully modified"), 200)


def create_analysis_bed(sel_json: str) -> str:
    """ """

    analysis_dict = defaultdict(dict)
    analysis_bed = sel_json.replace(".json", ".bed")

    with open(sel_json) as json_file:
        sel_dict = json.load(json_file)

    for item in sel_dict["annotated"]:
        coordinates = item["region_id"]
        if not coordinates in analysis_dict:
            analysis_dict[coordinates] = list()
        analysis_dict[coordinates].append(item)

    for item in sel_dict["non_annotated"]:
        coordinates = item["region_id"]
        if not coordinates in analysis_dict:
            analysis_dict[coordinates] = list()
        analysis_dict[coordinates].append(item)

    o = open(analysis_bed, "w")
    for region in analysis_dict:
        tmp_coord = re.split(":|-", region)
        roi_coordinates = "\t".join(tmp_coord[0:3])
        for item in analysis_dict[region]:
            tmp = re.split(":|-", item["offset_coordinates"])
            item_coordinates = "\t".join(tmp[0:3])
            probegroup = ""
            is_cnv = False
            is_fusion = False
            is_snv_tracking = False
            is_promoter = False
            is_snv = False
            if "probegroup" in item:
                probegroup = item["probegroup"]
                if "_CNV" in probegroup:
                    is_cnv = True
                if "_FUSION" in probegroup:
                    is_fusion = True
                if "_SNP_TRACKING" in probegroup:
                    is_snv_tracking = True
                if "_PROMOTER" in probegroup:
                    is_promoter = True
                if "_SNV" in probegroup:
                    is_snv = True

            if is_fusion or is_cnv or is_promoter or is_snv:
                o.write(roi_coordinates + "\t" + str(item) + "\n")
                continue   
            if item["feature"] == "CDS":
                o.write(item_coordinates + "\t" + str(item) + "\n")

    o.close()
    sorted_bed = sort_bed(analysis_bed)
    os.remove(analysis_bed)
    os.rename(sorted_bed, analysis_bed)

    compressed_bed = f"{analysis_bed}.gz"
    pysam.tabix_compress(analysis_bed, compressed_bed, force=True)
    pysam.tabix_index(compressed_bed, preset="bed", force=True)
    # index_bed(analysis_bed)

    return analysis_bed


def summarize_capture_regions(bed_file):
    """ """
    bases = 0
    total_rois = 0
    min_size = 1000000
    max_size = 0
    size_list = []
    with open(bed_file) as f:
        for line in f:
            line = line.rstrip("\n")
            total_rois += 1
            tmp = line.split("\t")
            if len(tmp) < 3:
                continue
            size = int(tmp[2]) - int(tmp[1])
            if size > max_size:
                max_size = size
            if size < min_size:
                min_size = size
            size_list.append(size)
            bases += size
    f.close()
    kbases = round(bases / 1000, 2)
    mean_size = round(np.mean(size_list), 2)
    panel_dict = {
        "panel_size": kbases,
        "mean_target_size": mean_size,
        "min_target_size": min_size,
        "max_target_size": max_size,
        "n_regions": total_rois,
    }
    return panel_dict


def get_exon_overlap(exon_start, exon_end, region_start, region_end):
    """
    Calculate the overlap (in %) between a target region and an exon
    """
    if region_start == "-1" or region_end == "-1":
        return 0
    exon_size = exon_end - exon_start
    if exon_size <= 0:
        return 0
    # Whole exon inside targeted region
    if region_start <= exon_start and region_end >= exon_end:
        return 100
    # Partial overlap (also covers regions sharing the exon start/end)
    overlap_bases = min(exon_end, region_end) - max(exon_start, region_start)
    if overlap_bases <= 0:
        return 0
    return round(100 * (overlap_bases / exon_size), 2)


def get_overlapping_genes(capture_bed, gencode_genes_gff, ann_options):
    """
    Get gene identifiers (ENSG) that overlap each captured region.
    Filter genes and isoforms if ann_options is enabled
    """
    a = pybedtools.BedTool(capture_bed)
    b = pybedtools.BedTool(gencode_genes_gff)
    c = a.intersect(b, wao=True)

    genes_report = {"total_genes": 0, "protein_coding": 0, "coordinates": set()}
    genes = set()
    filter_genes = set(ann_options["filter_genes"])
    for result in c:
        gene_chr = result[4]
        gene_start = result[7]
        gene_end = result[8]
        if gene_chr != ".":
            info_dict = parse_gff_info(sep=";", info_field=result[12])
            gene_type = info_dict["gene_type"]
            if gene_type == "protein_coding":
                if ann_options["protein_coding"] == False:
                    continue
            elif "RNA" in gene_type:
                if ann_options["lnc_rna"] == False:
                    continue
            elif "pseudogene" in gene_type:
                if ann_options["pseudogenes"] == False:
                    continue
            else:
                continue
            gene_name = info_dict["gene_name"]
            if filter_genes:
                if not gene_name in filter_genes:
                    continue
            gene_key = "\t".join([gene_chr, gene_start, gene_end, gene_name])
            if not gene_name in genes:
                genes_report["total_genes"] += 1
                if info_dict["gene_type"] == "protein_coding":
                    genes_report["protein_coding"] += 1
            genes.add(gene_name)
            genes_report["coordinates"].add(gene_key)
    return genes_report


def get_gene_features(target_genes_bed, gencode_features_gff, ann_options):
    """
    Collect every GENCODE feature that belongs to a target gene.

    Equivalent to intersecting the target genes with the whole GENCODE GFF
    and keeping rows where the feature's gene_name is the intersected gene,
    but done in a single filtered pass (no bedtools, no per-row parsing of
    unrelated genes). Each output line is the 9 GFF columns plus the number
    of bases shared with the gene interval, like bedtools' -wao.
    """
    features_report = {
        "total_isoforms": 0,
        "features": [],
        "isoforms": set(),
        "exon_number": {},
    }

    # gene name -> [(chrom, bed_start, bed_end)]
    targets = defaultdict(list)
    with open(target_genes_bed) as f:
        for line in f:
            tmp = line.rstrip("\n").split("\t")
            if len(tmp) >= 4:
                targets[tmp[3]].append((tmp[0], int(tmp[1]), int(tmp[2])))

    gene_name_re = re.compile(r"(?:^|;)gene_name=([^;]*)")
    exon_number_dict = {}
    isoforms = features_report["isoforms"]
    features = features_report["features"]

    opener = gzip.open if str(gencode_features_gff).endswith(".gz") else open
    with opener(gencode_features_gff, "rt") as f:
        for line in f:
            if line[0] == "#":
                continue
            result = line.rstrip("\n").split("\t")
            if len(result) < 9:
                continue
            m = gene_name_re.search(result[8])
            if not m:
                continue
            intervals = targets.get(m.group(1))
            if not intervals:
                continue

            # GFF is 1-based, the gene BED intervals are used as 0-based
            feat_start = int(result[3]) - 1
            feat_end = int(result[4])
            # One output line per overlapping gene interval (as bedtools -wao
            # does); genes sharing a symbol can have several intervals.
            overlaps = []
            for chrom, g_start, g_end in intervals:
                if chrom != result[0]:
                    continue
                overlap = min(feat_end, g_end) - max(feat_start, g_start)
                if overlap > 0 and overlap not in overlaps:
                    overlaps.append(overlap)
            if not overlaps:
                continue

            feature = result[2]
            info_dict = parse_gff_info(";", result[8])
            exon_id = ""
            transcript_id = ""
            if "transcript_id" in info_dict:
                mt = re.match(r".*(?=\.)", info_dict["transcript_id"])
                if mt:
                    transcript_id = mt.group(0)
            if "exon_id" in info_dict:
                me = re.match(r"^(.*?)\_", info_dict["exon_id"])
                if me:
                    exon_id = me.group(1)

            if feature == "exon":
                exon_number = info_dict.get("exon_number", "")
                if not exon_id in exon_number_dict:
                    exon_number_dict[exon_id] = {}
                exon_number_dict[exon_id][transcript_id] = exon_number
            if feature == "gene" or feature == "transcript":
                continue
            gene_type = info_dict.get("gene_type", "")
            if gene_type == "protein_coding":
                if ann_options["protein_coding"] == False:
                    continue
            elif "RNA" in gene_type:
                if ann_options["lnc_rna"] == False:
                    continue
            elif "pseudogene" in gene_type:
                if ann_options["pseudogenes"] == False:
                    continue
            else:
                continue
            if "transcript_id" in info_dict:
                isoforms.add(info_dict["transcript_id"])
            line_start = "\t".join(result[:9]) + "\t"
            for overlap in overlaps:
                features.append(line_start + str(overlap))
    features_report["total_isoforms"] = len(isoforms)
    features_report["exon_number"] = exon_number_dict
    return features_report


def get_ensembl_refseq(gencode_refseq):
    """ """
    ensembl_refseq = defaultdict(dict)

    with gzip.open(gencode_refseq, "rt") as f:
        for line in f:
            line = line.rstrip("\n")
            tmp = line.split("\t")
            enst_full = tmp[0]
            refseq = tmp[1]
            m = re.match(r".*(?=\.)", enst_full)
            if m:
                enst = m.group(0)
            ensembl_refseq[enst] = defaultdict(dict)
            ensembl_refseq[enst]["enst_full"] = enst_full
            ensembl_refseq[enst]["refseq"] = refseq
    return ensembl_refseq


@lru_cache(maxsize=4)
def _read_mane_isoforms_cached(mane_gff, mtime):
    return _read_mane_isoforms(mane_gff)


def read_mane_isoforms(mane_gff):
    """Cached until the file changes; callers must not mutate the result."""
    return _read_mane_isoforms_cached(mane_gff, os.path.getmtime(mane_gff))


def _read_mane_isoforms(mane_gff):
    """ """
    mane_dict = defaultdict(dict)
    with gzip.open(mane_gff, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            line = line.rstrip("\n")
            tmp = line.split("\t")
            if len(tmp) < 9:
                continue
            info = tmp[8]
            info_dict = parse_gff_info(";", info)

            transcript_id = ""
            if "transcript_id" in info_dict:
                m = re.match(r"^(.*?)\_", info_dict["transcript_id"])
                transcript_id = info_dict["transcript_id"]
                if m:
                    transcript_id = m.group(1)

            transcript_id_noversion = ""
            if "transcript_id" in info_dict:
                m = re.match(r".*(?=\.)", transcript_id)
                if m:
                    transcript_id_noversion = m.group(0)
            refseq_id = ""

            if "Dbxref" in info_dict:
                refseq_id = info_dict["Dbxref"].replace("RefSeq:", "")
            mane_select = ""
            mane_plus_clinical = ""
            if "tag" in info_dict:
                tag = info_dict["tag"]
                if "MANE" in tag:
                    if "MANE_Select" in tag:
                        mane_select = refseq_id
                    if "MANE_Plus_Clinical" in tag:
                        mane_plus_clinical = refseq_id
            if not transcript_id_noversion in mane_dict:
                mane_dict[transcript_id_noversion] = defaultdict(dict)
                mane_dict[transcript_id_noversion]["MANE_Select"] = mane_select
                mane_dict[transcript_id_noversion][
                    "MANE_Plus_Clinical"
                ] = mane_plus_clinical
    return mane_dict


def read_lrg_isoforms(lrg_txt):
    """ """
    lrg_transcripts = defaultdict(dict)
    with open(lrg_txt) as f:
        for line in f:
            # Last modified: 30-03-2021@22:00:06
            # LRG	HGNC_SYMBOL	REFSEQ_GENOMIC	LRG_TRANSCRIPT	REFSEQ_TRANSCRIPT	ENSEMBL_TRANSCRIPT	CCDS
            # LRG_1	COL1A1	NG_007400.1	t1	NM_000088.3	ENST00000225964.10	CCDS11561.1
            if line.startswith("#"):
                continue
            tmp = line.split("\t")
            lrg_id = tmp[0]
            lrg_transcript = tmp[3]
            tmp_refseq = tmp[4].split(".")
            refseq_id = tmp_refseq[0]
            tmp_enst = tmp[5].split(".")
            enst_id = tmp_enst[0]
            if not enst_id in lrg_transcripts:
                lrg_transcripts[enst_id] = defaultdict(dict)
                lrg_transcripts[enst_id]["LRG_ID"] = lrg_id
                lrg_transcripts[enst_id]["LRG_TRANSCRIPT"] = lrg_transcript
        f.close()
    return lrg_transcripts


# NOTE: json.dump() always uses the pure-Python encoder; for the large files
# below json.dumps() + write() (C encoder) is several times faster.
def annotate_accessible_genes(
    genome_version,
    capture_bed,
    probegroup_bed,
    gencode_genes_gff,
    gencode_all_gff,
    ann_options,
):
    """
    BED is 0-based (chr 0 100)
    GFF3 is 1-based (chr 1 100)
    """
    annotation_report_dict = {
        "total_genes": 0,
        "protein_coding": 0,
        "pct_protein_coding": 0,
        "other_genes": 0,
        "total_isoforms": 0,
        "covered_isoforms": 0,
        "covered_exons": 0,
        "annotated_regions": 0,
        "unannotated_regions": 0,
    }
    mane_gff = current_app.config["MANE_GRCH37"]
    chrom_sizes = current_app.config["HG19_CHROMOSOMES"]
    if genome_version == "GRCh38/hg38":
        mane_gff = current_app.config["MANE_GRCH38"]
        chrom_sizes = current_app.config["HG38_CHROMOSOMES"]
    # Keys corresponds to ensembl transcripts, values to MANE Select/Plus clinical
    mane_isoforms: defaultdict(dict) = read_mane_isoforms(mane_gff)

    # Keys correspond to ensembl transcripts, values to lrg isoform
    lrg_isoforms: defaultdict(dict) = read_lrg_isoforms(
        current_app.config["LRG_TRANSCRIPTS"]
    )

    # Genes overlapping with the panel design
    genes_dict: defaultdict(dict) = get_overlapping_genes(
        capture_bed, gencode_genes_gff, ann_options
    )

    target_genes_tmp_bed = capture_bed.replace(".bed", ".tmp.only.genes.bed")
    o = open(target_genes_tmp_bed, "w")
    for coordinate in genes_dict["coordinates"]:
        o.write(coordinate + "\n")
    o.close()

    target_genes_bed = capture_bed.replace(".bed", ".only.genes.bed")
    cmd = f"sort -k1,1V -k2,2n -k3,3n {target_genes_tmp_bed} | uniq | cut -f 1,2,3,4 > {target_genes_bed}"
    p1 = subprocess.run(cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    os.remove(target_genes_tmp_bed)

    # Get individual genes features such as exon, CDS, UTR.
    features_dict = get_gene_features(target_genes_bed, gencode_all_gff, ann_options)


    annotation_report_dict["total_isoforms"] = features_dict["total_isoforms"]
    all_features_bed = capture_bed.replace(".bed", ".all.gene.features.bed")
    o = open(all_features_bed, "w")
    for exon in features_dict["features"]:
        o.write(exon + "\n")
    o.close()

    # Closest gene to each targeted region
    closest_genes_dict = defaultdict(list)
    if ann_options["close_genes"] == True:
        closest_genes_bed, closest_genes_dict = annotate_close_genes(
            capture_bed, gencode_genes_gff, chrom_sizes, ann_options
        )
    gene_structure = defaultdict(dict)

    # If the probegroup has been submitted get the value at each capture region.
    probegroup_summary = defaultdict(dict)
    if probegroup_bed:
        if os.path.isfile(probegroup_bed):
            with open(probegroup_bed) as f:
                for line in f:
                    line = line.rstrip("\n")
                    tmp = line.split("\t")
                    coordinates = f"{tmp[0]}\t{tmp[1]}\t{tmp[2]}"
                    probegroup_summary[coordinates] = tmp[-1]
            f.close()

    roi_summary = bed_to_dict(capture_bed)

    # Cached in-memory index (instead of one unindexed query per transcript)
    transcript_models = get_transcript_index()["by_enst"]

    a = pybedtools.BedTool(all_features_bed)
    b = pybedtools.BedTool(capture_bed)
    c = a.intersect(b, wao=True)

    for result in c:
        feature = result[2]
        if ann_options["UTR"] == False:
            if feature == "exon":
                continue
        info_dict = parse_gff_info(";", result[8])
        if not "gene_name" in info_dict and not ann_options["intergenic_regions"]:
            continue
        info_dict["feature"] = feature
        gene_name = info_dict["gene_name"]
        gene_id = ""

        if "gene_id" in info_dict:
            m = re.match(r"^(.*?)\_", info_dict["gene_id"])
            gene_id = info_dict["gene_id"]
            if m:
                gene_id = m.group(1)
        transcript_id = ""
        if "transcript_id" in info_dict:
            m = re.match(r"^(.*?)\_", info_dict["transcript_id"])
            transcript_id = info_dict["transcript_id"]
            if m:
                transcript_id = m.group(1)
        exon_id = ""
        if "exon_id" in info_dict:
            m = re.match(r"^(.*?)\_", info_dict["exon_id"])
            exon_id = info_dict["exon_id"]
            if m:
                exon_id = m.group(1)

        transcript_id_noversion = ""
        if "transcript_id" in info_dict:
            m = re.match(r".*(?=\.)", transcript_id)
            if m:
                transcript_id_noversion = m.group(0)
        gene_type = ""
        transcript_name = ""
        if "gene_type" in info_dict:
            gene_type = info_dict["gene_type"]
        if "transcript_name" in info_dict:
            transcript_name = info_dict["transcript_name"]

        protein_id = ""
        exon_number = ""
        # # exon_id = ""
        tag = ""
        
        if "exon_number" in info_dict:
            exon_number = info_dict["exon_number"]
            if exon_id in features_dict['exon_number']:
                exon_number_old = exon_number
                exon_number = features_dict['exon_number'][exon_id][transcript_id_noversion]
                #print(exon_number_old, exon_number)

        info_dict['exon_number'] = exon_number
        if "protein_id" in info_dict:
            protein_id = info_dict["protein_id"]
        if "tag" in info_dict:
            tag = info_dict["tag"]
        is_appris = 0
        if "appris_principal_1" in tag:
            is_appris = 1
        is_mane = 0
        if "MANE_Select" in tag:
            is_mane = 1
        is_canonical = 0
        if "canonical" in tag:
            is_canonical = 1
        is_basic = 0
        if "basic" in tag:
            is_basic = 1
        is_appris_longest = 0
        if "appris_candidate_longest" in tag:
            is_appris_longest = 1

        # From GENCODE feature coordinates
        exon_chr = result[0]
        exon_start = result[3]
        exon_end = result[4]
        feature_coordinates = f"{exon_chr}:{exon_start}-{exon_end}"
        info_dict["feature_coordinates"] = feature_coordinates

        # From panel regions coordinates
        region_chr = result[9]
        region_start = result[10]
        region_end = result[11]
        probegroup = result[12]
        info_dict["probegroup"] = probegroup

        # # BED format is 0-based ! 0-100 (BED) equals 1-100 (GFF)
        # if int(exon_start) - int(ann_options["five_prime_offset"]) < int(region_start):
        #     offset_start = region_start
        # else:
        #     offset_start = int(exon_start) - int(ann_options["five_prime_offset"]) - 1

        # if int(exon_end) + int(ann_options["three_prime_offset"]) > int(region_end):
        #     offset_end = region_end
        # else:
        #     offset_end = int(exon_end) + int(ann_options["three_prime_offset"])

        # if ann_options["all_capture_roi"]:
        #     offset_start = region_start
        #     offset_end = region_end

    # detect special probe-groups
        is_cnv     = "_CNV"     in probegroup
        is_fusion  = "_FUSION"  in probegroup
        is_promoter= "_PROMOTER"in probegroup
        is_snv = "_SNV" in probegroup

        if is_cnv or is_fusion or is_promoter:
            # for CNV / FUSION / PROMOTER, keep the *full* original ROI
            offset_start = region_start
            offset_end   = region_end
        elif ann_options.get("all_capture_roi"):
            # user explicitly asked for whole-ROI
            offset_start = region_start
            offset_end   = region_end
        else:
            # normal exon-centric padding
            five  = int(ann_options["five_prime_offset"])
            three = int(ann_options["three_prime_offset"])

            if int(exon_start) - five < int(region_start):
                offset_start = region_start
            else:
                offset_start = int(exon_start) - five - 1

            if int(exon_end) + three > int(region_end):
                offset_end = region_end
            else:
                offset_end = int(exon_end) + three


        offset_coordinates = f"{exon_chr}:{offset_start}-{offset_end}"
        info_dict["offset_coordinates"] = offset_coordinates

        region_coord = "\t".join(result[9:13])

        five_prime_bases = 0
        three_prime_bases = 0
        if int(exon_start) >= int(region_start):
            five_prime_bases = int(exon_start) - int(region_start)
        if int(region_end) >= int(exon_end):
            three_prime_bases = int(region_end) - int(exon_end)
        info_dict["five_prime_bases"] = five_prime_bases
        info_dict["three_prime_bases"] = three_prime_bases

        if not gene_name in gene_structure:
            gene_structure[gene_name] = defaultdict(dict)
            gene_structure[gene_name]["gene_name"] = gene_name
            gene_structure[gene_name]["gene_id"] = gene_id
            gene_structure[gene_name]["gene_type"] = gene_type
            gene_structure[gene_name]["protein_id"] = protein_id
            gene_structure[gene_name]["transcripts"] = defaultdict(dict)

        if not transcript_id in gene_structure[gene_name]["transcripts"]:
            t_model = transcript_models.get(transcript_id_noversion)

            external_refs = {
                "refseq_id": ".",
                "mane_select": ".",
                "mane_plus_clinical": ".",
                "lrg_id": ".",
                "lrg_transcript": ".",
            }

            if t_model:
                external_refs["refseq_id"] = t_model.Refseq_cds_complete
                external_refs["mane_select"] = t_model.Mane_select
                external_refs["mane_plus_clinical"] = t_model.Mane_plus_clinical
                external_refs["lrg_id"] = t_model.Lrg_id
                external_refs["lrg_transcript"] = t_model.Lrg_transcript

            gene_structure[gene_name]["transcripts"][transcript_id] = defaultdict(dict)
            gene_structure[gene_name]["transcripts"][transcript_id][
                "exons"
            ] = defaultdict(dict)
            gene_structure[gene_name]["transcripts"][transcript_id]["total_exons"] = 0
            gene_structure[gene_name]["transcripts"][transcript_id][
                "full_covered_exons"
            ] = 0
            gene_structure[gene_name]["transcripts"][transcript_id][
                "name"
            ] = transcript_name
            gene_structure[gene_name]["transcripts"][transcript_id][
                "is_appris"
            ] = is_appris
            gene_structure[gene_name]["transcripts"][transcript_id][
                "is_canonical"
            ] = is_canonical

            gene_structure[gene_name]["transcripts"][transcript_id][
                "is_basic"
            ] = is_basic
            gene_structure[gene_name]["transcripts"][transcript_id][
                "is_appris_longest"
            ] = is_appris_longest

            gene_structure[gene_name]["transcripts"][transcript_id]["is_mane"] = is_mane
            gene_structure[gene_name]["transcripts"][transcript_id]["basic"] = is_basic
            gene_structure[gene_name]["transcripts"][transcript_id][
                "gene_name"
            ] = gene_name
            
            gene_structure[gene_name]["transcripts"][transcript_id]["gene_id"] = gene_id
            gene_structure[gene_name]["transcripts"][transcript_id][
                "refseq"
            ] = external_refs["refseq_id"]
            gene_structure[gene_name]["transcripts"][transcript_id][
                "MANE_Select"
            ] = external_refs["mane_select"]
            gene_structure[gene_name]["transcripts"][transcript_id][
                "MANE_Plus_Clinical"
            ] = external_refs["mane_plus_clinical"]
            gene_structure[gene_name]["transcripts"][transcript_id][
                "LRG"
            ] = external_refs["lrg_id"]
            gene_structure[gene_name]["transcripts"][transcript_id][
                "LRG_t"
            ] = external_refs["lrg_transcript"]
            gene_structure[gene_name]["transcripts"][transcript_id][
                "transcript_id"
            ] = transcript_id

            gene_structure[gene_name]["transcripts"][transcript_id][
                "tag"
            ] = tag

            # Check MANE select and Mane plus clinical isoforms
            if transcript_id_noversion in mane_isoforms:
                gene_structure[gene_name]["transcripts"][transcript_id][
                    "MANE_Select"
                ] = mane_isoforms[transcript_id_noversion]["MANE_Select"]
                gene_structure[gene_name]["transcripts"][transcript_id][
                    "MANE_Plus_Clinical"
                ] = mane_isoforms[transcript_id_noversion]["MANE_Plus_Clinical"]

            # Check LRG isoform id's and transcript numbers
            if transcript_id_noversion in lrg_isoforms:
                gene_structure[gene_name]["transcripts"][transcript_id][
                    "LRG"
                ] = lrg_isoforms[transcript_id_noversion]["LRG_ID"]
                gene_structure[gene_name]["transcripts"][transcript_id][
                    "LRG_t"
                ] = lrg_isoforms[transcript_id_noversion]["LRG_TRANSCRIPT"]

        exon_coordinates = f"{result[0]}:{result[3]}-{result[4]}"
        if region_start == "-1" or region_end == "-1":
            pct_covered = 0
        else:
            pct_covered = get_exon_overlap(
                int(exon_start), int(exon_end), int(region_start), int(region_end)
            )
        if (
            not exon_id
            in gene_structure[gene_name]["transcripts"][transcript_id]["exons"]
        ):
            if ann_options["UTR"] == True:
                pct_covered = int(pct_covered)
                if feature == "exon":
                    if pct_covered >= 80:
                        gene_structure[gene_name]["transcripts"][transcript_id][
                            "full_covered_exons"
                        ] += 1
            else:
                pct_covered = int(pct_covered)
                if feature == "CDS":
                    if pct_covered >= 80:
                        gene_structure[gene_name]["transcripts"][transcript_id][
                            "full_covered_exons"
                        ] += 1
            gene_structure[gene_name]["transcripts"][transcript_id]["total_exons"] += 1
            gene_structure[gene_name]["transcripts"][transcript_id]["exons"][
                exon_id
            ] = defaultdict(dict)
            gene_structure[gene_name]["transcripts"][transcript_id]["exons"][exon_id][
                feature
            ] = defaultdict(dict)
            gene_structure[gene_name]["transcripts"][transcript_id]["exons"][exon_id][
                feature
            ]["exon_id"] = exon_id
            gene_structure[gene_name]["transcripts"][transcript_id]["exons"][exon_id][
                feature
            ]["coordinates"] = exon_coordinates
            gene_structure[gene_name]["transcripts"][transcript_id]["exons"][exon_id][
                feature
            ]["pct_covered"] = pct_covered
            gene_structure[gene_name]["transcripts"][transcript_id]["exons"][exon_id][
                feature
            ]["exon_number"] = exon_number
            gene_structure[gene_name]["transcripts"][transcript_id]["exons"][exon_id][
                feature
            ]["tag"] = tag
        else:
            if ann_options["UTR"] == True:
                if feature == "exon":
                    if pct_covered >= 80:
                        gene_structure[gene_name]["transcripts"][transcript_id][
                            "full_covered_exons"
                        ] += 1
            else:
                if feature == "CDS":
                    if pct_covered >= 80:
                        gene_structure[gene_name]["transcripts"][transcript_id][
                            "full_covered_exons"
                        ] += 1
            if (
                not feature
                in gene_structure[gene_name]["transcripts"][transcript_id]["exons"][
                    exon_id
                ]
            ):
                gene_structure[gene_name]["transcripts"][transcript_id]["exons"][
                    exon_id
                ][feature] = defaultdict(dict)

            gene_structure[gene_name]["transcripts"][transcript_id]["exons"][exon_id][
                feature
            ]["exon_id"] = exon_id
            gene_structure[gene_name]["transcripts"][transcript_id]["exons"][exon_id][
                feature
            ]["coordinates"] = exon_coordinates
            gene_structure[gene_name]["transcripts"][transcript_id]["exons"][exon_id][
                feature
            ]["pct_covered"] = pct_covered
            gene_structure[gene_name]["transcripts"][transcript_id]["exons"][exon_id][
                feature
            ]["exon_number"] = exon_number
            gene_structure[gene_name]["transcripts"][transcript_id]["exons"][exon_id][
                feature
            ]["tag"] = tag
            
        if region_coord in roi_summary and pct_covered >= 80:
            if feature == "exon":
                annotation_report_dict["covered_exons"] += 1
                roi_summary[region_coord].append(json.dumps(info_dict))
            if feature == "CDS":
                roi_summary[region_coord].append(json.dumps(info_dict))
            if "UTR" in feature:
                roi_summary[region_coord].append(json.dumps(info_dict))

    roi_summary_extended = defaultdict(dict)
    roi_summary_extended["annotated"] = []
    roi_summary_extended["non_annotated"] = []

    all_panel_features_bed = capture_bed.replace(".bed", ".all.panel.features.bed")
    o_bed = open(all_panel_features_bed, "w")
    for region in roi_summary:
        if not roi_summary[region]:
            tmp_region = region.split("\t")
            probegroup = tmp_region[3]
            info_dict = {
                "transcript_id": ".",
                "gene_name": ".",
                "exon_number": ".",
                "feature": ".",
                "offset_coordinates": f"{tmp_region[0]}:{tmp_region[1]}-{tmp_region[2]}",
            }
            info_dict["probegroup"] = probegroup
            roi_summary[region].append(json.dumps(info_dict))

            annotation_report_dict["unannotated_regions"] += 1
        else:
            annotation_report_dict["annotated_regions"] += 1
        o_bed.write(region + "\t" + str(roi_summary[region]) + "\n")

        tmp = region.split("\t")
        coordinate_str = f"{tmp[0]}:{tmp[1]}-{tmp[2]}"

        for item_str in roi_summary[region]:
            item_dict = json.loads(item_str)
            if item_dict:
                item_dict["is_annotated"] = "true"
                item_dict["region_id"] = coordinate_str
                item_dict["closest_genes"] = closest_genes_dict[coordinate_str]
                roi_summary_extended["annotated"].append(item_dict)
        if not roi_summary[region]:
            unnanon_dict = {
                "region_id": coordinate_str,
                "is_annotated": "false",
                "closest_genes": closest_genes_dict[coordinate_str],
            }
            roi_summary_extended["non_annotated"].append(unnanon_dict)
    o_bed.close()

    all_panel_features_json = capture_bed.replace(".bed", ".all.panel.features.json")
    with open(all_panel_features_json, "w") as jf:
        jf.write(json.dumps(roi_summary_extended))

    gene_structure, covered_isoforms = remove_non_captured_genes(gene_structure)

    # Rewrite gene_structure as a list of dicts
    new_gene_structure = {"genes": []}
    for gene in gene_structure:
        new_gene_structure["genes"].append(gene_structure[gene])

    gene_struct_json = capture_bed.replace(".bed", ".genes.transcripts.json")
    with open(gene_struct_json, "w") as outf:
        outf.write(json.dumps(new_gene_structure))

    # Compact copies used by the isoform selection page
    write_feature_caches(gene_struct_json, new_gene_structure)

    annotation_report_dict["covered_isoforms"] = covered_isoforms

    return annotation_report_dict, new_gene_structure


def remove_non_captured_genes(gene_dict):
    """ """
    total_transcripts_covered = 0
    genes_to_remove = []
    for gene in gene_dict:
        num_transcripts_covered = 0
        for transcript_id in gene_dict[gene]["transcripts"]:
            full_covered_exons = int(
                gene_dict[gene]["transcripts"][transcript_id]["full_covered_exons"]
            )
            if full_covered_exons > 0:
                num_transcripts_covered += 1
                total_transcripts_covered += 1
        if num_transcripts_covered == 0:
            # genes_to_remove.append(gene)
            pass
    for gene in genes_to_remove:
        del gene_dict[gene]
    return gene_dict, total_transcripts_covered


def annotate_close_genes(input_bed, gencode_genes, genome_chromosomes, ann_options):
    """
    Given a BED file of regions, a file of gene annotations, a list of chromosomes and a dictionary with annotation options,
    finds the closest gene to each region and returns a BED file and a dictionary of closest genes.
    """
    # Create a BedTool object from the input BED file
    a = pybedtools.BedTool(input_bed)

    # Create a BedTool object from the gene annotations file
    b = pybedtools.BedTool(gencode_genes)

    # Use the closest method to find the closest gene to each region
    # in the input BED file and save the results to a BED file
    closest_bed = a.closest(b, g=genome_chromosomes, d=True, k=10).saveas(
        input_bed.replace(".bed", ".closest.genes.bed")
    )

    closest_genes_dict = defaultdict(list)

    # Loop over each result in the closest gene BED file
    for result in closest_bed:
        # Extract the chromosome, start position, and end position of the region
        region_chr, region_start, region_end = result[0], int(result[1]), int(result[2])

        # Construct the region coordinate string
        region_coord = f"{region_chr}:{region_start}-{region_end}"

        # Parse the gene name and type from the GFF info field
        info_dict = parse_gff_info(sep=";", info_field=result[12])
        gene_name = info_dict.get("gene_name")
        gene_type = info_dict.get("gene_type")

        # Keep the gene only when its biotype is enabled in the annotation options
        gene_type = gene_type or ""
        if gene_type == "protein_coding":
            enabled = ann_options["protein_coding"]
        elif "RNA" in gene_type:
            enabled = ann_options["lnc_rna"]
        elif "pseudogene" in gene_type:
            enabled = ann_options["pseudogenes"]
        else:
            enabled = False
        if not enabled:
            continue

        # Extract the distance to the closest gene
        distance = int(result[-1])

        # Add the gene name and distance to the list of closest genes for this region
        entry_dict = {"gene_name": gene_name, "distance": distance}
        closest_genes_dict[region_coord].append(entry_dict)

    return closest_bed, closest_genes_dict
