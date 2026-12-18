import json
from flask import Flask
from flask import Blueprint
from flask_sqlalchemy import SQLAlchemy

db = SQLAlchemy()


class TranscriptModels(db.Model):
    __bind_key__ = "gene_panels"
    __tablename__ = "TRANSCRIPT_MODELS"
    Id = db.Column(db.Integer, primary_key=True, autoincrement=True)
    Gene_symbol = db.Column(db.String(20))
    Enst_id = db.Column(db.String(20))
    Ensp_id = db.Column(db.String(20))
    Refseq_cds_complete = db.Column(db.String(20))
    Refseq_protein_id = db.Column(db.String(20))
    Mane_select = db.Column(db.String(20))
    Mane_plus_clinical = db.Column(db.String(20))
    Lrg_id = db.Column(db.String(20))
    Lrg_transcript = db.Column(db.String(20))


class Panel(db.Model):
    __tablename__ = "PANELS"
    Id = db.Column(db.Integer, primary_key=True, autoincrement=True)
    Panel_id = db.Column(db.String(20))
    Panel_ext1_id = db.Column(db.String(20))
    Panel_ext2_id = db.Column(db.String(20))
    Elid = db.Column(db.String(20))
    Panel_capture_bed = db.Column(db.String(20))
    Panel_version = db.Column(db.String(20))
    Genome_version = db.Column(db.String(20))
    Last_modified = db.Column(db.String(20))
    Genes = db.Column(db.String(20), nullable=True)
    Features_json = db.Column(db.String(20), nullable=True)
    Roi_json = db.Column(db.String(20), nullable=True)
    Sel_json = db.Column(db.String(20), nullable=True)
    Panel_summary_json = db.Column(db.String(20), nullable=True)
    Analysis_bed = db.Column(db.String(20), nullable=True)
    Analysis_json = db.Column(db.String(20), nullable=True)
    Variant_analysis = db.Column(db.String(20), nullable=True)
    QC_json = db.Column(db.String(20), nullable=True)
    # Versions of GENCODE/MANE/LRG/... used to annotate the panel (JSON)
    Resources_json = db.Column(db.String, nullable=True)

    def serialize(self):
        return {
            "Panel_id": self.Panel_id,
            "Panel_ext1_id": self.Panel_ext1_id,
            "Panel_ext2_id": self.Panel_ext2_id,
            "Elid": self.Elid,
            "Panel_version": self.Panel_version,
            "Genome_version": self.Genome_version,
            "Last_modified": self.Last_modified,
            "Genes": self.Genes,
            "Features_json": self.Features_json,
            "Roi_json": self.Roi_json,
            "Sel_json": self.Sel_json,
            "Panel_summary_json": self.Panel_summary_json,
            "Capture_bed": self.Panel_capture_bed,
            "Analysis_bed": self.Analysis_bed,
            "Analysis_json": self.Analysis_json,
            "Variant_analysis": self.Variant_analysis,
            "QC_json": self.QC_json,
            "Resources": json.loads(self.Resources_json) if self.Resources_json else None,
        }


class Subpanel(db.Model):
    __tablename__ = "SUBPANELS"
    Id = db.Column(db.Integer, primary_key=True, autoincrement=True)
    Subpanel_id = db.Column(db.String(20))
    Subpanel_ext1_id = db.Column(db.String(20))
    Subpanel_ext2_id = db.Column(db.String(20))
    Origin_panel_id = db.Column(db.String(20))
    Origin_panel_version = db.Column(db.String(20))
    Genes = db.Column(db.String(20))
    Project = db.Column(db.String(20))
    Last_modified = db.Column(db.String(20))

    def serialize(self):
        return {
            "Subpanel_id": self.Subpanel_id,
            "Subpanel_ext1_id": self.Subpanel_ext1_id,
            "Subpanel_ext2_id": self.Subpanel_ext2_id,
            "Origin_panel_id": self.Origin_panel_id,
            "Origin_panel_version": self.Origin_panel_version,
            "Last_modified": self.Last_modified,
            "Genes": self.Genes,
            "Project": self.Project,
        }
