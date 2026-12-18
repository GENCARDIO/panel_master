from flask import Flask
from flask import Blueprint
from flask_sqlalchemy import SQLAlchemy
from hashlib import md5
from flask import request, render_template, url_for, redirect, flash, session
from flask_pymongo import PyMongo
from config import DevelopmentConfig
from app.models import db

# Importing packages
from app.api.api import api_bp
from app.wizard.gene_panels import wizard_bp


# db = SQLAlchemy()
def create_app():
    app = Flask(__name__)
    app.config.from_object(DevelopmentConfig)
    app.static_url_path = app.config["STATIC_FOLDER"]
    app.static_folder = app.config["STATIC_FOLDER"]

    db.init_app(app)

    app.register_blueprint(api_bp)
    app.register_blueprint(wizard_bp)

    # Add PANELS.RESOURCES_JSON when missing and backfill resource provenance
    from app.models import Panel
    from app.wizard.resources import ensure_schema_and_backfill

    with app.app_context():
        try:
            ensure_schema_and_backfill(db, Panel)
        except Exception:
            app.logger.exception("Could not migrate/backfill panel resource metadata")

    return app
