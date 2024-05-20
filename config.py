import os
from pathlib import Path
from flask import current_app

main_dir = os.path.dirname(os.path.abspath(__file__))

APP_PORT = os.environ.get("APP_PORT")
PANEL_DB_DATA = os.environ.get("PANEL_DB_DATA")

# This is treated like a singleton
class Config(object):
    MAIN_DIR = main_dir
    DEBUG = True
    TESTING = True
    SECRET_KEY = "84u391jc834jcd8jcd"
    DB_NAME = "gene_panels"
    UPLOADS = "/app/data"
    WORKING_DIRECTORY = "/app/data"
    APP_PORT = APP_PORT
    MAX_INPUT_FILESIZE = 50 * 1024 * 1024
    SQLALCHEMY_DATABASE_URI = "sqlite:////app/panels_db/gene_panels.db"
    SQLALCHEMY_BINDS = {
        "genes_transcripts": "sqlite:////app/panels_db/gene_panels.db",
        "gene_panels": "sqlite:////app/panels_db/genes.db",
    }

    WTF_CSRF_SECRET_KEY = "a csrf secret key"
    PUBLIC_DIR = str(Path(main_dir) / "data")
    STATIC_URL_PATH = main_dir + "/app/wizard/static"
    STATIC_FOLDER = main_dir + "/app/wizard/static"
    HG19_CHROMOSOMES = str(Path(main_dir) / "app/wizard/resources/hg19.txt")
    HG38_CHROMOSOMES = str(Path(main_dir) / "app/wizard/resources/hg38.txt")

    GENCODE_ALL_FEATURES_HG19 = str(
        Path(main_dir)
        / "app/wizard/resources/GENCODE/hg19/gencode.v39lift37.annotation.gff3.gz"
    )
    GENCODE_ONLY_GENES_HG19 = str(
        Path(main_dir)
        / "app/wizard/resources/GENCODE/hg19/gencode.v39lift37.annotation.only.genes.gff3.gz"
    )

    GENCODE_ALL_FEATURES_HG38 = str(
        Path(main_dir)
        / "app/wizard/resources/GENCODE/hg38/gencode.v38.annotation.gff3.gz"
    )
    GENCODE_ONLY_GENES_HG38 = str(
        Path(main_dir)
        / "app/wizard/resources/GENCODE/hg38/gencode.v38.annotation.only.genes.gff3.gz"
    )

    MANE_HG19 = str(
        Path(main_dir)
        / "app/wizard/resources/MANE/hg19/MANE.hg19.v0.95.select_ensembl_genomic.gff.gz"
    )
    MANE_GRCH37 = (
        main_dir
        + "/app/wizard/resources/MANE/1.0/GRCh37/MANE.GRCh37.v1.0.ensembl_genomic.gff.gz"
    )
    MANE_GRCH38 = (
        main_dir
        + "/app/wizard/resources/MANE/1.0/GRCh38/MANE.GRCh38.v1.0.ensembl_genomic.gff.gz"
    )
    ENSEMBL_GRCH37 = (
        main_dir
        + "/app/wizard/resources/ENSEMBL/105/GRCh37/MANE.GRCh38.v1.0.ensembl_genomic.gff.gz"
    )
    ENSEMBL_GRCH38 = (
        main_dir
        + "/app/wizard/resources/ENSEMBL/105/GRCh38/MANE.GRCh38.v1.0.ensembl_genomic.gff.gz"
    )
    LRG_TRANSCRIPTS = (
        main_dir + "/app/wizard/resources/LRG/1.10/list_LRGs_transcripts_xrefs.txt"
    )
    GENE_SYNONYMS = (
        main_dir + "/app/wizard/resources/gene_synonyms/gene_synonyms_20230511.gz"
    )

    TEMPLATES_AUTO_RELOAD = True


class DevelopmentConfig(Config):
    pass


class ProductionConfig(Config):
    pass
