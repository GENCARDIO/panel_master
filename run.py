import os
import sys
import time
import sqlite3
from flask import Flask
from flask import request, render_template, url_for, redirect, flash
from flask_sqlalchemy import SQLAlchemy
from app import create_app
from config import Config

app = create_app()

if __name__ == "__main__":
    app.run(debug=True, host="0.0.0.0", port=Config.APP_PORT)
