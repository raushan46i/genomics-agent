"""SQLite: kis tool ne kaunsa output kahan banaya (files folders mein rehti hain)."""
import sqlite3
from pathlib import Path


def connect(db_path):
    Path(db_path).parent.mkdir(parents=True, exist_ok=True)
    db = sqlite3.connect(db_path)
    db.execute("""CREATE TABLE IF NOT EXISTS artifacts(
        id INTEGER PRIMARY KEY, tool TEXT, type TEXT, path TEXT,
        chrom TEXT, source TEXT, created_at TEXT DEFAULT CURRENT_TIMESTAMP)""")
    return db


def save(db_path, tool, dtype, path, chrom, source="pipeline"):
    db = connect(db_path)
    db.execute("INSERT INTO artifacts(tool,type,path,chrom,source) VALUES(?,?,?,?,?)",
               (tool, dtype, str(path), str(chrom), source))
    db.commit(); db.close()


def latest(db_path, dtype, chrom):
    db = connect(db_path)
    row = db.execute("SELECT path FROM artifacts WHERE type=? AND chrom=? "
                     "ORDER BY id DESC LIMIT 1", (dtype, str(chrom))).fetchone()
    db.close()
    return row[0] if row else None


def listing(db_path):
    db = connect(db_path)
    rows = db.execute("SELECT id,tool,type,chrom,source,created_at,path FROM artifacts "
                      "ORDER BY id").fetchall()
    db.close()
    return rows
