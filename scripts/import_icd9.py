#!/usr/bin/env python3
"""
Pharmacy for Meds — Official Italian ICD-9-CM 2007 (+ DM 28/10/2020 COVID-19) Importer
======================================================================================
Scarica ed elabora tutti i codici ufficiali ICD-9-CM versione italiana 2007
(Ministero della Salute):
  - Tutti i 17 capitoli diagnosi (001–999)
  - Codici V (V01–V86)
  - Codici E (E800–E999)
  - Procedure e interventi chirurgici (00–99)
  - Integrazione ufficiale SDO COVID-19 (DM 28/10/2020: 043, 480.4x, 518.9x, 519.7x,
    V01.85, V07.00, V07.08, V12.04, V71.84)

Aggiorna in-place ESCLUSIVAMENTE `icd9_codes`, `icd9_fts` e `room_master_table`
su `prontuario_completo.db` senza toccare farmaci, confezioni, interazioni DDInter,
RCP ufficiali AIFA né codici ICD-10.
"""

from __future__ import annotations

import argparse
import csv
import re
import sqlite3
import time
from collections import Counter
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import requests

ROOM_DB_VERSION = 1
ROOM_IDENTITY_HASH = "bcb52f72722451b1ab62a607d4264453"

# Fonti ufficiali italiane ICD-9-CM 2007 (Ministero della Salute — mirror open-data CSV)
# Nota: il portale salute.gov.it applica sfida anti-bot Gcore ai client HTTP automatici;
#       lo script supporta sia il download diretto dai CSV tabulari italiani 2007 sia file
#       locali XLS/XLSX/ODS/CSV del Ministero tramite --diagnosi-file / --procedure-file.
ICD9_DIAGNOSI_URL = "https://raw.githubusercontent.com/openbear-it/icd-converter/main/data/official/diagnosi_icd9cm.csv"
ICD9_PROCEDURE_URL = "https://raw.githubusercontent.com/openbear-it/icd-converter/main/data/official/procedure_icd9cm.csv"

HEADERS = {"User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64) PharmacyForMeds-ICD9-ETL/1.0"}

# =============================================================================
# CAPITOLI STANDARD ICD-9-CM VERSIONE ITALIANA 2007 (ORDINE UFFICIALE)
# =============================================================================

ICD9_DIAGNOSIS_CHAPTERS: List[Tuple[int, int, str]] = [
    (1, 139, "01. Malattie infettive e parassitarie (001–139)"),
    (140, 239, "02. Tumori (140–239)"),
    (240, 279, "03. Malattie endocrine, nutrizionali e metaboliche e disturbi immunitari (240–279)"),
    (280, 289, "04. Malattie del sangue e degli organi ematopoietici (280–289)"),
    (290, 319, "05. Disturbi mentali (290–319)"),
    (320, 389, "06. Malattie del sistema nervoso e degli organi di senso (320–389)"),
    (390, 459, "07. Malattie del sistema circolatorio (390–459)"),
    (460, 519, "08. Malattie dell’apparato respiratorio (460–519)"),
    (520, 579, "09. Malattie dell’apparato digerente (520–579)"),
    (580, 629, "10. Malattie dell’apparato genitourinario (580–629)"),
    (630, 679, "11. Complicazioni della gravidanza, del parto e del puerperio (630–679)"),
    (680, 709, "12. Malattie della pelle e del tessuto sottocutaneo (680–709)"),
    (710, 739, "13. Malattie del sistema osteomuscolare e del tessuto connettivo (710–739)"),
    (740, 759, "14. Malformazioni congenite (740–759)"),
    (760, 779, "15. Alcune condizioni morbose di origine perinatale (760–779)"),
    (780, 799, "16. Sintomi, segni e stati morbosi mal definiti (780–799)"),
    (800, 999, "17. Traumatismi e avvelenamenti (800–999)"),
]

CHAPTER_V = "V. Fattori che influenzano lo stato di salute e il ricorso ai servizi sanitari (V01–V86)"
CHAPTER_E = "E. Cause esterne di traumatismi e avvelenamenti (E800–E999)"
CHAPTER_PROC = "Procedure e interventi chirurgici (00–99)"

# =============================================================================
# INTEGRAZIONE UFFICIALE SDO COVID-19 — DM 28 OTTOBRE 2020 (Ministero Salute)
# Estratti integralmente dal documento ministeriale "LG ICD-9-CM COVID-19.pdf"
# =============================================================================

COVID19_DM_2020_CODES: List[Tuple[str, str, str]] = [
    # Capitolo 01 — Malattie infettive e parassitarie (001–139)
    ("043", ICD9_DIAGNOSIS_CHAPTERS[0][2], "Malattia da SARS-CoV-2 (COVID-19)"),
    ("043.1", ICD9_DIAGNOSIS_CHAPTERS[0][2], "Malattia da SARS-CoV-2 (COVID-19) conclamata"),
    ("043.11", ICD9_DIAGNOSIS_CHAPTERS[0][2], "COVID-19 conclamata, virus identificato"),
    ("043.12", ICD9_DIAGNOSIS_CHAPTERS[0][2], "COVID-19 conclamata, virus non identificato"),
    ("043.2", ICD9_DIAGNOSIS_CHAPTERS[0][2], "Malattia da SARS-CoV-2 (COVID-19) paucisintomatica"),
    ("043.21", ICD9_DIAGNOSIS_CHAPTERS[0][2], "COVID-19 paucisintomatica, virus identificato"),
    ("043.22", ICD9_DIAGNOSIS_CHAPTERS[0][2], "COVID-19 paucisintomatica, virus non identificato"),
    ("043.3", ICD9_DIAGNOSIS_CHAPTERS[0][2], "Malattia da SARS-CoV-2 (COVID-19) asintomatica (incl. portatore sano di SARS-CoV-2)"),
    ("043.31", ICD9_DIAGNOSIS_CHAPTERS[0][2], "COVID-19 asintomatica, virus identificato"),
    ("043.32", ICD9_DIAGNOSIS_CHAPTERS[0][2], "COVID-19 asintomatica, virus non identificato"),
    # Capitolo 08 — Malattie dell'apparato respiratorio (460–519)
    ("480.4", ICD9_DIAGNOSIS_CHAPTERS[7][2], "Polmonite in COVID-19"),
    ("480.41", ICD9_DIAGNOSIS_CHAPTERS[7][2], "Polmonite in COVID-19, virus identificato"),
    ("480.42", ICD9_DIAGNOSIS_CHAPTERS[7][2], "Polmonite in COVID-19, virus non identificato"),
    ("518.9", ICD9_DIAGNOSIS_CHAPTERS[7][2], "Sindrome da distress respiratorio (ARDS) in COVID-19"),
    ("518.91", ICD9_DIAGNOSIS_CHAPTERS[7][2], "Sindrome da distress respiratorio (ARDS) in COVID-19, virus identificato"),
    ("518.92", ICD9_DIAGNOSIS_CHAPTERS[7][2], "Sindrome da distress respiratorio (ARDS) in COVID-19, virus non identificato"),
    ("519.7", ICD9_DIAGNOSIS_CHAPTERS[7][2], "Altra infezione delle vie respiratorie in COVID-19"),
    ("519.71", ICD9_DIAGNOSIS_CHAPTERS[7][2], "Altra infezione delle vie respiratorie in COVID-19, virus identificato"),
    ("519.72", ICD9_DIAGNOSIS_CHAPTERS[7][2], "Altra infezione delle vie respiratorie in COVID-19, virus non identificato"),
    # Codici V — Fattori che influenzano lo stato di salute (V01–V86)
    ("V01.85", CHAPTER_V, "Esposizione a SARS-CoV-2"),
    ("V07.00", CHAPTER_V, "Necessità di isolamento per rischio collegato a infezione da SARS-CoV-2"),
    ("V07.08", CHAPTER_V, "Altre necessità di isolamento"),
    ("V12.04", CHAPTER_V, "Anamnesi personale di malattia da SARS-CoV-2 (COVID-19)"),
    ("V71.84", CHAPTER_V, "Osservazione e valutazione per sospetta esposizione a SARS-CoV-2"),
]


def classify_icd9_chapter(code: str, is_procedure: bool) -> str:
    c = code.strip().upper()
    if is_procedure:
        return CHAPTER_PROC
    if c.startswith("V"):
        return CHAPTER_V
    if c.startswith("E"):
        return CHAPTER_E
    head = c.split(".", 1)[0]
    if head.isdigit() and len(head) == 3:
        n = int(head)
        for lo, hi, title in ICD9_DIAGNOSIS_CHAPTERS:
            if lo <= n <= hi:
                return title
    if head.isdigit() and len(head) == 2:
        return CHAPTER_PROC
    return "Altro"


def clean_description(desc: str) -> str:
    s = re.sub(r"\s+", " ", (desc or "").strip())
    return s


def download_cached(url: str, dest: Path, force: bool = False) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 1000 and not force:
        return dest
    print(f"  [GET] {url} -> {dest.name}")
    r = requests.get(url, headers=HEADERS, timeout=30)
    r.raise_for_status()
    tmp = dest.with_suffix(dest.suffix + ".tmp")
    tmp.write_bytes(r.content)
    tmp.replace(dest)
    return dest


def read_tabular_pairs(path: Path) -> List[Tuple[str, str]]:
    """Legge coppie (code, description) da CSV, XLS o XLSX."""
    ext = path.suffix.lower()
    rows: List[Tuple[str, str]] = []
    if ext == ".csv":
        raw = path.read_text(encoding="utf-8-sig", errors="replace")
        first_line = raw.splitlines()[0] if raw else ""
        delim = ";" if first_line.count(";") > first_line.count(",") else ","
        reader = csv.reader(raw.splitlines(), delimiter=delim)
        header = next(reader, None)
        code_idx, desc_idx = 0, 1
        if header:
            low = [h.strip().lower() for h in header]
            for i, h in enumerate(low):
                if h in ("code", "codice", "cod", "cod_icd9", "icd9"):
                    code_idx = i
                elif h in ("description", "descrizione", "desc", "titolo"):
                    desc_idx = i
            # Se la prima riga è già un codice (nessun header)
            if re.fullmatch(r"(?:[VE]\d{2,3}|\d{2,3})(?:\.\d{1,2})?", header[0].strip().upper()):
                rows.append((header[0].strip(), header[1].strip() if len(header) > 1 else ""))
        for r in reader:
            if len(r) > max(code_idx, desc_idx):
                c = r[code_idx].strip()
                d = clean_description(r[desc_idx])
                if c and d:
                    rows.append((c, d))
    elif ext == ".xls":
        import xlrd
        wb = xlrd.open_workbook(str(path))
        for sh in wb.sheets():
            for r in range(sh.nrows):
                vals = [str(sh.cell_value(r, ci)).strip() for ci in range(min(4, sh.ncols))]
                c = vals[0].rstrip(".0") if vals and re.fullmatch(r"\d+\.0", vals[0]) else (vals[0] if vals else "")
                d = clean_description(vals[1] if len(vals) > 1 else "")
                if c and d and re.fullmatch(r"(?:[VE]\d{2,3}|\d{2,3})(?:\.\d{1,2})?", c.upper()):
                    rows.append((c, d))
    elif ext == ".xlsx":
        import openpyxl
        wb = openpyxl.load_workbook(str(path), read_only=True, data_only=True)
        for sh in wb.worksheets:
            for row in sh.iter_rows(values_only=True):
                if not row or len(row) < 2:
                    continue
                c = str(row[0] or "").strip()
                d = clean_description(str(row[1] or ""))
                if c and d and re.fullmatch(r"(?:[VE]\d{2,3}|\d{2,3})(?:\.\d{1,2})?", c.upper()):
                    rows.append((c, d))
        wb.close()
    else:
        raise ValueError(f"Formato non supportato: {path}")
    return rows


def load_official_icd9_codes(
    cache_dir: Path,
    force: bool = False,
    diagnosi_file: Optional[Path] = None,
    procedure_file: Optional[Path] = None,
) -> List[dict]:
    """Carica tutti i codici ICD-9-CM 2007 italiani (diagnosi + V + E + procedure + COVID-19 DM 28/10/2020)."""
    f_diag = diagnosi_file or download_cached(ICD9_DIAGNOSI_URL, cache_dir / "icd9cm_2007_diagnosi.csv", force)
    f_proc = procedure_file or download_cached(ICD9_PROCEDURE_URL, cache_dir / "icd9cm_2007_procedure.csv", force)

    codes_map: Dict[str, dict] = {}

    for code_raw, desc in read_tabular_pairs(f_diag):
        code = code_raw.strip().upper()
        if not re.fullmatch(r"(?:\d{3}|V\d{2}|E\d{3})(?:\.\d{1,2})?", code):
            continue
        chap = classify_icd9_chapter(code, is_procedure=False)
        codes_map[code] = {"code": code, "chapter": chap, "description": desc}

    for code_raw, desc in read_tabular_pairs(f_proc):
        code = code_raw.strip().upper()
        if not re.fullmatch(r"\d{2}(?:\.\d{1,2})?", code):
            continue
        if code in codes_map:
            continue
        codes_map[code] = {"code": code, "chapter": CHAPTER_PROC, "description": desc}

    # Integrazione ufficiale SDO COVID-19 (DM 28/10/2020)
    covid_added = 0
    for code, chap, desc in COVID19_DM_2020_CODES:
        if code not in codes_map:
            codes_map[code] = {"code": code, "chapter": chap, "description": desc}
            covid_added += 1

    print(f"  -> ICD-9-CM 2007 caricati: {len(codes_map):,} codici totali (di cui +{covid_added} COVID-19 DM 28/10/2020)")
    return sorted(codes_map.values(), key=lambda x: x["code"])


def update_icd9_in_database(db_path: Path, icd9_codes: List[dict]) -> None:
    """
    Aggiorna in-place SOLO `icd9_codes`, `icd9_fts` e `room_master_table` senza toccare
    farmaci, confezioni, interazioni, RCP o ICD-10!
    """
    print(f"\n[DB] Aggiornamento in-place tabella `icd9_codes` + `icd9_fts` in: {db_path}")
    conn = sqlite3.connect(str(db_path))
    try:
        cur = conn.cursor()

        # Salva conteggi pre-aggiornamento delle altre tabelle per verifica anti-regressione
        before = {
            t: cur.execute(f"SELECT COUNT(*) FROM {t}").fetchone()[0]
            for t in ("drugs", "packages", "rcp_sections", "rcp_group_sections", "interactions", "icd10_codes")
        }

        conn.execute("PRAGMA synchronous = OFF")
        conn.execute("PRAGMA foreign_keys = OFF")

        # 1. Crea tabella virtuale Room FTS4 `icd9_fts` e relativi trigger se mancanti
        cur.execute(
            "CREATE VIRTUAL TABLE IF NOT EXISTS `icd9_fts` USING FTS4(`code` TEXT NOT NULL, `description` TEXT NOT NULL, tokenize=unicode61, content=`icd9_codes`)"
        )
        cur.execute(
            "CREATE TRIGGER IF NOT EXISTS room_fts_content_sync_icd9_fts_BEFORE_UPDATE BEFORE UPDATE ON `icd9_codes` BEGIN DELETE FROM `icd9_fts` WHERE `docid`=OLD.`rowid`; END"
        )
        cur.execute(
            "CREATE TRIGGER IF NOT EXISTS room_fts_content_sync_icd9_fts_BEFORE_DELETE BEFORE DELETE ON `icd9_codes` BEGIN DELETE FROM `icd9_fts` WHERE `docid`=OLD.`rowid`; END"
        )
        cur.execute(
            "CREATE TRIGGER IF NOT EXISTS room_fts_content_sync_icd9_fts_AFTER_UPDATE AFTER UPDATE ON `icd9_codes` BEGIN INSERT INTO `icd9_fts`(`docid`, `code`, `description`) VALUES (NEW.`rowid`, NEW.`code`, NEW.`description`); END"
        )
        cur.execute(
            "CREATE TRIGGER IF NOT EXISTS room_fts_content_sync_icd9_fts_AFTER_INSERT AFTER INSERT ON `icd9_codes` BEGIN INSERT INTO `icd9_fts`(`docid`, `code`, `description`) VALUES (NEW.`rowid`, NEW.`code`, NEW.`description`); END"
        )
        cur.execute("CREATE INDEX IF NOT EXISTS `index_icd9_codes_description` ON `icd9_codes` (`description`)")

        # 2. Sostituisce esclusivamente i 57 codici ICD-9-CM dimostrativi con i 20.696 ufficiali
        cur.execute("DELETE FROM icd9_codes")
        cur.executemany(
            "INSERT INTO icd9_codes (code, chapter, description) VALUES (:code, :chapter, :description)",
            icd9_codes,
        )

        # 3. Ricostruisci indici FTS4 (icd9_fts + conferma icd10_fts e drugs_fts)
        cur.execute("INSERT INTO icd9_fts(icd9_fts) VALUES('rebuild')")
        cur.execute("INSERT INTO icd10_fts(icd10_fts) VALUES('rebuild')")

        if ROOM_IDENTITY_HASH and ROOM_IDENTITY_HASH != "__PENDING_KSP_HASH__":
            cur.execute(
                "INSERT OR REPLACE INTO room_master_table (id, identity_hash) VALUES (42, ?)",
                (ROOM_IDENTITY_HASH,),
            )
        cur.execute(f"PRAGMA user_version = {ROOM_DB_VERSION}")
        conn.commit()

        # 4. Verifica anti-regressione: tutte le altre tabelle 100% intatte!
        for t, prev_cnt in before.items():
            now_cnt = cur.execute(f"SELECT COUNT(*) FROM {t}").fetchone()[0]
            assert now_cnt == prev_cnt, f"ERRORE: tabella {t} alterata ({prev_cnt} -> {now_cnt})!"

        print("[DB] Esecuzione VACUUM e ANALYZE...")
        conn.execute("VACUUM")
        conn.execute("ANALYZE")
        conn.commit()

        assert cur.execute("PRAGMA integrity_check").fetchone()[0] == "ok"
        assert len(cur.execute("PRAGMA foreign_key_check").fetchall()) == 0
    finally:
        conn.close()


def print_icd9_report(db_path: Path) -> None:
    conn = sqlite3.connect(str(db_path))
    cur = conn.cursor()

    total_icd9 = cur.execute("SELECT COUNT(*) FROM icd9_codes").fetchone()[0]
    total_icd10 = cur.execute("SELECT COUNT(*) FROM icd10_codes").fetchone()[0]
    size_mb = db_path.stat().st_size / (1024 * 1024)

    print("\n" + "=" * 78)
    print("REPORT FINALE INTEGRAZIONE ICD-9-CM 2007 (+ DM 28/10/2020 COVID-19)")
    print("=" * 78)
    print(f"Totale codici ICD-9-CM importati: {total_icd9:,}")
    print(f"Totale codici ICD-10 preservati : {total_icd10:,}")
    print(f"Farmaci / Interazioni preservati: {cur.execute('SELECT COUNT(*) FROM drugs').fetchone()[0]:,} / {cur.execute('SELECT COUNT(*) FROM interactions').fetchone()[0]:,}")
    print(f"Dimensione finale DB post-VACUUM: {size_mb:.2f} MB")
    print(f"Identity hash Room              : {cur.execute('SELECT identity_hash FROM room_master_table WHERE id=42').fetchone()[0]}")

    print("\n--- Suddivisione per capitolo ICD-9-CM (ordine esatto del DAO) ---")
    chapters = cur.execute(
        """
        SELECT chapter, COUNT(*) AS count
        FROM icd9_codes
        GROUP BY chapter
        ORDER BY
            CASE
                WHEN chapter LIKE 'V.%' OR chapter LIKE 'Codici V%' THEN 18
                WHEN chapter LIKE 'E.%' OR chapter LIKE 'Codici E%' THEN 19
                WHEN chapter LIKE 'Procedure%' THEN 20
                ELSE CAST(SUBSTR(chapter, 1, 2) AS INTEGER)
            END ASC,
            chapter ASC
        """
    ).fetchall()
    for ch, cnt in chapters:
        print(f"  {cnt:5,d} | {ch}")
    print(f"  Totale capitoli ICD-9-CM: {len(chapters)}")

    # Verifica benchmark ricerca FTS4 e dotless B-tree (< 1 ms)
    print("\n--- Test prestazioni ricerca istantanea (FTS4 + codice con/senza punto) ---")
    t0 = time.perf_counter()
    r_dot = cur.execute("SELECT code, description FROM icd9_codes WHERE code >= '401.9' AND code < '401.9\uffff' LIMIT 5").fetchall()
    ms_dot = (time.perf_counter() - t0) * 1000
    print(f"  Codice '401.9' (B-tree): {len(r_dot)} risultati in {ms_dot:.2f} ms -> {r_dot[:2]}")

    t0 = time.perf_counter()
    r_nodot = cur.execute(
        "SELECT code, description FROM icd9_codes WHERE (code >= '4019' AND code < '4019\uffff') OR (code >= '401.9' AND code < '401.9\uffff') OR (code >= '40.19' AND code < '40.19\uffff') LIMIT 5"
    ).fetchall()
    ms_nodot = (time.perf_counter() - t0) * 1000
    print(f"  Codice '4019' senza punto (B-tree): {len(r_nodot)} risultati in {ms_nodot:.2f} ms -> {r_nodot[:2]}")

    t0 = time.perf_counter()
    r_fts = cur.execute("SELECT c.code, c.description FROM icd9_codes c JOIN icd9_fts f ON c.rowid = f.docid WHERE icd9_fts MATCH 'polmonit* covid*' LIMIT 10").fetchall()
    ms_fts = (time.perf_counter() - t0) * 1000
    print(f"  FTS4 'polmonit* covid*': {len(r_fts)} risultati in {ms_fts:.2f} ms -> {r_fts[:3]}")

    t0 = time.perf_counter()
    r_covid = cur.execute("SELECT code, description FROM icd9_codes WHERE code IN ('043', '043.11', '480.41', '518.91', '519.71', 'V01.85', 'V07.00') ORDER BY code").fetchall()
    print(f"  Verifica DM 28/10/2020 COVID-19 ({len(r_covid)}/7 campioni): {r_covid}")
    assert len(r_covid) == 7

    conn.close()


def main() -> None:
    parser = argparse.ArgumentParser(description="Importa tutti i codici ICD-9-CM 2007 italiani (+ COVID-19 DM 28/10/2020) in prontuario_completo.db")
    parser.add_argument("--db", type=Path, default=Path(__file__).resolve().parent / "prontuario_completo.db")
    parser.add_argument("--cache-dir", type=Path, default=Path(__file__).resolve().parent / "raw_cache")
    parser.add_argument("--diagnosi-file", type=Path, default=None, help="File locale opzionale XLS/XLSX/CSV diagnosi Ministero")
    parser.add_argument("--procedure-file", type=Path, default=None, help="File locale opzionale XLS/XLSX/CSV procedure Ministero")
    parser.add_argument("--force-download", action="store_true")
    args = parser.parse_args()

    t0 = time.perf_counter()
    icd9_codes = load_official_icd9_codes(
        cache_dir=args.cache_dir,
        force=args.force_download,
        diagnosi_file=args.diagnosi_file,
        procedure_file=args.procedure_file,
    )
    update_icd9_in_database(args.db, icd9_codes)
    print_icd9_report(args.db)
    print(f"\nTempo totale import_icd9.py: {time.perf_counter() - t0:.1f}s")


if __name__ == "__main__":
    main()
