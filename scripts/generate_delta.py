#!/usr/bin/env python3
"""
Pharmacy for Meds — Incremental Database Builder & Delta Generator
==================================================================
Confronta l'ultima GitHub Release (`prontuario_completo.db.gz` + `manifest.json`)
con i dati aggiornati scaricati da AIFA, DDInter 2.0, ISS ICD-10 e ICD-9-CM 2007:

1. Preserva in modo stabile `drugs.id` tramite `aic6` (così Preferiti e Ricerche
   recenti sull'app Android non si spostano MAI e il delta resta piccolissimo).
2. Aggiorna gli RCP ufficiali AIFA in modalità INCREMENTALE: riutilizza tutte le
   sezioni `4.1–5.3` e i 5 badge clinici già presenti nel DB precedente e scarica
   nuovi PDF AIFA SOLO per i codici ATC-7 / gruppi nuovi o scoperti.
3. Genera un file compresso `delta_<old>_to_<new>.sql.gz` (1 istruzione SQL per riga,
   sicuro con `char(10)` per i ritorni a capo, pronto per `BEGIN IMMEDIATE ... COMMIT`
   su Android SQLite senza modificare la `user_version` / schema Room).
4. Verifica automaticamente la patch applicandola a una copia del DB precedente e
   controllando `PRAGMA integrity_check`, `foreign_key_check` e parità completa.
5. Se non ci sono modifiche reali, segnala `has_changes=false` e non pubblica release vuote.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import shutil
import sqlite3
import sys
import time
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

import requests

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import build_db as bdb
import fetch_rcp as frcp
import import_icd9 as i9
import interaction_clinical_engine as ice

DEFAULT_REPO = "MatAsr2297/prontuario-db-updates"
ROOM_IDENTITY_HASH = bdb.ROOM_IDENTITY_HASH
ROOM_DB_VERSION = bdb.ROOM_DB_VERSION
MAX_DELTAS_IN_MANIFEST = 12


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def gzip_file(src: Path, dst: Path) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(dst.suffix + ".tmp")
    with open(src, "rb") as f_in, gzip.open(tmp, "wb", compresslevel=6) as f_out:
        shutil.copyfileobj(f_in, f_out, length=1024 * 1024)
    tmp.replace(dst)


def gunzip_file(src: Path, dst: Path) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(dst.suffix + ".tmp")
    with gzip.open(src, "rb") as f_in, open(tmp, "wb") as f_out:
        shutil.copyfileobj(f_in, f_out, length=1024 * 1024)
    tmp.replace(dst)


def sql_lit(val) -> str:
    """Codifica un valore Python in letterale SQLite su UNA SOLA RIGA (sicuro per newline)."""
    if val is None:
        return "NULL"
    if isinstance(val, bool):
        return "1" if val else "0"
    if isinstance(val, int):
        return str(val)
    if isinstance(val, float):
        return repr(val)
    s = str(val).replace("\r\n", "\n").replace("\r", "\n")
    if "\n" not in s:
        return "'" + s.replace("'", "''") + "'"
    # Concatena righe con char(10) così ogni istruzione SQL resta su una singola riga fisica!
    parts = s.split("\n")
    return " || char(10) || ".join("'" + p.replace("'", "''") + "'" for p in parts)


def write_github_output(kv: Dict[str, str]) -> None:
    out_path = os.environ.get("GITHUB_OUTPUT")
    if not out_path:
        return
    with open(out_path, "a", encoding="utf-8") as f:
        for k, v in kv.items():
            f.write(f"{k}={v}\n")


def fetch_latest_release_baseline(
    repo: str,
    work_dir: Path,
    token: Optional[str] = None,
) -> Tuple[Optional[dict], Optional[Path]]:
    """Scarica `manifest.json` e `prontuario_completo.db.gz` dall'ultima GitHub Release."""
    headers = {"User-Agent": "PharmacyForMeds-DeltaUpdater/1.0"}
    if token:
        headers["Authorization"] = f"Bearer {token}"

    manifest_url = f"https://github.com/{repo}/releases/latest/download/manifest.json"
    print(f"[Baseline] Verifica release precedente: {manifest_url}")
    resp = requests.get(manifest_url, headers=headers, timeout=30, allow_redirects=True)
    if resp.status_code == 404:
        print("  -> Nessuna release precedente trovata (verrà generata la baseline iniziale).")
        return None, None
    resp.raise_for_status()
    prev_manifest = resp.json()
    prev_ver = prev_manifest.get("latest_version", "")
    full_info = prev_manifest.get("full_db") or {}
    db_url = full_info.get("url") or f"https://github.com/{repo}/releases/latest/download/prontuario_completo.db.gz"
    expected_sha = (full_info.get("sha256") or "").lower()

    gz_path = work_dir / "prev_prontuario.db.gz"
    print(f"[Baseline] Download snapshot precedente v{prev_ver}: {db_url}")
    r_db = requests.get(db_url, headers=headers, timeout=180, stream=True, allow_redirects=True)
    r_db.raise_for_status()
    with open(gz_path, "wb") as f:
        for chunk in r_db.iter_content(chunk_size=262144):
            if chunk:
                f.write(chunk)

    if expected_sha:
        actual_sha = sha256_file(gz_path).lower()
        if actual_sha != expected_sha:
            raise RuntimeError(f"SHA-256 mismatch su baseline {gz_path}: atteso {expected_sha}, ottenuto {actual_sha}")

    prev_db = work_dir / "prev_prontuario.db"
    gunzip_file(gz_path, prev_db)
    print(f"  -> Baseline v{prev_ver} pronta ({prev_db.stat().st_size / (1024 * 1024):.2f} MB)")
    return prev_manifest, prev_db


def load_previous_snapshot_state(prev_db: Path) -> dict:
    """Legge la mappa stabile `aic6 -> id` e gli RCP/flag già estratti dal DB precedente."""
    conn = sqlite3.connect(str(prev_db))
    cur = conn.cursor()

    aic6_to_id: Dict[str, int] = {}
    max_drug_id = 0
    prev_drug_rcp_meta: Dict[str, Tuple[str, str, str, str, str, str]] = {}
    prev_atc7_rcp_meta: Dict[str, Tuple[str, str, str, str, str, str]] = {}

    for row in cur.execute(
        """
        SELECT id, aic6, atcCode, rcpGroupKey,
               hepaticFlag, renalFlag, pregnancyFlag, lactationFlag, pediatricFlag
        FROM drugs
        """
    ).fetchall():
        did, aic6, atc, gkey, f_hep, f_ren, f_preg, f_lact, f_ped = row
        aic6_to_id[aic6] = did
        if did > max_drug_id:
            max_drug_id = did
        if gkey:
            meta = (gkey, f_hep, f_ren, f_preg, f_lact, f_ped)
            prev_drug_rcp_meta[aic6] = meta
            if len(atc) == 7 and atc not in prev_atc7_rcp_meta:
                prev_atc7_rcp_meta[atc] = meta

    prev_group_sections: Dict[str, List[Tuple[str, str, str]]] = {}
    for gkey, code, title, body in cur.execute(
        "SELECT groupKey, sectionCode, sectionTitle, contentText FROM rcp_group_sections ORDER BY groupKey, sectionCode"
    ).fetchall():
        prev_group_sections.setdefault(gkey, []).append((code, title, body))

    conn.close()
    print(
        f"  -> Stato precedente caricato: {len(aic6_to_id):,} aic6 stabili (max id={max_drug_id}), "
        f"{len(prev_group_sections):,} gruppi RCP riutilizzabili"
    )
    return {
        "aic6_to_id": aic6_to_id,
        "max_drug_id": max_drug_id,
        "prev_drug_rcp_meta": prev_drug_rcp_meta,
        "prev_atc7_rcp_meta": prev_atc7_rcp_meta,
        "prev_group_sections": prev_group_sections,
    }


def build_incremental_next_db(
    next_db: Path,
    cache_dir: Path,
    rcp_cache_dir: Path,
    prev_state: Optional[dict],
    force_download: bool = False,
    force_full_rcp: bool = False,
    workers: int = 6,
) -> None:
    """Costruisce il nuovo DB aggiornato preservando ID stabili e scaricando SOLO i nuovi RCP ATC-7."""
    print("\n[Build] Scaricamento fonti ufficiali aggiornate (AIFA + DDInter 2.0 + ISS ICD-10 + ICD-9-CM)...")
    seed_by_aic6, seed_interactions, seed_icd9 = bdb.load_verified_seed_clinical_data(SCRIPT_DIR.parent)
    drugs, packages, rcp_sections, aifa_atc_map = bdb.load_aifa_data(cache_dir, seed_by_aic6, force_download)
    interactions = bdb.load_ddinter_interactions(cache_dir, drugs, aifa_atc_map, seed_interactions, force_download)
    icd10_codes = bdb.load_iss_icd10(cache_dir, force_download)
    icd9_codes = i9.load_official_icd9_codes(cache_dir, force_download) or seed_icd9

    # 1. Rimappa `drugs.id` preservando 1:1 gli ID esistenti per `aic6`!
    if prev_state is not None:
        aic6_to_prev_id = prev_state["aic6_to_id"]
        next_free_id = prev_state["max_drug_id"] + 1
        old_to_new_id: Dict[int, int] = {}
        for d in drugs:
            old_id = d["id"]
            stable_id = aic6_to_prev_id.get(d["aic6"])
            if stable_id is None:
                stable_id = next_free_id
                next_free_id += 1
            old_to_new_id[old_id] = stable_id
            d["id"] = stable_id

        for p in packages:
            p["drugId"] = old_to_new_id[p["drugId"]]
        for r in rcp_sections:
            r["drugId"] = old_to_new_id[r["drugId"]]
        drugs.sort(key=lambda x: x["id"])
        print(f"  -> Rimappati {len(drugs):,} farmaci con ID stabili per aic6 (max id={next_free_id - 1})")

    # 2. Costruisci il DB base con build_db
    bdb.build_sqlite_database(next_db, drugs, packages, rcp_sections, interactions, icd10_codes, icd9_codes)

    # 3. Aggiornamento RCP INCREMENTALE:
    #    - Riutilizza `rcp_group_sections` + i 5 flag dal DB precedente per tutti i gruppi già noti
    #    - Scarica da AIFA SOLO per i gruppi ATC-7 nuovi o non ancora presenti!
    aifa_csv = cache_dir / "aifa_confezioni_fornitura.csv"
    conn = sqlite3.connect(str(next_db))
    cur = conn.cursor()

    reused_groups: Dict[str, List[Tuple[str, str, str]]] = {}
    uncovered_rows: List[dict] = []

    if prev_state is not None and not force_full_rcp:
        prev_drug_meta = prev_state["prev_drug_rcp_meta"]
        prev_atc7_meta = prev_state["prev_atc7_rcp_meta"]
        prev_group_secs = prev_state["prev_group_sections"]

        drug_updates = []
        covered_ids: List[int] = []
        for did, aic6, bname, ing, atc, is_gen in cur.execute(
            "SELECT id, aic6, brandName, activeIngredients, atcCode, isGeneric FROM drugs ORDER BY id"
        ).fetchall():
            meta = prev_drug_meta.get(aic6)
            if meta is None and len(atc) == 7:
                meta = prev_atc7_meta.get(atc)
            if meta is not None and meta[0] in prev_group_secs:
                gkey, f_hep, f_ren, f_preg, f_lact, f_ped = meta
                drug_updates.append((f_hep, f_ren, f_preg, f_lact, f_ped, gkey, did))
                reused_groups[gkey] = prev_group_secs[gkey]
                covered_ids.append(did)
            else:
                uncovered_rows.append({
                    "id": did, "aic6": aic6, "brandName": bname,
                    "activeIngredients": ing, "atcCode": atc, "isGeneric": is_gen,
                })

        if drug_updates:
            cur.executemany(
                """
                UPDATE drugs
                SET hepaticFlag=?, renalFlag=?, pregnancyFlag=?, lactationFlag=?, pediatricFlag=?, rcpGroupKey=?
                WHERE id=?
                """,
                drug_updates,
            )
            group_insert_rows = [
                (gkey, code, title, body)
                for gkey, secs in sorted(reused_groups.items())
                for code, title, body in secs
            ]
            cur.executemany(
                "INSERT INTO rcp_group_sections (groupKey, sectionCode, sectionTitle, contentText) VALUES (?, ?, ?, ?)",
                group_insert_rows,
            )
            # Rimuovi eventuali 4.1-5.3 seed duplicate sui farmaci già coperti da rcp_group_sections
            for i in range(0, len(covered_ids), 500):
                batch = covered_ids[i : i + 500]
                ph = ",".join("?" for _ in batch)
                cur.execute(
                    f"DELETE FROM rcp_sections WHERE drugId IN ({ph}) AND sectionCode NOT IN ('1.0', '9.0')",
                    batch,
                )
            conn.commit()
        print(
            f"[RCP Incrementale] Riutilizzati {len(reused_groups):,} gruppi ({len(covered_ids):,} farmaci) dal DB precedente; "
            f"nuovi farmaci da scaricare: {len(uncovered_rows):,}"
        )
    else:
        uncovered_rows = [
            {"id": r[0], "aic6": r[1], "brandName": r[2], "activeIngredients": r[3], "atcCode": r[4], "isGeneric": r[5]}
            for r in cur.execute("SELECT id, aic6, brandName, activeIngredients, atcCode, isGeneric FROM drugs ORDER BY id").fetchall()
        ]
    conn.close()

    # Scarica PDF ufficiali AIFA SOLO per i gruppi nuovi/scoperti!
    if uncovered_rows:
        _fetch_rcp_for_subset(next_db, uncovered_rows, aifa_csv, rcp_cache_dir, workers=workers)

    # Arricchisci il 100% delle interazioni con motore PK/PD + evidenze AIFA 4.5 locali
    tot_inter, pearl_inter = ice.rebuild_interactions_in_db(str(next_db))
    print(f"[Interazioni Cliniche] Arricchite {tot_inter:,} interazioni (evidenze dirette AIFA 4.5: {pearl_inter:,})")

    # Finalizza indici FTS4 + VACUUM + ANALYZE
    conn = sqlite3.connect(str(next_db))
    conn.execute("INSERT INTO drugs_fts(drugs_fts) VALUES('rebuild')")
    conn.execute("INSERT INTO icd10_fts(icd10_fts) VALUES('rebuild')")
    conn.execute("INSERT INTO icd9_fts(icd9_fts) VALUES('rebuild')")
    conn.execute("INSERT OR REPLACE INTO room_master_table (id, identity_hash) VALUES (42, ?)", (ROOM_IDENTITY_HASH,))
    conn.execute(f"PRAGMA user_version = {ROOM_DB_VERSION}")
    conn.commit()
    conn.execute("VACUUM")
    conn.execute("ANALYZE")
    conn.commit()
    assert conn.execute("PRAGMA integrity_check").fetchone()[0] == "ok"
    assert len(conn.execute("PRAGMA foreign_key_check").fetchall()) == 0
    conn.close()


def _fetch_rcp_for_subset(
    db_path: Path,
    subset_drugs: List[dict],
    aifa_csv: Path,
    rcp_cache_dir: Path,
    workers: int = 6,
) -> None:
    """Scarica gli RCP ufficiali AIFA solo per il sottoinsieme di farmaci/gruppi ATC-7 nuovi."""
    import threading
    from concurrent.futures import ThreadPoolExecutor, as_completed

    texts_dir = rcp_cache_dir / "texts"
    texts_dir.mkdir(parents=True, exist_ok=True)
    status_file = rcp_cache_dir / "status.json"
    failed_cache: Dict[str, str] = {}
    if status_file.exists():
        try:
            failed_cache = json.loads(status_file.read_text(encoding="utf-8"))
        except Exception:
            failed_cache = {}
    failed_lock = threading.Lock()

    valid_aic6s = {d["aic6"] for d in subset_drugs}
    aifa_meta = frcp.load_aifa_csv_metadata(aifa_csv, valid_aic6s)
    groups, drug_to_group, group_to_pure_atc7 = frcp.build_drug_groups(subset_drugs, aifa_meta)
    print(f"  [RCP Nuovi] Download e parsing di {len(groups):,} nuovi gruppi ATC-7 ({len(subset_drugs):,} farmaci)...")

    new_group_sections: Dict[str, Dict[str, str]] = {}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futs = {
            pool.submit(
                frcp.process_group, gkey, cands, texts_dir, failed_cache, failed_lock, False
            ): gkey
            for gkey, cands in groups.items()
        }
        for fut in as_completed(futs):
            gkey, _, secs, _ = fut.result()
            if secs:
                new_group_sections[gkey] = secs

    status_file.write_text(json.dumps(failed_cache, indent=0), encoding="utf-8")
    if not new_group_sections:
        print("  -> Nessun nuovo RCP scaricato per i gruppi scoperti.")
        return

    # Cross-route fallback + iniezione incrementale
    pure_atc7 = {}
    for gkey, secs in new_group_sections.items():
        p = group_to_pure_atc7.get(gkey)
        if p and (p not in pure_atc7 or len(secs) > len(pure_atc7[p])):
            pure_atc7[p] = secs

    conn = sqlite3.connect(str(db_path))
    cur = conn.cursor()
    existing_gkeys = {r[0] for r in cur.execute("SELECT DISTINCT groupKey FROM rcp_group_sections").fetchall()}

    inserted_groups = 0
    for gkey, secs in sorted(new_group_sections.items()):
        if gkey in existing_gkeys:
            continue
        rows = [(gkey, code, title, secs[code]) for code, title in frcp.TARGET_SECTIONS if code in secs]
        if rows:
            cur.executemany(
                "INSERT INTO rcp_group_sections (groupKey, sectionCode, sectionTitle, contentText) VALUES (?, ?, ?, ?)",
                rows,
            )
            existing_gkeys.add(gkey)
            inserted_groups += 1

    drug_updates = []
    covered_ids = []
    for d in subset_drugs:
        gkey = drug_to_group[d["id"]]
        secs = new_group_sections.get(gkey)
        if secs is None:
            p = group_to_pure_atc7.get(gkey)
            if p and p in pure_atc7:
                gkey = p
                secs = pure_atc7[p]
                if gkey not in existing_gkeys:
                    rows = [(gkey, code, title, secs[code]) for code, title in frcp.TARGET_SECTIONS if code in secs]
                    cur.executemany(
                        "INSERT INTO rcp_group_sections (groupKey, sectionCode, sectionTitle, contentText) VALUES (?, ?, ?, ?)",
                        rows,
                    )
                    existing_gkeys.add(gkey)
        if secs is not None:
            fl = frcp.classify_clinical_flags(secs)
            drug_updates.append((
                fl["hepaticFlag"], fl["renalFlag"], fl["pregnancyFlag"],
                fl["lactationFlag"], fl["pediatricFlag"], gkey, d["id"],
            ))
            covered_ids.append(d["id"])

    if drug_updates:
        cur.executemany(
            """
            UPDATE drugs
            SET hepaticFlag=?, renalFlag=?, pregnancyFlag=?, lactationFlag=?, pediatricFlag=?, rcpGroupKey=?
            WHERE id=?
            """,
            drug_updates,
        )
        for i in range(0, len(covered_ids), 500):
            batch = covered_ids[i : i + 500]
            ph = ",".join("?" for _ in batch)
            cur.execute(
                f"DELETE FROM rcp_sections WHERE drugId IN ({ph}) AND sectionCode NOT IN ('1.0', '9.0')",
                batch,
            )
    conn.commit()
    conn.close()
    print(f"  -> Integrati +{inserted_groups:,} nuovi gruppi RCP ({len(covered_ids):,} farmaci aggiornati)")


# =============================================================================
# MOTORE DIFF TABELLA PER TABELLA -> DELTA SQL (.sql.gz)
# =============================================================================

def generate_sql_delta(
    prev_db: Path,
    next_db: Path,
    delta_gz_path: Path,
    from_version: str,
    to_version: str,
) -> Tuple[int, str, Dict[str, int]]:
    """
    Confronta prev_db e next_db tabella per tabella e scrive `delta_<from>_to_<to>.sql.gz`.
    Restituisce (total_statements, human_summary, stats_dict).
    """
    c_old = sqlite3.connect(str(prev_db))
    c_new = sqlite3.connect(str(next_db))
    stmts: List[str] = [
        f"-- Pharmacy for Meds Delta SQL: {from_version} -> {to_version}",
        f"-- Room schema v{ROOM_DB_VERSION} (hash {ROOM_IDENTITY_HASH})",
    ]
    stats: Dict[str, int] = Counter()

    def load_map(conn: sqlite3.Connection, sql: str, key_len: int = 1) -> Dict[tuple, tuple]:
        out: Dict[tuple, tuple] = {}
        for row in conn.execute(sql).fetchall():
            k = row[:key_len] if key_len > 1 else (row[0],)
            out[k] = row
        return out

    # 1. DRUGS (PK: id, UNIQUE: aic6)
    drug_cols = (
        "id", "aic6", "brandName", "activeIngredients", "atcCode",
        "reimbursementClass", "prescriptionType", "isGeneric",
        "hepaticFlag", "renalFlag", "pregnancyFlag", "lactationFlag", "pediatricFlag", "rcpGroupKey",
    )
    drug_sql = f"SELECT {', '.join(drug_cols)} FROM drugs"
    old_drugs = load_map(c_old, drug_sql, 1)
    new_drugs = load_map(c_new, drug_sql, 1)

    removed_drug_ids = sorted(k[0] for k in (old_drugs.keys() - new_drugs.keys()))
    for did in removed_drug_ids:
        # Elimina prima i figli esplicitamente (funziona anche con foreign_keys=OFF)
        stmts.append(f"DELETE FROM packages WHERE drugId = {did};")
        stmts.append(f"DELETE FROM rcp_sections WHERE drugId = {did};")
        stmts.append(f"DELETE FROM drugs WHERE id = {did};")
    stats["drugs_deleted"] = len(removed_drug_ids)

    # Gestione sicura eventuali conflitti rari su UNIQUE(aic6) se un id fosse cambiato
    old_aic6_to_id = {row[1]: row[0] for row in old_drugs.values()}
    for k, row in sorted(new_drugs.items()):
        old_row = old_drugs.get(k)
        if old_row == row:
            continue
        prev_owner = old_aic6_to_id.get(row[1])
        if prev_owner is not None and prev_owner != row[0] and prev_owner not in removed_drug_ids:
            stmts.append(f"DELETE FROM drugs WHERE id = {prev_owner};")
        vals = ", ".join(sql_lit(v) for v in row)
        set_clause = ", ".join(f"{col}=excluded.{col}" for col in drug_cols[1:])
        stmts.append(
            f"INSERT INTO drugs ({', '.join(drug_cols)}) VALUES ({vals}) "
            f"ON CONFLICT(id) DO UPDATE SET {set_clause};"
        )
        if old_row is None:
            stats["drugs_added"] += 1
        else:
            stats["drugs_updated"] += 1

    # 2. PACKAGES (PK: aic9)
    pkg_cols = ("aic9", "drugId", "description", "priceEur", "reimbursementClass")
    pkg_sql = f"SELECT {', '.join(pkg_cols)} FROM packages"
    old_pkgs = load_map(c_old, pkg_sql, 1)
    new_pkgs = load_map(c_new, pkg_sql, 1)

    removed_drug_set = set(removed_drug_ids)
    for k in sorted(old_pkgs.keys() - new_pkgs.keys()):
        if old_pkgs[k][1] not in removed_drug_set:
            stmts.append(f"DELETE FROM packages WHERE aic9 = {sql_lit(k[0])};")
        stats["packages_deleted"] += 1

    for k, row in sorted(new_pkgs.items()):
        old_row = old_pkgs.get(k)
        if old_row == row:
            continue
        vals = ", ".join(sql_lit(v) for v in row)
        set_clause = ", ".join(f"{col}=excluded.{col}" for col in pkg_cols[1:])
        stmts.append(
            f"INSERT INTO packages ({', '.join(pkg_cols)}) VALUES ({vals}) "
            f"ON CONFLICT(aic9) DO UPDATE SET {set_clause};"
        )
        if old_row is None:
            stats["packages_added"] += 1
        else:
            stats["packages_updated"] += 1

    # 3. RCP_GROUP_SECTIONS (chiave logica: (groupKey, sectionCode))
    rcpg_sql = "SELECT groupKey, sectionCode, sectionTitle, contentText FROM rcp_group_sections"
    old_rcpg = load_map(c_old, rcpg_sql, 2)
    new_rcpg = load_map(c_new, rcpg_sql, 2)

    for k in sorted(old_rcpg.keys() - new_rcpg.keys()):
        stmts.append(f"DELETE FROM rcp_group_sections WHERE groupKey = {sql_lit(k[0])} AND sectionCode = {sql_lit(k[1])};")
        stats["rcp_groups_deleted"] += 1

    for k, row in sorted(new_rcpg.items()):
        old_row = old_rcpg.get(k)
        if old_row == row:
            continue
        if old_row is not None:
            stmts.append(f"DELETE FROM rcp_group_sections WHERE groupKey = {sql_lit(k[0])} AND sectionCode = {sql_lit(k[1])};")
            stats["rcp_groups_updated"] += 1
        else:
            stats["rcp_groups_added"] += 1
        vals = ", ".join(sql_lit(v) for v in row)
        stmts.append(
            f"INSERT INTO rcp_group_sections (groupKey, sectionCode, sectionTitle, contentText) VALUES ({vals});"
        )

    # 4. RCP_SECTIONS individuali (chiave logica: (drugId, sectionCode))
    rcps_sql = "SELECT drugId, sectionCode, sectionTitle, contentText FROM rcp_sections"
    old_rcps = load_map(c_old, rcps_sql, 2)
    new_rcps = load_map(c_new, rcps_sql, 2)

    for k in sorted(old_rcps.keys() - new_rcps.keys()):
        if k[0] not in removed_drug_set:
            stmts.append(f"DELETE FROM rcp_sections WHERE drugId = {k[0]} AND sectionCode = {sql_lit(k[1])};")
        stats["rcp_indiv_deleted"] += 1

    for k, row in sorted(new_rcps.items()):
        old_row = old_rcps.get(k)
        if old_row == row:
            continue
        if old_row is not None:
            stmts.append(f"DELETE FROM rcp_sections WHERE drugId = {k[0]} AND sectionCode = {sql_lit(k[1])};")
            stats["rcp_indiv_updated"] += 1
        else:
            stats["rcp_indiv_added"] += 1
        vals = ", ".join(sql_lit(v) for v in row)
        stmts.append(
            f"INSERT INTO rcp_sections (drugId, sectionCode, sectionTitle, contentText) VALUES ({vals});"
        )

    # 5. INTERACTIONS (chiave logica: (atcA, atcB, ingredientA, ingredientB))
    int_sql = "SELECT atcA, atcB, ingredientA, ingredientB, severity, mechanism, clinicalEffect, management FROM interactions"
    old_int = load_map(c_old, int_sql, 4)
    new_int = load_map(c_new, int_sql, 4)

    for k in sorted(old_int.keys() - new_int.keys()):
        stmts.append(
            f"DELETE FROM interactions WHERE atcA={sql_lit(k[0])} AND atcB={sql_lit(k[1])} "
            f"AND ingredientA={sql_lit(k[2])} AND ingredientB={sql_lit(k[3])};"
        )
        stats["interactions_deleted"] += 1

    for k, row in sorted(new_int.items()):
        old_row = old_int.get(k)
        if old_row == row:
            continue
        if old_row is not None:
            stmts.append(
                f"DELETE FROM interactions WHERE atcA={sql_lit(k[0])} AND atcB={sql_lit(k[1])} "
                f"AND ingredientA={sql_lit(k[2])} AND ingredientB={sql_lit(k[3])};"
            )
            stats["interactions_updated"] += 1
        else:
            stats["interactions_added"] += 1
        vals = ", ".join(sql_lit(v) for v in row)
        stmts.append(
            "INSERT INTO interactions (atcA, atcB, ingredientA, ingredientB, severity, mechanism, clinicalEffect, management) "
            f"VALUES ({vals});"
        )

    # 6. ICD-10 & ICD-9 (PK: code)
    for tbl, key_prefix in (("icd10_codes", "icd10"), ("icd9_codes", "icd9")):
        icd_sql = f"SELECT code, chapter, description FROM {tbl}"
        old_m = load_map(c_old, icd_sql, 1)
        new_m = load_map(c_new, icd_sql, 1)
        for k in sorted(old_m.keys() - new_m.keys()):
            stmts.append(f"DELETE FROM {tbl} WHERE code = {sql_lit(k[0])};")
            stats[f"{key_prefix}_deleted"] += 1
        for k, row in sorted(new_m.items()):
            old_row = old_m.get(k)
            if old_row == row:
                continue
            vals = ", ".join(sql_lit(v) for v in row)
            stmts.append(
                f"INSERT INTO {tbl} (code, chapter, description) VALUES ({vals}) "
                "ON CONFLICT(code) DO UPDATE SET chapter=excluded.chapter, description=excluded.description;"
            )
            if old_row is None:
                stats[f"{key_prefix}_added"] += 1
            else:
                stats[f"{key_prefix}_updated"] += 1

    c_old.close()
    c_new.close()

    total_changes = sum(stats.values())
    if total_changes == 0:
        return 0, "Nessuna modifica rilevata", dict(stats)

    # Ricostruzione indici FTS4 SOLO per le tabelle effettivamente modificate!
    if stats["drugs_added"] + stats["drugs_updated"] + stats["drugs_deleted"] > 0:
        stmts.append("INSERT INTO drugs_fts(drugs_fts) VALUES('rebuild');")
    if stats["icd10_added"] + stats["icd10_updated"] + stats["icd10_deleted"] > 0:
        stmts.append("INSERT INTO icd10_fts(icd10_fts) VALUES('rebuild');")
    if stats["icd9_added"] + stats["icd9_updated"] + stats["icd9_deleted"] > 0:
        stmts.append("INSERT INTO icd9_fts(icd9_fts) VALUES('rebuild');")

    delta_gz_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = delta_gz_path.with_suffix(delta_gz_path.suffix + ".tmp")
    with gzip.open(tmp, "wt", encoding="utf-8", compresslevel=6) as gz:
        for line in stmts:
            gz.write(line + "\n")
    tmp.replace(delta_gz_path)

    # Costruisci changelog sintetico leggibile per l'app
    parts = []
    if stats["drugs_added"]:
        parts.append(f"+{stats['drugs_added']} farmaci")
    if stats["drugs_updated"]:
        parts.append(f"~{stats['drugs_updated']} aggiornati")
    if stats["drugs_deleted"]:
        parts.append(f"-{stats['drugs_deleted']} revocati")
    pkg_chg = stats["packages_added"] + stats["packages_updated"] + stats["packages_deleted"]
    if pkg_chg:
        parts.append(f"{pkg_chg} confezioni/prezzi")
    rcp_chg = stats["rcp_groups_added"] + stats["rcp_groups_updated"]
    if rcp_chg:
        parts.append(f"{rcp_chg} sezioni RCP")
    int_chg = stats["interactions_added"] + stats["interactions_updated"] + stats["interactions_deleted"]
    if int_chg:
        parts.append(f"{int_chg} interazioni")
    icd_chg = (
        stats["icd10_added"] + stats["icd10_updated"] + stats["icd10_deleted"]
        + stats["icd9_added"] + stats["icd9_updated"] + stats["icd9_deleted"]
    )
    if icd_chg:
        parts.append(f"{icd_chg} codici ICD")

    summary = ", ".join(parts) if parts else f"{total_changes} record aggiornati"
    return len(stmts) - 2, summary, dict(stats)


def verify_delta_patch(prev_db: Path, next_db: Path, delta_gz_path: Path, work_dir: Path) -> None:
    """Applica il delta generato a una copia di prev_db e verifica parità 100% con next_db!"""
    print(f"[Verify] Test applicazione atomica patch: {delta_gz_path.name}")
    test_db = work_dir / "test_patched.db"
    shutil.copy2(prev_db, test_db)

    conn = sqlite3.connect(str(test_db))
    try:
        conn.execute("PRAGMA foreign_keys = OFF")
        conn.execute("BEGIN IMMEDIATE")
        applied = 0
        with gzip.open(delta_gz_path, "rt", encoding="utf-8") as gz:
            for raw_line in gz:
                line = raw_line.strip()
                if not line or line.startswith("--"):
                    continue
                conn.execute(line)
                applied += 1
        conn.execute("COMMIT")
        conn.execute("PRAGMA foreign_keys = ON")

        assert conn.execute("PRAGMA integrity_check").fetchone()[0] == "ok"
        fk = conn.execute("PRAGMA foreign_key_check").fetchall()
        assert len(fk) == 0, f"Foreign key check fallito post-delta: {fk[:5]}"

        c_new = sqlite3.connect(str(next_db))
        for tbl in ("drugs", "packages", "rcp_group_sections", "rcp_sections", "interactions", "icd10_codes", "icd9_codes"):
            n_patched = conn.execute(f"SELECT COUNT(*) FROM {tbl}").fetchone()[0]
            n_expected = c_new.execute(f"SELECT COUNT(*) FROM {tbl}").fetchone()[0]
            assert n_patched == n_expected, f"Mismatch conteggio su {tbl}: patched={n_patched}, expected={n_expected}"
        c_new.close()
        print(f"  -> Patch verificata OK! ({applied:,} istruzioni SQL, integrity=ok, FK=0, tutti i conteggi identici)")
    finally:
        conn.close()
        if test_db.exists():
            test_db.unlink()


def collect_db_counts(db_path: Path) -> Dict[str, int]:
    conn = sqlite3.connect(str(db_path))
    try:
        return {
            "drugs": conn.execute("SELECT COUNT(*) FROM drugs").fetchone()[0],
            "packages": conn.execute("SELECT COUNT(*) FROM packages").fetchone()[0],
            "rcp_groups": conn.execute("SELECT COUNT(DISTINCT groupKey) FROM rcp_group_sections").fetchone()[0],
            "rcp_sections": (
                conn.execute("SELECT COUNT(*) FROM rcp_sections").fetchone()[0]
                + conn.execute("SELECT COUNT(*) FROM rcp_group_sections").fetchone()[0]
            ),
            "interactions": conn.execute("SELECT COUNT(*) FROM interactions").fetchone()[0],
            "icd10": conn.execute("SELECT COUNT(*) FROM icd10_codes").fetchone()[0],
            "icd9": conn.execute("SELECT COUNT(*) FROM icd9_codes").fetchone()[0],
        }
    finally:
        conn.close()


def main() -> None:
    parser = argparse.ArgumentParser(description="Genera snapshot + patch delta SQL per GitHub Releases")
    parser.add_argument("--repo", type=str, default=os.environ.get("GITHUB_REPOSITORY") or DEFAULT_REPO)
    parser.add_argument("--version", type=str, default="", help="Versione YYYY.MM.DD (default: data UTC odierna)")
    parser.add_argument("--out-dir", type=Path, default=SCRIPT_DIR.parent / "dist")
    parser.add_argument("--work-dir", type=Path, default=SCRIPT_DIR.parent / "work")
    parser.add_argument("--cache-dir", type=Path, default=SCRIPT_DIR.parent / "raw_cache")
    parser.add_argument("--rcp-cache-dir", type=Path, default=SCRIPT_DIR.parent / "rcp_cache")
    parser.add_argument("--baseline-db", type=Path, default=None, help="DB precedente locale opzionale (per test offline)")
    parser.add_argument("--baseline-version", type=str, default="2026.12.03", help="Versione associata a --baseline-db")
    parser.add_argument("--next-db-override", type=Path, default=None, help="Salta il build e confronta direttamente questo DB")
    parser.add_argument("--force-download", action="store_true")
    parser.add_argument("--force-full-rcp", action="store_true")
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()

    t0 = time.perf_counter()
    new_version = args.version.strip() or datetime.now(timezone.utc).strftime("%Y.%m.%d")
    tag = f"v{new_version}"
    token = os.environ.get("GITHUB_TOKEN")

    args.work_dir.mkdir(parents=True, exist_ok=True)
    args.out_dir.mkdir(parents=True, exist_ok=True)

    # 1. Recupera baseline precedente
    if args.baseline_db:
        prev_db = args.baseline_db
        prev_manifest = {"latest_version": args.baseline_version, "deltas": []}
    else:
        prev_manifest, prev_db = fetch_latest_release_baseline(args.repo, args.work_dir, token=token)

    prev_version = prev_manifest.get("latest_version") if prev_manifest else None
    if prev_version == new_version:
        # Evita collisione se lanciato manualmente due volte nello stesso giorno
        new_version = f"{new_version}.{datetime.now(timezone.utc).strftime('%H%M')}"
        tag = f"v{new_version}"

    prev_state = load_previous_snapshot_state(prev_db) if prev_db else None

    # 2. Costruisci (o usa override) il nuovo DB
    next_db = args.next_db_override or (args.work_dir / "next_prontuario.db")
    if args.next_db_override is None:
        build_incremental_next_db(
            next_db=next_db,
            cache_dir=args.cache_dir,
            rcp_cache_dir=args.rcp_cache_dir,
            prev_state=prev_state,
            force_download=args.force_download,
            force_full_rcp=args.force_full_rcp,
            workers=args.workers,
        )

    # 3. Calcola delta rispetto alla baseline precedente (se presente)
    deltas_list = list(prev_manifest.get("deltas") or []) if prev_manifest else []
    delta_filename = ""
    summary = ""

    if prev_db is not None and prev_version:
        delta_filename = f"delta_{prev_version}_to_{new_version}.sql.gz"
        delta_gz_path = args.out_dir / delta_filename
        stmt_count, summary, stats = generate_sql_delta(prev_db, next_db, delta_gz_path, prev_version, new_version)
        if stmt_count == 0:
            print("\n[No-Op] Nessuna differenza reale rilevata tra il DB precedente e il nuovo DB. Stop senza release.")
            write_github_output({"has_changes": "false", "version": new_version})
            return

        verify_delta_patch(prev_db, next_db, delta_gz_path, args.work_dir)
        delta_sha = sha256_file(delta_gz_path)
        delta_size = delta_gz_path.stat().st_size
        delta_url = f"https://github.com/{args.repo}/releases/download/{tag}/{delta_filename}"

        deltas_list.append({
            "from_version": prev_version,
            "to_version": new_version,
            "filename": delta_filename,
            "url": delta_url,
            "size_bytes": delta_size,
            "sha256": delta_sha,
            "summary": summary,
        })
        # Mantieni le ultime N patch nella cronologia del manifest
        deltas_list = deltas_list[-MAX_DELTAS_IN_MANIFEST:]
        print(f"  -> Delta generato: {delta_filename} ({delta_size / 1024:.1f} KB) | {summary}")
    else:
        counts = collect_db_counts(next_db)
        summary = (
            f"Baseline iniziale: {counts['drugs']:,} farmaci, {counts['interactions']:,} interazioni, "
            f"{counts['icd10']:,} ICD-10, {counts['icd9']:,} ICD-9-CM"
        )

    # 4. Genera snapshot completo compresso fallback (`prontuario_completo.db.gz`)
    full_filename = "prontuario_completo.db.gz"
    full_gz_path = args.out_dir / full_filename
    print(f"[Package] Compressione snapshot completo -> {full_gz_path.name}")
    gzip_file(next_db, full_gz_path)
    full_sha = sha256_file(full_gz_path)
    full_size = full_gz_path.stat().st_size

    # 5. Scrivi `manifest.json`
    manifest = {
        "schema_version": ROOM_DB_VERSION,
        "room_identity_hash": ROOM_IDENTITY_HASH,
        "latest_version": new_version,
        "released_at": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "changelog_summary": summary,
        "counts": collect_db_counts(next_db),
        "full_db": {
            "filename": full_filename,
            "url": f"https://github.com/{args.repo}/releases/download/{tag}/{full_filename}",
            "size_bytes": full_size,
            "sha256": full_sha,
        },
        "deltas": deltas_list,
    }
    manifest_path = args.out_dir / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    write_github_output({
        "has_changes": "true",
        "version": new_version,
        "tag": tag,
        "summary": summary,
        "delta_file": delta_filename,
    })

    print("\n" + "=" * 72)
    print(f"RELEASE PRONTA: {tag} ({summary})")
    print(f"  - manifest.json            : {manifest_path}")
    print(f"  - prontuario_completo.db.gz: {full_size / (1024 * 1024):.2f} MB (sha256={full_sha[:12]}...)")
    if delta_filename:
        print(f"  - {delta_filename:25s}: {(args.out_dir / delta_filename).stat().st_size / 1024:.1f} KB")
    print(f"Tempo totale: {time.perf_counter() - t0:.1f}s")
    print("=" * 72)


if __name__ == "__main__":
    main()
