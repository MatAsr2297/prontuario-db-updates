#!/usr/bin/env python3
"""
Pharmacy for Meds — First Baseline Release Publisher (`v2026.12.03`)
====================================================================
Prepara la primissima GitHub Release iniziale partendo dal `prontuario_completo.db`
già generato localmente (con AIFA + DDInter 2.0 + tutti gli RCP + ICD-10 + ICD-9-CM):

  1. Comprime `prontuario_completo.db` -> `dist/prontuario_completo.db.gz`
  2. Calcola SHA-256, dimensioni e conteggi -> genera `dist/manifest.json`
  3. Se invocato con `--publish` (e variabile d'ambiente `GITHUB_TOKEN` o `--token`),
     crea automaticamente la Release `v2026.12.03` su `MatAsr2297/prontuario-db-updates`
     e carica entrambi gli asset via GitHub REST API (senza richiedere `gh` CLI).
"""

from __future__ import annotations

import argparse
import json
import os
import sqlite3
import sys
from datetime import datetime, timezone
from pathlib import Path

import requests

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from generate_delta import (
    DEFAULT_REPO,
    ROOM_DB_VERSION,
    ROOM_IDENTITY_HASH,
    collect_db_counts,
    gzip_file,
    sha256_file,
)


def publish_to_github_release(
    repo: str,
    tag: str,
    title: str,
    body: str,
    assets: list[Path],
    token: str,
) -> str:
    headers = {
        "Authorization": f"Bearer {token}",
        "Accept": "application/vnd.github+json",
        "X-GitHub-Api-Version": "2022-11-28",
        "User-Agent": "PharmacyForMeds-BaselinePublisher/1.0",
    }

    # Verifica se la release esiste già
    r_get = requests.get(f"https://api.github.com/repos/{repo}/releases/tags/{tag}", headers=headers, timeout=30)
    if r_get.status_code == 200:
        rel = r_get.json()
        print(f"[GitHub] Release {tag} già esistente (id={rel['id']}), aggiorno gli asset...")
        # Rimuovi asset omonimi preesistenti
        asset_names = {a.name for a in assets}
        for existing in rel.get("assets", []):
            if existing["name"] in asset_names:
                requests.delete(existing["url"], headers=headers, timeout=30).raise_for_status()
    else:
        payload = {
            "tag_name": tag,
            "name": title,
            "body": body,
            "draft": False,
            "prerelease": False,
            "make_latest": "true",
        }
        r_create = requests.post(
            f"https://api.github.com/repos/{repo}/releases",
            headers=headers,
            json=payload,
            timeout=30,
        )
        r_create.raise_for_status()
        rel = r_create.json()
        print(f"[GitHub] Release creata: {rel['html_url']}")

    upload_url_base = rel["upload_url"].split("{", 1)[0]
    for asset in assets:
        ctype = "application/json" if asset.suffix == ".json" else "application/gzip"
        up_headers = dict(headers)
        up_headers["Content-Type"] = ctype
        print(f"  [Upload] {asset.name} ({asset.stat().st_size / (1024 * 1024):.2f} MB)...")
        with open(asset, "rb") as f:
            r_up = requests.post(
                f"{upload_url_base}?name={asset.name}",
                headers=up_headers,
                data=f,
                timeout=300,
            )
            r_up.raise_for_status()
    return rel["html_url"]


def main() -> None:
    parser = argparse.ArgumentParser(description="Prepara e pubblica la Release baseline iniziale su GitHub")
    parser.add_argument(
        "--db",
        type=Path,
        default=SCRIPT_DIR.parent.parent / "etl_database" / "prontuario_completo.db",
        help="Percorso al prontuario_completo.db completo locale",
    )
    parser.add_argument("--repo", type=str, default=DEFAULT_REPO)
    parser.add_argument("--version", type=str, default="2026.12.03")
    parser.add_argument("--out-dir", type=Path, default=SCRIPT_DIR.parent / "dist")
    parser.add_argument("--publish", action="store_true", help="Carica direttamente su GitHub Releases via API")
    parser.add_argument("--token", type=str, default="", help="GitHub PAT (o usa env GITHUB_TOKEN)")
    args = parser.parse_args()

    if not args.db.exists():
        raise FileNotFoundError(f"Database non trovato: {args.db}")

    # Verifica integrità e schema hash prima della pubblicazione
    conn = sqlite3.connect(str(args.db))
    ic = conn.execute("PRAGMA integrity_check").fetchone()[0]
    db_hash = conn.execute("SELECT identity_hash FROM room_master_table WHERE id=42").fetchone()[0]
    conn.close()
    assert ic == "ok", f"Integrity check fallito: {ic}"
    assert db_hash == ROOM_IDENTITY_HASH, f"Schema hash mismatch: {db_hash} != {ROOM_IDENTITY_HASH}"

    tag = f"v{args.version}"
    args.out_dir.mkdir(parents=True, exist_ok=True)
    full_gz = args.out_dir / "prontuario_completo.db.gz"
    manifest_path = args.out_dir / "manifest.json"

    print(f"[Baseline] Compressione {args.db} -> {full_gz}...")
    gzip_file(args.db, full_gz)
    full_sha = sha256_file(full_gz)
    full_size = full_gz.stat().st_size
    counts = collect_db_counts(args.db)

    def fmt_it(n: int) -> str:
        return f"{n:,}".replace(",", ".")

    summary = (
        f"Baseline completa: {fmt_it(counts['drugs'])} farmaci AIFA, {fmt_it(counts['packages'])} confezioni, "
        f"{fmt_it(counts['rcp_groups'])} gruppi RCP ufficiali, {fmt_it(counts['interactions'])} interazioni DDInter 2.0, "
        f"{fmt_it(counts['icd10'])} ICD-10 e {fmt_it(counts['icd9'])} ICD-9-CM"
    )

    manifest = {
        "schema_version": ROOM_DB_VERSION,
        "room_identity_hash": ROOM_IDENTITY_HASH,
        "latest_version": args.version,
        "released_at": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "changelog_summary": summary,
        "counts": counts,
        "full_db": {
            "filename": full_gz.name,
            "url": f"https://github.com/{args.repo}/releases/download/{tag}/{full_gz.name}",
            "size_bytes": full_size,
            "sha256": full_sha,
        },
        "deltas": [],
    }
    manifest_path.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print("\n=== ASSET BASELINE PRONTI ===")
    print(f"  - {manifest_path}")
    print(f"  - {full_gz} ({full_size / (1024 * 1024):.2f} MB, sha256={full_sha})")

    if args.publish:
        token = args.token.strip() or os.environ.get("GITHUB_TOKEN", "").strip()
        if not token:
            raise RuntimeError("Passa --token <PAT> oppure imposta GITHUB_TOKEN per usare --publish.")
        url = publish_to_github_release(
            repo=args.repo,
            tag=tag,
            title=f"Prontuario Offline {tag} (Baseline completa)",
            body=f"### Release Baseline {tag}\n\n{summary}\n\n- **Schema Room:** v{ROOM_DB_VERSION} (`{ROOM_IDENTITY_HASH}`)\n- **SHA-256 (`prontuario_completo.db.gz`):** `{full_sha}`",
            assets=[manifest_path, full_gz],
            token=token,
        )
        print(f"\nPubblicata con successo: {url}")
    else:
        print("\nPer pubblicare su GitHub Releases:")
        print(f"  Opzione A (API Python): python scripts/publish_baseline.py --publish --token <TUO_GITHUB_PAT>")
        print(f"  Opzione B (GitHub CLI): gh release create {tag} dist/manifest.json dist/prontuario_completo.db.gz --repo {args.repo} --title \"Prontuario Offline {tag}\" --notes \"{summary}\"")
        print(f"  Opzione C (Web UI):     apri https://github.com/{args.repo}/releases/new, tag '{tag}', e carica dist/manifest.json + dist/prontuario_completo.db.gz")


if __name__ == "__main__":
    main()
