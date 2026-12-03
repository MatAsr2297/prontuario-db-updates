#!/usr/bin/env python3
"""
Pharmacy for Meds — ETL Builder v2 (Database Reale Offline)
===========================================================
Scarica ed elabora ESCLUSIVAMENTE dati reali da fonti ufficiali / open:
  1. AIFA Open Data & Liste ufficiali:
     - confezioni_fornitura.csv (farmaci autorizzati, AIC-6, AIC-9, ATC-7, PA, fornitura, link RCP/FI)
     - atc.csv (anagrafica ATC italiana AIFA)
     - Classe A, Classe H (prezzi ufficiali al pubblico) + Lista di trasparenza (equivalenti)
     - Deduplica rigorosa per AIC-6 (UNIQUE) e AIC-9 (UNIQUE), esclusione omeopatici / V03AX / importazioni parallele duplicate
     - Flag clinici UNKNOWN per tutti i farmaci privi di RCP strutturato; preservazione flag + RCP 4.1-5.1 reali del seed iniziale
  2. DDInter 2.0 (TUTTI i 14 file ATC ufficiali A,B,C,D,G,H,J,L,M,N,P,R,S,V):
     - Mappatura bilingue ufficiale INN inglese <-> WHO ATC-7 (scegliendo l'ATC-7 sistemico prevalente in AIFA) <-> PA italiani AIFA
     - Test automatico obbligatorio su 5+ coppie reali (Coumadin+Cardioaspirin, Coumadin+Klacid, Triatec+Brufen, Lasix+Brufen, Eliquis+Klacid, Triatec HCT+Brufen)
  3. ISS / OMS ICD-10 ufficiale in italiano (codici-ICD10-descrizioni.xls)
  4. Indici B-tree + tabelle virtuali FTS4 unicode61 (`drugs_fts`, `icd10_fts`) 100% compatibili con Android Room 2.7.
"""

from __future__ import annotations

import argparse
import csv
import io
import re
import sqlite3
import time
import unicodedata
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

import requests
import xlrd

# =============================================================================
# COSTANTI SCHEMA ROOM (allineate 1:1 a AppDatabase_Impl.kt)
# =============================================================================
ROOM_DB_VERSION = 1
ROOM_IDENTITY_HASH = "bcb52f72722451b1ab62a607d4264453"

ROOM_DDL: List[str] = [
    """
    CREATE TABLE IF NOT EXISTS `drugs` (
        `id` INTEGER NOT NULL,
        `aic6` TEXT NOT NULL,
        `brandName` TEXT NOT NULL,
        `activeIngredients` TEXT NOT NULL,
        `atcCode` TEXT NOT NULL,
        `reimbursementClass` TEXT NOT NULL,
        `prescriptionType` TEXT NOT NULL,
        `isGeneric` INTEGER NOT NULL,
        `hepaticFlag` TEXT NOT NULL,
        `renalFlag` TEXT NOT NULL,
        `pregnancyFlag` TEXT NOT NULL,
        `lactationFlag` TEXT NOT NULL,
        `pediatricFlag` TEXT NOT NULL,
        `rcpGroupKey` TEXT NOT NULL,
        PRIMARY KEY(`id`)
    )
    """,
    "CREATE UNIQUE INDEX IF NOT EXISTS `index_drugs_aic6` ON `drugs` (`aic6`)",
    "CREATE INDEX IF NOT EXISTS `index_drugs_brandName` ON `drugs` (`brandName`)",
    "CREATE INDEX IF NOT EXISTS `index_drugs_activeIngredients` ON `drugs` (`activeIngredients`)",
    "CREATE INDEX IF NOT EXISTS `index_drugs_atcCode` ON `drugs` (`atcCode`)",
    "CREATE VIRTUAL TABLE IF NOT EXISTS `drugs_fts` USING FTS4(`brandName` TEXT NOT NULL, `activeIngredients` TEXT NOT NULL, `atcCode` TEXT NOT NULL, tokenize=unicode61, content=`drugs`)",
    "CREATE TRIGGER IF NOT EXISTS room_fts_content_sync_drugs_fts_BEFORE_UPDATE BEFORE UPDATE ON `drugs` BEGIN DELETE FROM `drugs_fts` WHERE `docid`=OLD.`rowid`; END",
    "CREATE TRIGGER IF NOT EXISTS room_fts_content_sync_drugs_fts_BEFORE_DELETE BEFORE DELETE ON `drugs` BEGIN DELETE FROM `drugs_fts` WHERE `docid`=OLD.`rowid`; END",
    "CREATE TRIGGER IF NOT EXISTS room_fts_content_sync_drugs_fts_AFTER_UPDATE AFTER UPDATE ON `drugs` BEGIN INSERT INTO `drugs_fts`(`docid`, `brandName`, `activeIngredients`, `atcCode`) VALUES (NEW.`rowid`, NEW.`brandName`, NEW.`activeIngredients`, NEW.`atcCode`); END",
    "CREATE TRIGGER IF NOT EXISTS room_fts_content_sync_drugs_fts_AFTER_INSERT AFTER INSERT ON `drugs` BEGIN INSERT INTO `drugs_fts`(`docid`, `brandName`, `activeIngredients`, `atcCode`) VALUES (NEW.`rowid`, NEW.`brandName`, NEW.`activeIngredients`, NEW.`atcCode`); END",
    """
    CREATE TABLE IF NOT EXISTS `packages` (
        `aic9` TEXT NOT NULL,
        `drugId` INTEGER NOT NULL,
        `description` TEXT NOT NULL,
        `priceEur` REAL NOT NULL,
        `reimbursementClass` TEXT NOT NULL,
        PRIMARY KEY(`aic9`),
        FOREIGN KEY(`drugId`) REFERENCES `drugs`(`id`) ON UPDATE NO ACTION ON DELETE CASCADE
    )
    """,
    "CREATE INDEX IF NOT EXISTS `index_packages_drugId` ON `packages` (`drugId`)",
    """
    CREATE TABLE IF NOT EXISTS `rcp_sections` (
        `id` INTEGER PRIMARY KEY AUTOINCREMENT NOT NULL,
        `drugId` INTEGER NOT NULL,
        `sectionCode` TEXT NOT NULL,
        `sectionTitle` TEXT NOT NULL,
        `contentText` TEXT NOT NULL,
        FOREIGN KEY(`drugId`) REFERENCES `drugs`(`id`) ON UPDATE NO ACTION ON DELETE CASCADE
    )
    """,
    "CREATE INDEX IF NOT EXISTS `index_rcp_sections_drugId` ON `rcp_sections` (`drugId`)",
    """
    CREATE TABLE IF NOT EXISTS `rcp_group_sections` (
        `id` INTEGER PRIMARY KEY AUTOINCREMENT NOT NULL,
        `groupKey` TEXT NOT NULL,
        `sectionCode` TEXT NOT NULL,
        `sectionTitle` TEXT NOT NULL,
        `contentText` TEXT NOT NULL
    )
    """,
    "CREATE INDEX IF NOT EXISTS `index_rcp_group_sections_groupKey` ON `rcp_group_sections` (`groupKey`)",
    """
    CREATE TABLE IF NOT EXISTS `interactions` (
        `id` INTEGER PRIMARY KEY AUTOINCREMENT NOT NULL,
        `atcA` TEXT NOT NULL,
        `atcB` TEXT NOT NULL,
        `ingredientA` TEXT NOT NULL,
        `ingredientB` TEXT NOT NULL,
        `severity` TEXT NOT NULL,
        `mechanism` TEXT NOT NULL,
        `clinicalEffect` TEXT NOT NULL,
        `management` TEXT NOT NULL
    )
    """,
    "CREATE INDEX IF NOT EXISTS `index_interactions_ingredientA` ON `interactions` (`ingredientA`)",
    "CREATE INDEX IF NOT EXISTS `index_interactions_ingredientB` ON `interactions` (`ingredientB`)",
    "CREATE INDEX IF NOT EXISTS `index_interactions_atcA` ON `interactions` (`atcA`)",
    "CREATE INDEX IF NOT EXISTS `index_interactions_atcB` ON `interactions` (`atcB`)",
    """
    CREATE TABLE IF NOT EXISTS `icd10_codes` (
        `code` TEXT NOT NULL,
        `chapter` TEXT NOT NULL,
        `description` TEXT NOT NULL,
        PRIMARY KEY(`code`)
    )
    """,
    "CREATE INDEX IF NOT EXISTS `index_icd10_codes_description` ON `icd10_codes` (`description`)",
    "CREATE VIRTUAL TABLE IF NOT EXISTS `icd10_fts` USING FTS4(`code` TEXT NOT NULL, `description` TEXT NOT NULL, tokenize=unicode61, content=`icd10_codes`)",
    "CREATE TRIGGER IF NOT EXISTS room_fts_content_sync_icd10_fts_BEFORE_UPDATE BEFORE UPDATE ON `icd10_codes` BEGIN DELETE FROM `icd10_fts` WHERE `docid`=OLD.`rowid`; END",
    "CREATE TRIGGER IF NOT EXISTS room_fts_content_sync_icd10_fts_BEFORE_DELETE BEFORE DELETE ON `icd10_codes` BEGIN DELETE FROM `icd10_fts` WHERE `docid`=OLD.`rowid`; END",
    "CREATE TRIGGER IF NOT EXISTS room_fts_content_sync_icd10_fts_AFTER_UPDATE AFTER UPDATE ON `icd10_codes` BEGIN INSERT INTO `icd10_fts`(`docid`, `code`, `description`) VALUES (NEW.`rowid`, NEW.`code`, NEW.`description`); END",
    "CREATE TRIGGER IF NOT EXISTS room_fts_content_sync_icd10_fts_AFTER_INSERT AFTER INSERT ON `icd10_codes` BEGIN INSERT INTO `icd10_fts`(`docid`, `code`, `description`) VALUES (NEW.`rowid`, NEW.`code`, NEW.`description`); END",
    """
    CREATE TABLE IF NOT EXISTS `icd9_codes` (
        `code` TEXT NOT NULL,
        `chapter` TEXT NOT NULL,
        `description` TEXT NOT NULL,
        PRIMARY KEY(`code`)
    )
    """,
    "CREATE INDEX IF NOT EXISTS `index_icd9_codes_description` ON `icd9_codes` (`description`)",
    "CREATE VIRTUAL TABLE IF NOT EXISTS `icd9_fts` USING FTS4(`code` TEXT NOT NULL, `description` TEXT NOT NULL, tokenize=unicode61, content=`icd9_codes`)",
    "CREATE TRIGGER IF NOT EXISTS room_fts_content_sync_icd9_fts_BEFORE_UPDATE BEFORE UPDATE ON `icd9_codes` BEGIN DELETE FROM `icd9_fts` WHERE `docid`=OLD.`rowid`; END",
    "CREATE TRIGGER IF NOT EXISTS room_fts_content_sync_icd9_fts_BEFORE_DELETE BEFORE DELETE ON `icd9_codes` BEGIN DELETE FROM `icd9_fts` WHERE `docid`=OLD.`rowid`; END",
    "CREATE TRIGGER IF NOT EXISTS room_fts_content_sync_icd9_fts_AFTER_UPDATE AFTER UPDATE ON `icd9_codes` BEGIN INSERT INTO `icd9_fts`(`docid`, `code`, `description`) VALUES (NEW.`rowid`, NEW.`code`, NEW.`description`); END",
    "CREATE TRIGGER IF NOT EXISTS room_fts_content_sync_icd9_fts_AFTER_INSERT AFTER INSERT ON `icd9_codes` BEGIN INSERT INTO `icd9_fts`(`docid`, `code`, `description`) VALUES (NEW.`rowid`, NEW.`code`, NEW.`description`); END",
    "CREATE TABLE IF NOT EXISTS room_master_table (id INTEGER PRIMARY KEY,identity_hash TEXT)",
]

# =============================================================================
# URL FONTI UFFICIALI
# =============================================================================
AIFA_LISTE_PAGE = "https://www.aifa.gov.it/liste-dei-farmaci"
AIFA_BASE = "https://www.aifa.gov.it"
AIFA_CONFEZIONI_FORNITURA_URL = "https://drive.aifa.gov.it/farmaci/confezioni_fornitura.csv"
AIFA_ATC_URL = "https://drive.aifa.gov.it/farmaci/atc.csv"
AIFA_EQUIVALENTI_FALLBACK = "https://www.aifa.gov.it/documents/20142/825643/Lista_farmaci_equivalenti.csv"
AIFA_CLASSE_A_FALLBACK = "https://www.aifa.gov.it/documents/20142/3815901/Classe-A_per_principio-attivo_31-07-2026.csv"
AIFA_CLASSE_H_FALLBACK = "https://www.aifa.gov.it/documents/20142/3815901/Classe-H_per_principio-attivo_31-07-2026.csv"

WHO_ATC_CSV_URL = "https://raw.githubusercontent.com/fabkury/atcd/master/WHO%20ATC-DDD%202026-04-25.csv"

# TUTTI i 14 gruppi anatomici ATC disponibili su DDInter 2.0
DDINTER_CODES = ["A", "B", "C", "D", "G", "H", "J", "L", "M", "N", "P", "R", "S", "V"]
DDINTER_URL_TEMPLATE = "https://ddinter2.scbdd.com/static/media/download/ddinter_downloads_code_{code}.csv"

ISS_ICD10_XLS_URL = "https://www.epicentro.iss.it/mortalita/pdf/codici-ICD10-descrizioni.xls"

ICD10_CHAPTER_TITLES: Dict[str, str] = {
    "01": "I. Alcune malattie infettive e parassitarie (A00–B99)",
    "02": "II. Tumori (C00–D48)",
    "03": "III. Malattie del sangue e degli organi ematopoietici (D50–D89)",
    "04": "IV. Malattie endocrine, nutrizionali e metaboliche (E00–E90)",
    "05": "V. Disturbi psichici e comportamentali (F00–F99)",
    "06": "VI. Malattie del sistema nervoso (G00–G99)",
    "07": "VII. Malattie dell'occhio e degli annessi oculari (H00–H59)",
    "08": "VIII. Malattie dell'orecchio e dell'apofisi mastoide (H60–H95)",
    "09": "IX. Malattie del sistema circolatorio (I00–I99)",
    "10": "X. Malattie del sistema respiratorio (J00–J99)",
    "11": "XI. Malattie dell'apparato digerente (K00–K93)",
    "12": "XII. Malattie della cute e del tessuto sottocutaneo (L00–L99)",
    "13": "XIII. Malattie del sistema osteomuscolare e del tessuto connettivo (M00–M99)",
    "14": "XIV. Malattie dell'apparato genitourinario (N00–N99)",
    "15": "XV. Gravidanza, parto e puerperio (O00–O99)",
    "16": "XVI. Alcune condizioni morbose che hanno origine nel periodo perinatale (P00–P96)",
    "17": "XVII. Malformazioni congenite, deformazioni e anomalie cromosomiche (Q00–Q99)",
    "18": "XVIII. Sintomi, segni e risultati anomali di esami clinici e di laboratorio (R00–R99)",
    "19": "XIX. Traumatismi, avvelenamenti e alcune altre conseguenze di cause esterne (S00–T98)",
    "20": "XX. Cause esterne di morbosità e mortalità (V01–Y98)",
    "21": "XXI. Fattori influenzanti lo stato di salute e il ricorso ai servizi sanitari (Z00–Z99)",
    "22": "XXII. Codici per scopi speciali (U00–U85)",
}

USAN_TO_INN: Dict[str, str] = {
    "acetaminophen": "paracetamol",
    "albuterol": "salbutamol",
    "epinephrine": "adrenaline",
    "norepinephrine": "noradrenaline",
    "meperidine": "pethidine",
    "cyclosporine": "ciclosporin",
    "rifampin": "rifampicin",
    "glyburide": "glibenclamide",
    "levothyroxine": "levothyroxine sodium",
    "aspirin": "acetylsalicylic acid",
    "divalproex sodium": "valproic acid",
    "cromolyn": "cromoglicic acid",
    "cephalexin": "cefalexin",
    "cephazolin": "cefazolin",
    "mycophenolate mofetil": "mycophenolic acid",
    "nitroglycerin": "glyceryl trinitrate",
    "meclizine": "meclozine",
    "dicyclomine": "dicycloverine",
    "cholecalciferol": "colecalciferol",
    "phytonadione": "phytomenadione",
    "niacin": "nicotinic acid",
    "leucovorin": "calcium folinate",
    "chlorpheniramine": "chlorphenamine",
    "benztropine": "benzatropine",
    "scopolamine": "hyoscine",
    "ursodiol": "ursodeoxycholic acid",
    "alendronate": "alendronic acid",
    "risedronate": "risedronic acid",
    "ibandronate": "ibandronic acid",
    "pamidronate": "pamidronic acid",
    "clodronate": "clodronic acid",
    "valacyclovir": "valaciclovir",
    "acyclovir": "aciclovir",
    "amoxicillin": "amoxicillin",
    "clavulanate": "clavulanic acid",
    "phenobarbital": "phenobarbital",
    "methadone": "methadone",
}

SALT_SUFFIXES_EN = (
    " hydrochloride", " dihydrochloride", " sodium", " potassium", " calcium",
    " magnesium", " sulfate", " sulphate", " phosphate", " maleate", " fumarate",
    " tartrate", " succinate", " mesylate", " mesilate", " besylate", " besilate",
    " tosylate", " tosilate", " citrate", " acetate", " propionate", " dipropionate",
    " valerate", " furoate", " benzoate", " bromide", " chloride", " nitrate",
    " oxalate", " lactate", " gluconate", " carbonate", " bicarbonate", " hydrate",
    " monohydrate", " dihydrate", " trihydrate", " anhydrous", " disodium",
    " trisodium", " tromethamine", " trometamol", " meglumine", " olamine",
    " pamoate", " embonate", " decanoate", " enanthate", " cypionate", " acetonide",
    " hemifumarate", " hemihydrate", " esylate", " xinafoate", " bitartrate",
)

SALT_SUFFIXES_IT = (
    " cloridrato", " dicloridrato", " sodico", " sodica", " disodico", " potassico",
    " potassica", " calcico", " calcica", " magnesio", " solfato", " fosfato",
    " maleato", " fumarato", " tartrato", " succinato", " mesilato", " besilato",
    " tosilato", " citrato", " acetato", " propionato", " dipropionato", " valerato",
    " furoato", " benzoato", " bromuro", " cloruro", " nitrato", " ossalato",
    " lattato", " gluconato", " carbonato", " bicarbonato", " idrato", " monoidrato",
    " diidrato", " triidrato", " anidro", " anidra", " trometamolo", " meglumina",
    " pamoato", " decanoato", " enantato", " acetonide", " emifumarato", " emiidrato",
    " sale di sodio", " sale di potassio", " sale di calcio", " di potassio",
    " di sodio", " di calcio", " di magnesio", " sale sodico", " sale calcico",
)

HEADERS = {"User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64) PharmacyForMeds-ETL/2.1"}


# =============================================================================
# PARSER SEED CLINICO ESISTENTE (flag verificati + RCP 4.1-5.1 reali + interazioni)
# =============================================================================

class JsLiteralParser:
    def __init__(self, text: str, pos: int):
        self.s = text
        self.i = pos

    def skip(self):
        n = len(self.s)
        while self.i < n:
            c = self.s[self.i]
            if c.isspace():
                self.i += 1
            elif c == "/" and self.i + 1 < n and self.s[self.i + 1] == "/":
                self.i += 2
                while self.i < n and self.s[self.i] != "\n":
                    self.i += 1
            elif c == "/" and self.i + 1 < n and self.s[self.i + 1] == "*":
                self.i += 2
                while self.i + 1 < n and not (self.s[self.i] == "*" and self.s[self.i + 1] == "/"):
                    self.i += 1
                self.i += 2
            else:
                break

    def parse_value(self):
        self.skip()
        c = self.s[self.i]
        if c == "[":
            return self.parse_array()
        if c == "{":
            return self.parse_object()
        if c in ("'", '"'):
            return self.parse_string()
        if c == "-" or c.isdigit():
            return self.parse_number()
        if self.s.startswith("true", self.i):
            self.i += 4
            return True
        if self.s.startswith("false", self.i):
            self.i += 5
            return False
        if self.s.startswith("null", self.i):
            self.i += 4
            return None
        raise ValueError(f"Unexpected char {c!r} at {self.i}")

    def parse_array(self):
        out = []
        self.i += 1
        while True:
            self.skip()
            if self.s[self.i] == "]":
                self.i += 1
                break
            out.append(self.parse_value())
            self.skip()
            if self.s[self.i] == ",":
                self.i += 1
        return out

    def parse_object(self):
        out = {}
        self.i += 1
        while True:
            self.skip()
            if self.s[self.i] == "}":
                self.i += 1
                break
            if self.s[self.i] in ("'", '"'):
                key = self.parse_string()
            else:
                st = self.i
                while self.i < len(self.s) and (self.s[self.i].isalnum() or self.s[self.i] == "_"):
                    self.i += 1
                key = self.s[st : self.i]
            self.skip()
            assert self.s[self.i] == ":"
            self.i += 1
            out[key] = self.parse_value()
            self.skip()
            if self.s[self.i] == ",":
                self.i += 1
        return out

    def parse_string(self):
        q = self.s[self.i]
        self.i += 1
        buf = []
        while self.i < len(self.s):
            c = self.s[self.i]
            self.i += 1
            if c == q:
                break
            if c == "\\" and self.i < len(self.s):
                nxt = self.s[self.i]
                self.i += 1
                buf.append({"n": "\n", "r": "\r", "t": "\t"}.get(nxt, nxt))
            else:
                buf.append(c)
        return "".join(buf)

    def parse_number(self):
        st = self.i
        if self.s[self.i] == "-":
            self.i += 1
        is_float = False
        while self.i < len(self.s) and (self.s[self.i].isdigit() or self.s[self.i] == "."):
            if self.s[self.i] == ".":
                is_float = True
            self.i += 1
        raw = self.s[st : self.i]
        return float(raw) if is_float else int(raw)


def parse_ts_const(path: Path, const_name: str):
    if not path.exists():
        return []
    text = path.read_text(encoding="utf-8", errors="replace")
    m = re.search(rf"export\s+const\s+{re.escape(const_name)}\b[^=]*=", text)
    if not m:
        return []
    return JsLiteralParser(text, m.end()).parse_value()


def load_verified_seed_clinical_data(workspace_root: Path):
    """Carica flag clinici e RCP 4.1-5.1 reali dei 25 farmaci del seed iniziale + 22 interazioni dettagliate + ICD-9."""
    seed_drugs_raw = parse_ts_const(workspace_root / "src" / "data" / "seedDrugs.ts", "SEED_DRUGS")
    seed_by_aic6: Dict[str, dict] = {}
    for bundle in seed_drugs_raw:
        d = bundle.get("drug", {})
        aic6 = re.sub(r"\D", "", str(d.get("aic6", ""))).zfill(6)[:6]
        if aic6 and aic6 != "000000":
            seed_by_aic6[aic6] = {
                "flags": {
                    "hepaticFlag": d.get("hepaticFlag", "UNKNOWN"),
                    "renalFlag": d.get("renalFlag", "UNKNOWN"),
                    "pregnancyFlag": d.get("pregnancyFlag", "UNKNOWN"),
                    "lactationFlag": d.get("lactationFlag", "UNKNOWN"),
                    "pediatricFlag": d.get("pediatricFlag", "UNKNOWN"),
                },
                "rcp": bundle.get("rcp", []),
            }

    seed_interactions = parse_ts_const(workspace_root / "src" / "data" / "seedInteractions.ts", "SEED_INTERACTIONS")
    seed_icd9 = parse_ts_const(workspace_root / "src" / "data" / "seedIcd.ts", "SEED_ICD9_CODES")
    print(f"  [seed] Caricati {len(seed_by_aic6)} profili RCP/flag verificati, {len(seed_interactions)} testi interazioni IT, {len(seed_icd9)} ICD-9")
    return seed_by_aic6, seed_interactions, seed_icd9


# =============================================================================
# UTILITA' DOWNLOAD E NORMALIZZAZIONE
# =============================================================================

def download_file(url: str, dest: Path, force: bool = False, timeout: int = 90) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0 and not force:
        print(f"  [cache] {dest.name} ({dest.stat().st_size // 1024} KB)")
        return dest
    print(f"  [download] {url} -> {dest.name}")
    resp = requests.get(url, headers=HEADERS, timeout=timeout, stream=True)
    resp.raise_for_status()
    tmp = dest.with_suffix(dest.suffix + ".part")
    with open(tmp, "wb") as f:
        for chunk in resp.iter_content(chunk_size=65536):
            if chunk:
                f.write(chunk)
    tmp.replace(dest)
    print(f"    -> {dest.stat().st_size // 1024} KB scaricati")
    return dest


def discover_aifa_urls() -> Dict[str, str]:
    urls = {
        "classe_a": AIFA_CLASSE_A_FALLBACK,
        "classe_h": AIFA_CLASSE_H_FALLBACK,
        "equivalenti": AIFA_EQUIVALENTI_FALLBACK,
    }
    try:
        r = requests.get(AIFA_LISTE_PAGE, headers=HEADERS, timeout=30)
        r.raise_for_status()
        for link in re.findall(r'href="([^"]+\.csv)"', r.text, flags=re.IGNORECASE):
            full = link if link.startswith("http") else (AIFA_BASE + link)
            low = link.lower()
            if "classe-a_per_principio-attivo" in low:
                urls["classe_a"] = full
            elif "classe-h_per_principio-attivo" in low:
                urls["classe_h"] = full
            elif "lista_farmaci_equivalenti.csv" in low:
                urls["equivalenti"] = full
    except Exception as exc:
        print(f"  [warn] Scraping AIFA fallback ({exc})")
    return urls


def decode_csv_bytes(raw: bytes) -> str:
    for enc in ("utf-8-sig", "cp1252", "latin-1"):
        try:
            return raw.decode(enc)
        except UnicodeDecodeError:
            continue
    return raw.decode("latin-1", errors="replace")


def normalize_aic9(raw: str) -> str:
    digits = re.sub(r"\D", "", (raw or "").strip())
    if not digits:
        return ""
    return digits.zfill(9) if len(digits) <= 9 else digits[:9]


def parse_eur(raw: str) -> float:
    if not raw:
        return 0.0
    s = re.sub(r"[^0-9,\.]", "", raw.strip())
    if not s:
        return 0.0
    if "," in s and "." in s:
        s = s.replace(".", "").replace(",", ".")
    elif "," in s:
        s = s.replace(",", ".")
    try:
        val = float(s)
        return round(val, 2) if val >= 0 else 0.0
    except ValueError:
        return 0.0


def norm_key(text: str) -> str:
    if not text:
        return ""
    s = unicodedata.normalize("NFD", text.lower())
    s = "".join(ch for ch in s if unicodedata.category(ch) != "Mn")
    s = re.sub(r"\([^)]*\)", " ", s)
    s = re.sub(r"[^a-z0-9\s]", " ", s)
    return re.sub(r"\s+", " ", s).strip()


def strip_salts_en(name: str) -> str:
    s = norm_key(name)
    changed = True
    while changed:
        changed = False
        for suf in SALT_SUFFIXES_EN:
            if s.endswith(suf) and len(s) > len(suf) + 2:
                s = s[: -len(suf)].strip()
                changed = True
    return s


def strip_salts_it(name: str) -> str:
    s = norm_key(name)
    changed = True
    while changed:
        changed = False
        for suf in SALT_SUFFIXES_IT:
            if s.endswith(suf) and len(s) > len(suf) + 2:
                s = s[: -len(suf)].strip()
                changed = True
    return s


def clean_display_name(raw: str) -> str:
    s = re.sub(r"\s+", " ", (raw or "").strip())
    if not s:
        return ""
    if s.isupper():
        words = s.split(" ")
        keep_upper = {
            "EG", "DOC", "MYLAN", "TEVA", "SANDOZ", "ACTAVIS", "ACCORD", "KRKA",
            "PENSA", "ZENTIVA", "S.R.L.", "S.P.A.", "MG", "ML", "MCG", "UI",
            "HCT", "HCTZ", "XR", "SR", "CR", "MR", "RM", "RP", "OD", "IV", "EV", "IM",
            "II", "III", "IV", "A", "B", "B1", "B6", "B12", "C", "D", "D3", "E", "K",
        }
        out = []
        for idx, w in enumerate(words):
            if w in keep_upper or re.fullmatch(r"\d+[A-Z/]+", w):
                out.append(w)
            elif idx > 0 and w.lower() in {"e", "con", "di", "da", "in", "a", "per", "del", "della", "dei"}:
                out.append(w.lower())
            else:
                out.append(w.capitalize())
        return " ".join(out)
    return s


def canonical_italian_ingredient(raw: str) -> str:
    """Normalizza un singolo principio attivo in italiano (es. 'ACIDO ACETILSALICILICO' -> 'Acido acetilsalicilico')."""
    s = re.sub(r"\s+", " ", (raw or "").strip())
    if not s:
        return ""
    low = s.lower()
    return low[0].upper() + low[1:] if len(low) > 1 else low.upper()


def clean_active_ingredients(raw: str) -> str:
    s = re.sub(r"\s+", " ", (raw or "").strip())
    if not s or s.upper() in {"N.D.", "ND", "-", "NULL"}:
        return ""
    parts = [p.strip() for p in re.split(r"\s*(?:/|\+|;|\|)\s*", s) if p.strip()]
    cleaned = []
    seen = set()
    for p in parts:
        c = canonical_italian_ingredient(p)
        k = norm_key(c)
        if c and k not in seen:
            seen.add(k)
            cleaned.append(c)
    return " + ".join(cleaned)


def map_fornitura_to_prescription(fornitura: str, reimb_class: str) -> str:
    f = (fornitura or "").lower()
    if "da banco" in f or "otc" in f:
        return "OTC"
    if "non soggetti a prescrizione" in f or "senza obbligo di prescrizione" in f or "sop" in f:
        return "SOP"
    if "ambiente ospedaliero" in f or "strutture ad esso assimilabili" in f or "osp" in f:
        return "OSP"
    if "non ripetibile" in f and "limitat" in f:
        return "RNRL"
    if "limitat" in f:
        return "RRL"
    if "non ripetibile" in f:
        return "RNRL"
    if reimb_class == "H":
        return "OSP"
    return "RR"


# =============================================================================
# STAGE 1: AIFA DEDUPLICATO (AIC-6 UNIQUE, NO OMEOPATICI, NO IMPORT. PARALLELE)
# =============================================================================

def load_aifa_data(
    cache_dir: Path,
    seed_by_aic6: Dict[str, dict],
    force: bool,
) -> Tuple[List[dict], List[dict], List[dict], Dict[str, str]]:
    print("\n[1/4] Scaricamento e normalizzazione dataset ufficiali AIFA (deduplica rigorosa AIC-6)...")
    aifa_urls = discover_aifa_urls()

    f_fornitura = download_file(AIFA_CONFEZIONI_FORNITURA_URL, cache_dir / "aifa_confezioni_fornitura.csv", force)
    f_atc = download_file(AIFA_ATC_URL, cache_dir / "aifa_atc.csv", force)
    f_classe_a = download_file(aifa_urls["classe_a"], cache_dir / "aifa_classe_a.csv", force)
    f_classe_h = download_file(aifa_urls["classe_h"], cache_dir / "aifa_classe_h.csv", force)
    f_equiv = download_file(aifa_urls["equivalenti"], cache_dir / "aifa_equivalenti.csv", force)

    aifa_atc_map: Dict[str, str] = {}
    for row in csv.DictReader(io.StringIO(decode_csv_bytes(f_atc.read_bytes())), delimiter=";"):
        code = (row.get("CODICE_ATC") or "").strip().upper()
        desc = (row.get("DESCRIZIONE") or "").strip()
        if code and desc:
            aifa_atc_map[code] = canonical_italian_ingredient(desc)
    print(f"  ATC AIFA caricati: {len(aifa_atc_map)}")

    classe_a_by_aic9: Dict[str, dict] = {}
    reader_a = csv.reader(io.StringIO(decode_csv_bytes(f_classe_a.read_bytes())), delimiter=";")
    next(reader_a, [])
    for cols in reader_a:
        if len(cols) < 6:
            continue
        aic9 = normalize_aic9(cols[5])
        if aic9:
            classe_a_by_aic9[aic9] = {
                "pa": cols[0].strip(),
                "price": parse_eur(cols[3]),
                "in_trasp": (cols[7].strip().upper() == "X") if len(cols) > 7 else False,
            }

    classe_h_by_aic9: Dict[str, dict] = {}
    reader_h = csv.reader(io.StringIO(decode_csv_bytes(f_classe_h.read_bytes())), delimiter=";")
    next(reader_h, [])
    for cols in reader_h:
        if len(cols) < 8:
            continue
        aic9 = normalize_aic9(cols[7])
        if aic9:
            classe_h_by_aic9[aic9] = {
                "pa": cols[0].strip(),
                "price": parse_eur(cols[3]) or parse_eur(cols[4]) or parse_eur(cols[5]),
            }

    equiv_by_aic9: Dict[str, dict] = {}
    reader_e = csv.reader(io.StringIO(decode_csv_bytes(f_equiv.read_bytes())), delimiter=";")
    next(reader_e, [])
    for cols in reader_e:
        if len(cols) < 9:
            continue
        aic9 = normalize_aic9(cols[3])
        if aic9:
            equiv_by_aic9[aic9] = {
                "pa": cols[0].strip(),
                "atc": cols[2].strip().upper(),
                "ref_price": parse_eur(cols[7]),
                "pub_price": parse_eur(cols[8]),
            }

    drugs_by_aic6: Dict[str, dict] = {}
    packages_by_aic9: Dict[str, dict] = {}
    class_rank = {"A": 0, "H": 1, "C": 2}
    skipped_homeo = 0
    skipped_parallel = 0
    skipped_v03ax = 0

    for row in csv.DictReader(io.StringIO(decode_csv_bytes(f_fornitura.read_bytes())), delimiter=";"):
        if (row.get("STATO_AMMINISTRATIVO") or "").strip().lower() != "autorizzata":
            continue

        tipo_proc = (row.get("TIPO_PROCEDURA") or "").strip()
        tp_low = tipo_proc.lower()
        if tp_low == "omeopatico":
            skipped_homeo += 1
            continue
        if tp_low == "importazione parallela":
            skipped_parallel += 1
            continue

        aic9 = normalize_aic9(row.get("CODICE_AIC") or "")
        aic6 = re.sub(r"\D", "", (row.get("COD_FARMACO") or "").strip()).zfill(6)[:6]
        if not aic9 or len(aic6) != 6 or aic6 == "000000":
            continue

        atc = (row.get("CODICE_ATC") or "").strip().upper()
        eq = equiv_by_aic9.get(aic9)
        if (not atc or len(atc) < 5) and eq and eq["atc"]:
            atc = eq["atc"]

        # Escludi rimedi generici omeopatici / V03AX privi di principio attivo clinico standard
        if not atc or atc in {"N.D.", "ND"} or atc.startswith("V03AX"):
            skipped_v03ax += 1
            continue

        brand_raw = (row.get("DENOMINAZIONE") or "").strip()
        if not brand_raw:
            continue

        ca = classe_a_by_aic9.get(aic9)
        ch = classe_h_by_aic9.get(aic9)
        if ca is not None:
            reimb, price = "A", ca["price"]
        elif ch is not None:
            reimb, price = "H", ch["price"]
        elif eq is not None:
            reimb, price = "A", (eq["pub_price"] or eq["ref_price"])
        else:
            reimb, price = "C", 0.0

        pa_raw = (row.get("PA_ASSOCIATI") or "").strip()
        pa_clean = ""
        if eq and eq["pa"]:
            pa_clean = clean_active_ingredients(eq["pa"])
        elif ca and ca["pa"]:
            pa_clean = clean_active_ingredients(ca["pa"])
        elif ch and ch["pa"]:
            pa_clean = clean_active_ingredients(ch["pa"])
        if not pa_clean:
            pa_clean = clean_active_ingredients(pa_raw)
        if not pa_clean and atc in aifa_atc_map:
            pa_clean = aifa_atc_map[atc]
        if not pa_clean or norm_key(pa_clean) in {"altri prodotti terapeutici", "n d", "nd"}:
            skipped_v03ax += 1
            continue

        brand_clean = clean_display_name(brand_raw)
        fornitura = (row.get("FORNITURA") or "").strip()
        rx_type = map_fornitura_to_prescription(fornitura, reimb)

        is_generic = 0
        if eq is not None or (ca is not None and ca.get("in_trasp")):
            first_ing = norm_key(pa_clean.split("+")[0])
            brand_norm = norm_key(brand_clean)
            if first_ing and len(first_ing) >= 4 and (brand_norm.startswith(first_ing) or first_ing in brand_norm):
                is_generic = 1

        desc_raw = (row.get("DESCRIZIONE") or "").strip()
        forma = (row.get("FORMA") or "").strip()
        pkg_desc = desc_raw if desc_raw else forma
        if pkg_desc.isupper():
            pkg_desc = clean_display_name(pkg_desc)

        packages_by_aic9[aic9] = {
            "aic9": aic9,
            "aic6": aic6,
            "description": pkg_desc or brand_clean,
            "priceEur": price,
            "reimbursementClass": reimb,
        }

        holder = (row.get("RAGIONE_SOCIALE") or "").strip()
        link_fi = (row.get("LINK_FI") or "").strip()
        link_rcp = (row.get("LINK_RCP") or "").strip()

        existing = drugs_by_aic6.get(aic6)
        if existing is None:
            drugs_by_aic6[aic6] = {
                "aic6": aic6,
                "brandName": brand_clean,
                "activeIngredients": pa_clean,
                "atcCode": atc,
                "reimbursementClass": reimb,
                "prescriptionType": rx_type,
                "isGeneric": is_generic,
                "forma": forma,
                "holder": clean_display_name(holder),
                "tipoProcedura": tipo_proc,
                "fornitura": fornitura,
                "linkRcp": link_rcp,
                "linkFi": link_fi,
            }
        else:
            if class_rank[reimb] < class_rank[existing["reimbursementClass"]]:
                existing["reimbursementClass"] = reimb
                existing["prescriptionType"] = rx_type
            if len(atc) == 7 and len(existing["atcCode"]) < 7:
                existing["atcCode"] = atc
            if is_generic:
                existing["isGeneric"] = 1
            if not existing["linkRcp"] and link_rcp:
                existing["linkRcp"] = link_rcp
            if not existing["linkFi"] and link_fi:
                existing["linkFi"] = link_fi
            if (eq or ca or ch) and len(pa_clean) < len(existing["activeIngredients"]):
                existing["activeIngredients"] = pa_clean

    # Seconda deduplica pulita: se due AIC-6 distinti (es. vecchia + nuova autorizzazione dello stesso brand)
    # hanno identico (brandName.lower(), atcCode), accorpali sul singolo AIC-6 primario (preferendo seed / classe A / AIC6 minore)
    grouped_brand_atc: Dict[Tuple[str, str], List[dict]] = defaultdict(list)
    for d in drugs_by_aic6.values():
        grouped_brand_atc[(d["brandName"].lower(), d["atcCode"])].append(d)

    merged_aic6_redirect: Dict[str, str] = {}
    final_drugs_map: Dict[str, dict] = {}
    merged_dups = 0
    for (_, _), group in grouped_brand_atc.items():
        group.sort(
            key=lambda x: (
                0 if x["aic6"] in seed_by_aic6 else 1,
                class_rank[x["reimbursementClass"]],
                x["aic6"],
            )
        )
        primary = group[0]
        final_drugs_map[primary["aic6"]] = primary
        for dup in group[1:]:
            merged_aic6_redirect[dup["aic6"]] = primary["aic6"]
            merged_dups += 1

    sorted_drugs = sorted(final_drugs_map.values(), key=lambda d: (d["brandName"].lower(), d["aic6"]))
    aic6_to_id: Dict[str, int] = {}
    drugs_out: List[dict] = []
    rcp_out: List[dict] = []
    preserved_seed_count = 0

    for idx, d in enumerate(sorted_drugs, start=1):
        aic6 = d["aic6"]
        aic6_to_id[aic6] = idx
        seed_info = seed_by_aic6.get(aic6)

        if seed_info is not None:
            flags = seed_info["flags"]
            preserved_seed_count += 1
        else:
            # SICUREZZA CLINICA: MAI impostare "SAFE" (verde) se l'RCP non e' stato analizzato!
            flags = {
                "hepaticFlag": "UNKNOWN",
                "renalFlag": "UNKNOWN",
                "pregnancyFlag": "UNKNOWN",
                "lactationFlag": "UNKNOWN",
                "pediatricFlag": "UNKNOWN",
            }

        drugs_out.append(
            {
                "id": idx,
                "aic6": aic6,
                "brandName": d["brandName"],
                "activeIngredients": d["activeIngredients"],
                "atcCode": d["atcCode"],
                "reimbursementClass": d["reimbursementClass"],
                "prescriptionType": d["prescriptionType"],
                "isGeneric": d["isGeneric"],
                **flags,
            }
        )

        # Preserva le sezioni RCP 4.1-5.1 verificate del seed iniziale, piu' i dati regolatori reali AIFA
        if seed_info is not None and seed_info["rcp"]:
            for sec in seed_info["rcp"]:
                rcp_out.append(
                    {
                        "drugId": idx,
                        "sectionCode": sec["sectionCode"],
                        "sectionTitle": sec["sectionTitle"],
                        "contentText": sec["contentText"],
                    }
                )

        atc_desc = aifa_atc_map.get(d["atcCode"], "")
        reg_lines = [
            f"Denominazione: {d['brandName']} (AIC6: {aic6})",
            f"Principio attivo: {d['activeIngredients']}",
            f"Codice ATC: {d['atcCode']}" + (f" — {atc_desc}" if atc_desc else ""),
            f"Classe di rimborsabilità SSN: Classe {d['reimbursementClass']}",
            f"Titolare AIC: {d['holder']}" if d["holder"] else "",
            f"Forma farmaceutica: {d['forma']}" if d["forma"] else "",
            f"Regime di fornitura AIFA: {d['fornitura']}" if d["fornitura"] else "",
            f"Procedura autorizzativa: {d['tipoProcedura']}" if d["tipoProcedura"] else "",
        ]
        rcp_out.append(
            {
                "drugId": idx,
                "sectionCode": "1.0",
                "sectionTitle": "Dati regolatori ufficiali AIFA",
                "contentText": "\n".join(line for line in reg_lines if line),
            }
        )
        if d["linkRcp"] or d["linkFi"]:
            doc_lines = ["Documentazione ufficiale pubblicata dalla Banca Dati Farmaci AIFA:"]
            if d["linkRcp"]:
                doc_lines.append(f"• RCP (Riassunto delle Caratteristiche del Prodotto): {d['linkRcp']}")
            if d["linkFi"]:
                doc_lines.append(f"• Foglio Illustrativo (FI): {d['linkFi']}")
            rcp_out.append(
                {
                    "drugId": idx,
                    "sectionCode": "9.0",
                    "sectionTitle": "Stampati ufficiali AIFA (RCP / FI)",
                    "contentText": "\n".join(doc_lines),
                }
            )

    packages_out: List[dict] = []
    for pkg in packages_by_aic9.values():
        target_aic6 = merged_aic6_redirect.get(pkg["aic6"], pkg["aic6"])
        drug_id = aic6_to_id.get(target_aic6)
        if drug_id is not None:
            packages_out.append(
                {
                    "aic9": pkg["aic9"],
                    "drugId": drug_id,
                    "description": pkg["description"],
                    "priceEur": pkg["priceEur"],
                    "reimbursementClass": pkg["reimbursementClass"],
                }
            )

    cls_counts = Counter(d["reimbursementClass"] for d in drugs_out)
    gen_count = sum(1 for d in drugs_out if d["isGeneric"] == 1)
    print(
        f"  Escluse: {skipped_homeo:,} conf. omeopatiche, {skipped_parallel:,} importazioni parallele, "
        f"{skipped_v03ax:,} V03AX/non cliniche; accorpati {merged_dups} doppioni brand+ATC."
    )
    print(
        f"  -> Farmaci unici (AIC-6 UNIQUE): {len(drugs_out):,} "
        f"(A: {cls_counts['A']:,}, H: {cls_counts['H']:,}, C: {cls_counts['C']:,}, Equivalenti: {gen_count:,}, "
        f"Seed RCP preservati: {preserved_seed_count})"
    )
    print(f"  -> Confezioni uniche (AIC-9 UNIQUE): {len(packages_out):,}")
    return drugs_out, packages_out, rcp_out, aifa_atc_map


# =============================================================================
# STAGE 2: DDINTER 2.0 (TUTTI I 14 GRUPPI ATC) + MAPPING ATC-7 PREVALENTE AIFA
# =============================================================================

def english_inn_to_italian_candidates(en_norm: str) -> Set[str]:
    cands = {en_norm}
    base = en_norm.replace("ph", "f").replace("th", "t").replace("y", "i").replace("ch", "c")
    cands.add(base)
    if base.endswith("ic acid"):
        cands.add(f"acido {base[:-7].strip()}ico")
    elif base.endswith(" acid"):
        cands.add(f"acido {base[:-5].strip()}")
    for s in list(cands):
        if s.endswith("ine"):
            cands.add(s[:-1] + "a")
            cands.add(s[:-3] + "ina")
        elif s.endswith("ide"):
            cands.add(s[:-1] + "o")
        elif s.endswith("ate"):
            cands.add(s[:-1] + "o")
        elif s.endswith(("ol", "il", "al")):
            cands.add(s + "o")
        elif s.endswith("one"):
            cands.add(s[:-1] + "a")
        elif s.endswith("ium"):
            cands.add(s[:-2] + "o")
        elif s.endswith(("en", "in", "an")):
            cands.update({s + "e", s + "a", s + "o"})
        elif s.endswith("zole"):
            cands.add(s[:-1] + "o")
        elif s.endswith("statin"):
            cands.add(s + "a")
        elif s.endswith("prazole"):
            cands.add(s[:-1] + "o")
        elif s.endswith(("floxacin", "mycin", "micin", "cillin")):
            cands.add(s + "a")
        elif s.endswith("dipine"):
            cands.add(s[:-1] + "a")
    return cands


def load_ddinter_interactions(
    cache_dir: Path,
    drugs_aifa: List[dict],
    aifa_atc_map: Dict[str, str],
    seed_interactions: List[dict],
    force: bool,
) -> List[dict]:
    print("\n[2/4] Scaricamento completo DDInter 2.0 (tutti i 14 gruppi ATC) e mappatura su ATC-7 AIFA...")

    f_who = download_file(WHO_ATC_CSV_URL, cache_dir / "who_atc_ddd.csv", force)
    who_en_to_atcs: Dict[str, List[str]] = defaultdict(list)
    with open(f_who, "r", encoding="utf-8-sig", errors="replace") as f:
        for row in csv.DictReader(f):
            code = (row.get("atc_code") or "").strip().upper()
            name = (row.get("atc_name") or "").strip()
            if len(code) == 7 and name:
                for k in (norm_key(name), strip_salts_en(name)):
                    if k and code not in who_en_to_atcs[k]:
                        who_en_to_atcs[k].append(code)
    print(f"  Voci WHO ATC-7 inglesi caricate: {len(who_en_to_atcs):,}")

    # Frequenza reale per ogni ATC-7 nei farmaci italiani AIFA:
    # fondamentale per scegliere l'ATC sistemico prevalente (es. Ibuprofene -> M01AE01 e NON C01EB16!)
    aifa_atc_drug_count: Counter = Counter()
    aifa_atc_to_ing_counter: Dict[str, Counter] = defaultdict(Counter)
    aifa_norm_ing_to_atcs: Dict[str, Counter] = defaultdict(Counter)
    aifa_norm_ing_display: Dict[str, str] = {}

    for d in drugs_aifa:
        atc = d["atcCode"]
        parts = [p.strip() for p in d["activeIngredients"].split("+") if p.strip()]
        if len(atc) == 7:
            aifa_atc_drug_count[atc] += 1
            if len(parts) == 1:
                aifa_atc_to_ing_counter[atc][parts[0]] += 1
        for p in parts:
            for k in (norm_key(p), strip_salts_it(p)):
                if k:
                    if k not in aifa_norm_ing_display:
                        aifa_norm_ing_display[k] = p
                    if len(atc) == 7 and len(parts) == 1:
                        aifa_norm_ing_to_atcs[k][atc] += 1

    aifa_atc_to_canonical_it: Dict[str, str] = {}
    for atc in aifa_atc_drug_count:
        if aifa_atc_to_ing_counter[atc]:
            aifa_atc_to_canonical_it[atc] = aifa_atc_to_ing_counter[atc].most_common(1)[0][0]
        elif atc in aifa_atc_map:
            aifa_atc_to_canonical_it[atc] = aifa_atc_map[atc]

    # Preferenza per classi sistemiche rispetto a topici (D/S/M02) quando si sceglie l'ATC-7 canonico
    def atc_priority(atc: str) -> Tuple[int, int]:
        is_topical = 1 if (atc.startswith(("D", "S", "M02", "A01", "R01", "R02", "G01", "G02"))) else 0
        return (is_topical, -aifa_atc_drug_count.get(atc, 0))

    en_resolution_cache: Dict[str, Optional[Tuple[str, str]]] = {}

    def resolve_en_drug(en_name: str) -> Optional[Tuple[str, str]]:
        if en_name in en_resolution_cache:
            return en_resolution_cache[en_name]

        k_raw = norm_key(en_name)
        k_nosalt = strip_salts_en(en_name)
        search_keys = [k_raw]
        if k_nosalt and k_nosalt != k_raw:
            search_keys.append(k_nosalt)
        for k in list(search_keys):
            alias = USAN_TO_INN.get(k)
            if alias:
                search_keys.append(norm_key(alias))
                search_keys.append(strip_salts_en(alias))

        # 1) Match ufficiale WHO ATC-7: scegli l'ATC-7 sistemico piu' diffuso in AIFA!
        candidate_atcs: List[str] = []
        for sk in search_keys:
            for atc in who_en_to_atcs.get(sk, ()):
                if atc in aifa_atc_to_canonical_it and atc not in candidate_atcs:
                    candidate_atcs.append(atc)
        if candidate_atcs:
            candidate_atcs.sort(key=atc_priority)
            best_atc = candidate_atcs[0]
            res = (best_atc, aifa_atc_to_canonical_it[best_atc])
            en_resolution_cache[en_name] = res
            return res

        # 2) Fallback morfologico WHO INN verso principi attivi reali AIFA
        for sk in search_keys:
            for cand in english_inn_to_italian_candidates(sk):
                if cand in aifa_norm_ing_display:
                    it_name = aifa_norm_ing_display[cand]
                    atc_counts = aifa_norm_ing_to_atcs.get(cand)
                    best_atc = ""
                    if atc_counts:
                        best_atc = sorted(atc_counts.keys(), key=atc_priority)[0]
                    elif who_en_to_atcs.get(sk):
                        best_atc = who_en_to_atcs[sk][0]
                    res = (best_atc, it_name)
                    en_resolution_cache[en_name] = res
                    return res

        en_resolution_cache[en_name] = None
        return None

    # Indicizza le 22 interazioni con testi clinici italiani dettagliati dal seed (solo per arricchire le coppie reali)
    seed_rich_map: Dict[Tuple[str, str], dict] = {}
    for si in seed_interactions:
        a = norm_key(si.get("ingredientA", ""))
        b = norm_key(si.get("ingredientB", ""))
        if a and b:
            seed_rich_map[(min(a, b), max(a, b))] = si
        atc_a = (si.get("atcA") or "").strip().upper()
        atc_b = (si.get("atcB") or "").strip().upper()
        if len(atc_a) == 7 and len(atc_b) == 7:
            seed_rich_map[(min(atc_a, atc_b), max(atc_a, atc_b))] = si

    severity_rank = {"MAJOR": 0, "MODERATE": 1, "MINOR": 2}
    dedup_pairs: Dict[Tuple[str, str], dict] = {}
    total_raw_rows = 0
    unique_en_drugs: Set[str] = set()
    mapped_en_drugs: Set[str] = set()

    for code in DDINTER_CODES:
        url = DDINTER_URL_TEMPLATE.format(code=code)
        fpath = download_file(url, cache_dir / f"ddinter_code_{code}.csv", force)
        with open(fpath, "r", encoding="utf-8-sig", errors="replace") as f:
            for row in csv.DictReader(f):
                total_raw_rows += 1
                level_raw = (row.get("Level") or "").strip().upper()
                if level_raw not in severity_rank:
                    continue

                dd_a = (row.get("DDInterID_A") or "").strip()
                drug_a = (row.get("Drug_A") or "").strip()
                dd_b = (row.get("DDInterID_B") or "").strip()
                drug_b = (row.get("Drug_B") or "").strip()
                if not drug_a or not drug_b:
                    continue

                unique_en_drugs.add(drug_a)
                unique_en_drugs.add(drug_b)

                res_a = resolve_en_drug(drug_a)
                if res_a is not None:
                    mapped_en_drugs.add(drug_a)
                res_b = resolve_en_drug(drug_b)
                if res_b is not None:
                    mapped_en_drugs.add(drug_b)

                if res_a is None or res_b is None:
                    continue

                atc_a, it_a = res_a
                atc_b, it_b = res_b
                nk_a, nk_b = norm_key(it_a), norm_key(it_b)
                if not nk_a or not nk_b or nk_a == nk_b:
                    continue
                if atc_a and atc_b and atc_a == atc_b:
                    continue

                if nk_a <= nk_b:
                    pair_key = (nk_a, nk_b)
                    ordered = (atc_a, atc_b, it_a, it_b, dd_a, dd_b, drug_a, drug_b)
                else:
                    pair_key = (nk_b, nk_a)
                    ordered = (atc_b, atc_a, it_b, it_a, dd_b, dd_a, drug_b, drug_a)

                prev = dedup_pairs.get(pair_key)
                if prev is not None and severity_rank[prev["severity"]] <= severity_rank[level_raw]:
                    continue

                o_atc_a, o_atc_b, o_it_a, o_it_b, o_dd_a, o_dd_b, o_en_a, o_en_b = ordered

                rich = seed_rich_map.get(pair_key)
                if rich is None and len(o_atc_a) == 7 and len(o_atc_b) == 7:
                    rich = seed_rich_map.get((min(o_atc_a, o_atc_b), max(o_atc_a, o_atc_b)))

                if rich is not None:
                    mech_txt = rich["mechanism"]
                    effect_txt = rich["clinicalEffect"]
                    mgmt_txt = rich["management"]
                elif level_raw == "MAJOR":
                    mech_txt = f"Fonte: DDInter 2.0 ({o_dd_a} / {o_dd_b} — {o_en_a} + {o_en_b})."
                    effect_txt = (
                        f"Interazione classificata come MAGGIORE in DDInter 2.0 ({o_en_a} + {o_en_b}): "
                        "rischio clinicamente significativo di eventi avversi severi o perdita di efficacia."
                    )
                    mgmt_txt = (
                        "Evitare l'associazione o valutare un'alternativa terapeutica. Se indispensabile, "
                        "consultare l'RCP ufficiale AIFA e predisporre stretto monitoraggio clinico/laboratoristico."
                    )
                elif level_raw == "MODERATE":
                    mech_txt = f"Fonte: DDInter 2.0 ({o_dd_a} / {o_dd_b} — {o_en_a} + {o_en_b})."
                    effect_txt = (
                        f"Interazione classificata come MODERATA in DDInter 2.0 ({o_en_a} + {o_en_b}): "
                        "possibile alterazione farmacocinetica o farmacodinamica clinicamente rilevante."
                    )
                    mgmt_txt = (
                        "Monitorare attentamente efficacia e tollerabilità clinica; valutare eventuale adeguamento "
                        "posologico consultando l'RCP ufficiale AIFA."
                    )
                else:
                    mech_txt = f"Fonte: DDInter 2.0 ({o_dd_a} / {o_dd_b} — {o_en_a} + {o_en_b})."
                    effect_txt = (
                        f"Interazione classificata come MINORE in DDInter 2.0 ({o_en_a} + {o_en_b}): "
                        "effetto clinico generalmente limitato o incostante."
                    )
                    mgmt_txt = (
                        "Generalmente gestibile senza sospensione immediata; mantenere vigilanza clinica nei pazienti "
                        "fragili o in politerapia e fare riferimento all'RCP ufficiale AIFA."
                    )

                dedup_pairs[pair_key] = {
                    "atcA": o_atc_a,
                    "atcB": o_atc_b,
                    "ingredientA": o_it_a,
                    "ingredientB": o_it_b,
                    "severity": level_raw,
                    "mechanism": mech_txt,
                    "clinicalEffect": effect_txt,
                    "management": mgmt_txt,
                }

    interactions_out = sorted(
        dedup_pairs.values(),
        key=lambda x: (severity_rank[x["severity"]], x["ingredientA"].lower(), x["ingredientB"].lower()),
    )
    sev_counts = Counter(x["severity"] for x in interactions_out)
    print(
        f"  -> Righe grezze DDInter 2.0 (14 ATC): {total_raw_rows:,} | "
        f"Principi attivi DDInter mappati su AIFA: {len(mapped_en_drugs):,}/{len(unique_en_drugs):,}"
    )
    print(
        f"  -> Interazioni reali uniche mappate: {len(interactions_out):,} "
        f"(MAJOR: {sev_counts['MAJOR']:,}, MODERATE: {sev_counts['MODERATE']:,}, MINOR: {sev_counts['MINOR']:,})"
    )
    return interactions_out


# =============================================================================
# STAGE 3: ISS ICD-10 UFFICIALE IN ITALIANO
# =============================================================================

def chapter_label_from_num(chap_raw: str, code: str) -> str:
    digits = re.sub(r"\D", "", str(chap_raw or "").strip())
    if digits and digits.zfill(2) in ICD10_CHAPTER_TITLES:
        return ICD10_CHAPTER_TITLES[digits.zfill(2)]
    c = (code or "").upper()
    if not c:
        return "Altro"
    ch = c[0]
    if ch in ("A", "B"): return ICD10_CHAPTER_TITLES["01"]
    if ch == "C" or (ch == "D" and c[:3] <= "D48"): return ICD10_CHAPTER_TITLES["02"]
    if ch == "D": return ICD10_CHAPTER_TITLES["03"]
    if ch == "E": return ICD10_CHAPTER_TITLES["04"]
    if ch == "F": return ICD10_CHAPTER_TITLES["05"]
    if ch == "G": return ICD10_CHAPTER_TITLES["06"]
    if ch == "H" and c[:3] <= "H59": return ICD10_CHAPTER_TITLES["07"]
    if ch == "H": return ICD10_CHAPTER_TITLES["08"]
    if ch == "I": return ICD10_CHAPTER_TITLES["09"]
    if ch == "J": return ICD10_CHAPTER_TITLES["10"]
    if ch == "K": return ICD10_CHAPTER_TITLES["11"]
    if ch == "L": return ICD10_CHAPTER_TITLES["12"]
    if ch == "M": return ICD10_CHAPTER_TITLES["13"]
    if ch == "N": return ICD10_CHAPTER_TITLES["14"]
    if ch == "O": return ICD10_CHAPTER_TITLES["15"]
    if ch == "P": return ICD10_CHAPTER_TITLES["16"]
    if ch == "Q": return ICD10_CHAPTER_TITLES["17"]
    if ch == "R": return ICD10_CHAPTER_TITLES["18"]
    if ch in ("S", "T"): return ICD10_CHAPTER_TITLES["19"]
    if ch in ("V", "W", "X", "Y"): return ICD10_CHAPTER_TITLES["20"]
    if ch == "Z": return ICD10_CHAPTER_TITLES["21"]
    if ch == "U": return ICD10_CHAPTER_TITLES["22"]
    return "Altro"


def load_iss_icd10(cache_dir: Path, force: bool) -> List[dict]:
    print("\n[3/4] Scaricamento e parsing elenco ufficiale ICD-10 italiano (ISS / OMS)...")
    f_xls = download_file(ISS_ICD10_XLS_URL, cache_dir / "codici-ICD10-descrizioni.xls", force)
    wb = xlrd.open_workbook(str(f_xls))
    codes_map: Dict[str, dict] = {}
    cat_to_chapter: Dict[str, str] = {}

    def clean_cell(val) -> str:
        if isinstance(val, float) and val.is_integer():
            return str(int(val))
        return re.sub(r"\s+", " ", str(val or "").strip())

    for sheet_name in ("categorie_mlt_tmt", "categorie_mod_lsn"):
        if sheet_name not in wb.sheet_names():
            continue
        sh = wb.sheet_by_name(sheet_name)
        for r in range(sh.nrows):
            code = clean_cell(sh.cell_value(r, 0)).upper()
            if not re.fullmatch(r"[A-Z]\d{2}", code):
                continue
            desc = clean_cell(sh.cell_value(r, 3))
            if not desc:
                continue
            chap = chapter_label_from_num(clean_cell(sh.cell_value(r, 1)), code)
            cat_to_chapter[code] = chap
            codes_map[code] = {"code": code, "chapter": chap, "description": desc}

    for sheet_name in ("sottocategorie_mlt_tmt", "sottocategorie_mod_lsn"):
        if sheet_name not in wb.sheet_names():
            continue
        sh = wb.sheet_by_name(sheet_name)
        for r in range(sh.nrows):
            cat = clean_cell(sh.cell_value(r, 0)).upper()
            sub = clean_cell(sh.cell_value(r, 1)).upper()
            desc = clean_cell(sh.cell_value(r, 2))
            if not re.fullmatch(r"[A-Z]\d{2}", cat) or not re.fullmatch(r"[0-9A-Z]+", sub) or not desc:
                continue
            full_code = f"{cat}.{sub}"
            chap = cat_to_chapter.get(cat) or chapter_label_from_num("", cat)
            codes_map[full_code] = {"code": full_code, "chapter": chap, "description": desc}

    icd10_out = sorted(codes_map.values(), key=lambda x: x["code"])
    print(f"  -> Codici ICD-10 italiani ufficiali ISS importati: {len(icd10_out):,}")
    return icd10_out


# =============================================================================
# STAGE 4: SCRITTURA SQLITE COMPATIBILE ROOM + FTS4 + VERIFICA RIGOROSA
# =============================================================================

def build_sqlite_database(
    output_db: Path,
    drugs: List[dict],
    packages: List[dict],
    rcp_sections: List[dict],
    interactions: List[dict],
    icd10_codes: List[dict],
    icd9_codes: List[dict],
) -> None:
    print(f"\n[4/4] Generazione database Room-compatibile (FTS4 + indici UNIQUE): {output_db}")
    output_db.parent.mkdir(parents=True, exist_ok=True)
    tmp_db = output_db.with_suffix(".db.tmp")
    if tmp_db.exists():
        tmp_db.unlink()

    conn = sqlite3.connect(str(tmp_db))
    try:
        conn.execute("PRAGMA journal_mode = DELETE")
        conn.execute("PRAGMA synchronous = OFF")
        conn.execute("PRAGMA foreign_keys = OFF")

        cur = conn.cursor()
        for stmt in ROOM_DDL:
            cur.execute(stmt)
        cur.execute(
            "INSERT OR REPLACE INTO room_master_table (id, identity_hash) VALUES (42, ?)",
            (ROOM_IDENTITY_HASH,),
        )

        cur.executemany(
            """
            INSERT INTO drugs (
                id, aic6, brandName, activeIngredients, atcCode,
                reimbursementClass, prescriptionType, isGeneric,
                hepaticFlag, renalFlag, pregnancyFlag, lactationFlag, pediatricFlag,
                rcpGroupKey
            ) VALUES (
                :id, :aic6, :brandName, :activeIngredients, :atcCode,
                :reimbursementClass, :prescriptionType, :isGeneric,
                :hepaticFlag, :renalFlag, :pregnancyFlag, :lactationFlag, :pediatricFlag,
                ''
            )
            """,
            drugs,
        )

        cur.executemany(
            """
            INSERT INTO packages (aic9, drugId, description, priceEur, reimbursementClass)
            VALUES (:aic9, :drugId, :description, :priceEur, :reimbursementClass)
            """,
            packages,
        )

        cur.executemany(
            """
            INSERT INTO rcp_sections (drugId, sectionCode, sectionTitle, contentText)
            VALUES (:drugId, :sectionCode, :sectionTitle, :contentText)
            """,
            rcp_sections,
        )

        cur.executemany(
            """
            INSERT INTO interactions (
                atcA, atcB, ingredientA, ingredientB, severity,
                mechanism, clinicalEffect, management
            ) VALUES (
                :atcA, :atcB, :ingredientA, :ingredientB, :severity,
                :mechanism, :clinicalEffect, :management
            )
            """,
            interactions,
        )

        cur.executemany(
            "INSERT INTO icd10_codes (code, chapter, description) VALUES (:code, :chapter, :description)",
            icd10_codes,
        )

        if icd9_codes:
            cur.executemany(
                "INSERT INTO icd9_codes (code, chapter, description) VALUES (:code, :chapter, :description)",
                icd9_codes,
            )

        # Ricostruisci gli indici full-text FTS4 (unicode61)
        cur.execute("INSERT INTO drugs_fts(drugs_fts) VALUES('rebuild')")
        cur.execute("INSERT INTO icd10_fts(icd10_fts) VALUES('rebuild')")
        cur.execute("INSERT INTO icd9_fts(icd9_fts) VALUES('rebuild')")

        conn.commit()
        cur.execute(f"PRAGMA user_version = {ROOM_DB_VERSION}")
        cur.execute("PRAGMA foreign_keys = ON")
        cur.execute("ANALYZE")
        conn.commit()
    finally:
        conn.close()

    if output_db.exists():
        output_db.unlink()
    tmp_db.replace(output_db)
    print(f"  -> File generato: {output_db} ({output_db.stat().st_size / (1024 * 1024):.2f} MB)")


def verify_database(db_path: Path) -> None:
    print("\n=== VERIFICA INTEGRITA', DEDUPLICA, FLAG CLINICI, FTS4 E 5 COPPIE INTERAZIONI ===")
    conn = sqlite3.connect(str(db_path))
    cur = conn.cursor()

    assert cur.execute("PRAGMA integrity_check").fetchone()[0] == "ok"
    assert len(cur.execute("PRAGMA foreign_key_check").fetchall()) == 0
    assert cur.execute("PRAGMA user_version").fetchone()[0] == ROOM_DB_VERSION
    assert cur.execute("SELECT identity_hash FROM room_master_table WHERE id = 42").fetchone()[0] == ROOM_IDENTITY_HASH

    tables = ["drugs", "packages", "rcp_sections", "interactions", "icd10_codes", "icd9_codes"]
    for t in tables:
        print(f"  - {t:14s}: {cur.execute(f'SELECT COUNT(*) FROM {t}').fetchone()[0]:,}")

    # 1) Verifica Pantorc unico (deve essere ESATTAMENTE 1!)
    pantorc_rows = cur.execute("SELECT id, aic6, brandName, activeIngredients, atcCode, hepaticFlag, pregnancyFlag FROM drugs WHERE LOWER(brandName) = 'pantorc'").fetchall()
    print(f"\n[Check Pantorc] Occorrenze esatte: {len(pantorc_rows)} -> {pantorc_rows}")
    assert len(pantorc_rows) == 1, f"ATTESO 1 Pantorc, trovati {len(pantorc_rows)}!"

    # 2) Verifica nessuna falsa sicurezza (flag UNKNOWN sui farmaci senza RCP, flag reali preservati su Coumadin)
    coumadin = cur.execute("SELECT aic6, brandName, hepaticFlag, renalFlag, pregnancyFlag, lactationFlag, pediatricFlag FROM drugs WHERE LOWER(brandName) = 'coumadin'").fetchone()
    unknown_cnt = cur.execute("SELECT COUNT(*) FROM drugs WHERE pregnancyFlag = 'UNKNOWN'").fetchone()[0]
    print(f"[Check Flag Clinici] Coumadin={coumadin} | Farmaci con flag UNKNOWN (senza RCP): {unknown_cnt:,}")
    assert coumadin is not None and coumadin[4] != "SAFE", "Coumadin NON deve risultare SAFE in gravidanza!"
    assert unknown_cnt > 9000, "I farmaci privi di RCP devono avere flag UNKNOWN!"

    # 3) Verifica FTS4 su drugs_fts e icd10_fts
    t0 = time.perf_counter()
    fts_drugs = cur.execute("SELECT drugs.brandName, drugs.aic6 FROM drugs JOIN drugs_fts ON drugs.id = drugs_fts.docid WHERE drugs_fts MATCH 'pantorc*' LIMIT 50").fetchall()
    ms_d = (time.perf_counter() - t0) * 1000
    t0 = time.perf_counter()
    fts_icd = cur.execute("SELECT icd10_codes.code, icd10_codes.description FROM icd10_codes JOIN icd10_fts ON icd10_codes.rowid = icd10_fts.docid WHERE icd10_fts MATCH 'ipertension*' LIMIT 50").fetchall()
    ms_i = (time.perf_counter() - t0) * 1000
    print(f"[Check FTS4] drugs_fts('pantorc*') -> {len(fts_drugs)} righe in {ms_d:.2f} ms | icd10_fts('ipertension*') -> {len(fts_icd)} righe in {ms_i:.2f} ms")
    assert len(fts_drugs) >= 1 and len(fts_icd) >= 1

    # 4) Verifica obbligatoria delle 5 coppie cliniche reali (+ farmaco di associazione)
    def test_pair(brand_a: str, brand_b: str):
        da = cur.execute("SELECT id, brandName, activeIngredients, atcCode FROM drugs WHERE LOWER(brandName) = LOWER(?) LIMIT 1", (brand_a,)).fetchone()
        db = cur.execute("SELECT id, brandName, activeIngredients, atcCode FROM drugs WHERE LOWER(brandName) = LOWER(?) LIMIT 1", (brand_b,)).fetchone()
        assert da is not None, f"Farmaco non trovato: {brand_a}"
        assert db is not None, f"Farmaco non trovato: {brand_b}"

        def resolve_atcs_and_ings(drug_row):
            ings = [p.strip() for p in re.split(r"[+/;,]", drug_row[2]) if p.strip()]
            atcs = {drug_row[3].upper()} if len(drug_row[3]) == 7 else set()
            for ing in ings:
                r = cur.execute(
                    "SELECT atcCode FROM drugs WHERE LOWER(activeIngredients) = LOWER(?) AND LENGTH(atcCode) = 7 GROUP BY atcCode ORDER BY COUNT(*) DESC LIMIT 1",
                    (ing,),
                ).fetchone()
                if r:
                    atcs.add(r[0].upper())
            return atcs, {norm_key(i) for i in ings}

        atcs_a, ings_a = resolve_atcs_and_ings(da)
        atcs_b, ings_b = resolve_atcs_and_ings(db)
        all_atcs = list(atcs_a | atcs_b)
        ph = ",".join("?" for _ in all_atcs)
        candidates = cur.execute(
            f"SELECT atcA, atcB, ingredientA, ingredientB, severity FROM interactions WHERE atcA IN ({ph}) OR atcB IN ({ph})",
            all_atcs + all_atcs,
        ).fetchall()
        hits = []
        for r_atc_a, r_atc_b, r_ing_a, r_ing_b, sev in candidates:
            ra, rb = r_atc_a.upper(), r_atc_b.upper()
            na, nb = norm_key(r_ing_a), norm_key(r_ing_b)
            if ((ra in atcs_a and rb in atcs_b) or (ra in atcs_b and rb in atcs_a)) or (
                (na in ings_a and nb in ings_b) or (na in ings_b and nb in ings_a)
            ):
                hits.append((r_ing_a, r_atc_a, r_ing_b, r_atc_b, sev))
        print(f"  [TEST] {da[1]} ({da[3]}) + {db[1]} ({db[3]}) => {len(hits)} interazione/i: {hits[:2]}")
        assert len(hits) >= 1, f"FALLITO: nessuna interazione trovata per {brand_a} + {brand_b}!"

    print("\nTest automatico interazioni su coppie reali (matching ATC-7 + associazioni):")
    test_pair("Coumadin", "Cardioaspirin")
    test_pair("Coumadin", "Klacid")
    test_pair("Triatec", "Brufen")
    test_pair("Lasix", "Brufen")
    test_pair("Eliquis", "Klacid")
    test_pair("Triatec HCT", "Brufen")

    conn.close()
    print("\nTUTTE LE VERIFICHE COMPLETATE CON SUCCESSO!")


def main() -> None:
    parser = argparse.ArgumentParser(description="Genera prontuario_completo.db da fonti ufficiali AIFA, DDInter 2.0 (14 ATC) e ISS ICD-10.")
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent / "prontuario_completo.db")
    parser.add_argument("--force-download", action="store_true")
    args = parser.parse_args()

    script_dir = Path(__file__).resolve().parent
    workspace_root = script_dir.parent
    cache_dir = script_dir / "raw_cache"

    t0 = time.perf_counter()
    seed_by_aic6, seed_interactions, seed_icd9 = load_verified_seed_clinical_data(workspace_root)
    drugs, packages, rcp_sections, aifa_atc_map = load_aifa_data(cache_dir, seed_by_aic6, args.force_download)
    interactions = load_ddinter_interactions(cache_dir, drugs, aifa_atc_map, seed_interactions, args.force_download)
    icd10_codes = load_iss_icd10(cache_dir, args.force_download)

    # Carica tutti i codici ufficiali ICD-9-CM 2007 italiani (+ DM 28/10/2020 COVID-19) tramite import_icd9.py
    from import_icd9 import load_official_icd9_codes
    icd9_codes = load_official_icd9_codes(cache_dir, args.force_download) or seed_icd9

    build_sqlite_database(args.output, drugs, packages, rcp_sections, interactions, icd10_codes, icd9_codes)
    verify_database(args.output)
    print(f"\nTempo totale ETL: {time.perf_counter() - t0:.1f}s")


if __name__ == "__main__":
    main()
