#!/usr/bin/env python3
"""
Pharmacy for Meds — Official AIFA RCP Scraper & Clinical Flag Classifier
========================================================================
Scarica gli RCP ufficiali AIFA (PDF) per l'intero prontuario (~9.600 farmaci),
raggruppati in modo intelligente per ATC-7 (+ macro-via solo dove l'ATC-7 ha
vie distinte, con fallback automatico su ATC-7 puro e ripescaggio per singolo AIC-6).

Caratteristiche:
  - 100% riprendibile: salva il testo pulito compresso in `etl_database/rcp_cache/texts/{aic6}.txt.gz`
    e i fallimenti in `etl_database/rcp_cache/status.json`.
  - Fallback a cascata dentro ogni gruppo ATC-7 (originatore -> 2° -> 3° ... generici).
  - Parser QRD/EMA robusto su intestazioni sia inline che su 2 righe (es. "4.1\nIndicazioni terapeutiche").
  - Rimozione intestazioni/piè di pagina AIFA ripetitivi.
  - Classificazione deterministica dei 5 badge clinici (Fegato, Rene, Gravidanza, Allattamento, Pediatria)
    dai testi reali di 4.1-4.6: MAI "SAFE" come fallback!
  - Architettura DB anti-gonfiamento: salva le sezioni condivise 4.1-5.1 UNA SOLA VOLTA per gruppo
    in `rcp_group_sections` e propaga `rcpGroupKey` + i 5 flag clinici al 100% dei farmaci del gruppo
    (mantenendo 1.0 e 9.0 specifici per ogni singolo AIC-6).
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import re
import sqlite3
import threading
import time
import unicodedata
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

import pymupdf
import requests

# Aggiornato 1:1 con AppDatabase_Impl.kt (Room schema con drugs.rcpGroupKey + rcp_group_sections)
ROOM_DB_VERSION = 1
ROOM_IDENTITY_HASH = "bcb52f72722451b1ab62a607d4264453"

HEADERS = {
    "User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64) PharmacyForMeds-RCP-ETL/3.0",
    "Accept": "application/pdf,application/octet-stream,*/*",
}

TARGET_SECTIONS: List[Tuple[str, str]] = [
    ("4.1", "Indicazioni terapeutiche"),
    ("4.2", "Posologia e modo di somministrazione"),
    ("4.3", "Controindicazioni"),
    ("4.4", "Avvertenze speciali e precauzioni d'impiego"),
    ("4.5", "Interazioni con altri medicinali ed altre forme d'interazione"),
    ("4.6", "Fertilità, gravidanza e allattamento"),
    ("4.7", "Effetti sulla capacità di guidare veicoli e sull'uso di macchinari"),
    ("4.8", "Effetti indesiderati"),
    ("4.9", "Sovradosaggio"),
    ("5.1", "Proprietà farmacodinamiche"),
    ("5.2", "Proprietà farmacocinetiche"),
    ("5.3", "Dati preclinici di sicurezza"),
]
TARGET_CODES = {c for c, _ in TARGET_SECTIONS}
CANONICAL_TITLES = dict(TARGET_SECTIONS)

# Tutte le sezioni QRD usate come delimitatori di inizio/fine (inclusi 6 / 6.1 come fine di 5.3)
QRD_HEADING_SPECS: List[Tuple[str, str]] = [
    ("4.1", r"indicazion[ei]\s+terapeutich[ei]"),
    ("4.2", r"posologia(?:\s+e\s+modo\s+di\s+somministrazione)?"),
    ("4.3", r"controindicazion[ei]"),
    ("4.4", r"(?:special[ei]\s+)?avvertenz[ae]|precauzion[ei]\s+(?:d['’\s]*impiego|per\s+l['’]uso)"),
    ("4.5", r"interazion[ei]\s+con\s+altri\s+medicinal[ei]|interazion[ei]\s+farmacologich[ei]"),
    ("4.6", r"(?:uso\s+(?:in\s+caso\s+di\s+|in\s+)?)?(?:fer\w*it[àáa'’]*\s*,?\s*)?gravidanza(?:\s+ed?\s+(?:di\s+)?allattamento)?|gravidanza\s*,\s*allattamento"),
    ("4.7", r"effetti\s+(?:sulla\s+capacit|guida)|capacit[àáa'’]\s+di\s+guidare"),
    ("4.8", r"effetti\s+indesiderati|reazioni\s+avverse"),
    ("4.9", r"sovradosaggio"),
    ("5.1", r"(?:propr\w*t[àáa'’]\s+)?farmaco[\-\s]*dinamich[ei]|farmacodinamica"),
    ("5.2", r"(?:propr\w*t[àáa'’]\s+)?farmaco[\-\s]*cinetich[ei]|farmacocinetica"),
    ("5.3", r"dati\s+(?:pre[\-\s]*clinici|di\s+sicurezza\s+pre[\-\s]*clinica)|sicurezza\s+pre[\-\s]*clinica"),
    ("6",   r"informazioni\s+farmaceutich[ei]"),
    ("6.0", r"informazioni\s+farmaceutich[ei]"),
    ("6.1", r"(?:elenco\s+degli\s+)?eccipienti"),
]

SECTION_ORDER_INDEX: Dict[str, int] = {
    code: i for i, (code, _) in enumerate(QRD_HEADING_SPECS)
}

# Compila regex per ciascuna sezione QRD:
# Supporta: "4.1 Indicazioni...", "4.1. Indicazioni...", "4.1) Indicazioni...", "4.1 - Indicazioni...", "4.1\nIndicazioni..."
QRD_COMPILED: List[Tuple[str, re.Pattern]] = []
for _code, _title_pat in QRD_HEADING_SPECS:
    _esc = re.escape(_code)
    _pat = re.compile(
        rf"(?im)^[ \t]*{_esc}[\.\):]?[ \t]*(?:[-–—][ \t]*)?(?:\n[ \t]*)?(?:{_title_pat})[^\n]*$"
    )
    QRD_COMPILED.append((_code, _pat))

# Anche delimitatore "6. INFORMAZIONI FARMACEUTICHE" o "ALLEGATO II" o secondo "1. DENOMINAZIONE"
ANNEX_STOP_RE = re.compile(
    r"(?im)^[ \t]*(?:ALLEGATO\s+(?:II|III)\b|6[\.\)]?[ \t]*(?:[-–—][ \t]*)?(?:\n[ \t]*)?INFORMAZIONI\s+FARMACEUTICHE\b|1[\.\)]?[ \t]*(?:[-–—][ \t]*)?(?:\n[ \t]*)?DENOMINAZIONE\s+DEL\s+MEDICINALE\b)"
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
    " cilexetil", " medoxomil", " pivoxil", " axetil", " proxetil", " mofetile",
)

MAX_SECTION_CHARS = 24000


def norm_key(text: str) -> str:
    s = unicodedata.normalize("NFKD", (text or "").lower())
    s = "".join(ch for ch in s if not unicodedata.combining(ch))
    s = re.sub(r"[^a-z0-9]+", " ", s).strip()
    return s


def strip_italian_salts(text: str) -> str:
    parts = [p.strip() for p in re.split(r"[+/;,]", text or "") if p.strip()]
    cleaned = []
    for p in parts:
        nk = norm_key(p)
        changed = True
        while changed:
            changed = False
            for suf in SALT_SUFFIXES_IT:
                if nk.endswith(suf):
                    nk = nk[: -len(suf)].strip()
                    changed = True
        if nk:
            cleaned.append(nk)
    return "+".join(sorted(set(cleaned)))


def macro_route(forma: str) -> str:
    fl = (forma or "").lower()
    if any(k in fl for k in ("collirio", "oftalmic", "oculare", "gocce auricolar", "auricolare")):
        return "OPHTH_OTOL"
    if any(k in fl for k in (
        "crema", "unguento", "pomata", "gel cutaneo", "lozione", "schiuma cutanea",
        "soluzione cutanea", "cerotto medicato", "shampoo", "smalto", "emulsione cutanea",
        "polvere cutanea", "spray cutaneo", "gel per uso cutaneo", "paste cutanea"
    )):
        return "TOPICAL"
    if any(k in fl for k in (
        "inalaz", "nebulizz", "spray nasale", "polvere per inalazione",
        "soluzione da nebulizzare", "aerosol", "gocce nasali", "unguento nasale"
    )):
        return "INHALED_NASAL"
    if any(k in fl for k in ("vaginale", "ovuli", "candela", "lavanda vaginale")):
        return "VAGINAL"
    return "SYSTEMIC"


# =============================================================================
# PULIZIA TESTO PDF AIFA & PARSING SEZIONI QRD (4.1 - 5.1)
# =============================================================================

AIFA_BOILERPLATE_PATTERNS = [
    re.compile(r"(?i)^\s*Documento reso disponibile da AIFA il\s+\d{1,2}/\d{1,2}/\d{2,4}.*$"),
    re.compile(r"(?i)^\s*Agenzia Italiana del Farmaco\s*$"),
    re.compile(r"(?i)^\s*Esula dalla competenza dell['’]AIFA.*$"),
    re.compile(r"(?i)^\s*diritti di propriet[àa] industriale e la tutela brevettuale.*$"),
    re.compile(r"(?i)^\s*(?:medicinali e,\s*)?pertanto,\s*l['’]Agenzia non pu[òo] essere ritenuta responsabile.*$"),
    re.compile(r"(?i)^\s*all['’]immissione in commercio\s*\(o titolare AIC\)\.?\s*$"),
    re.compile(r"(?i)^\s*(?:in alcun modo di )?eventuali violazioni da parte del titolare.*$"),
    re.compile(r"(?i)^\s*Pagina\s+\d+(?:\s+di\s+\d+)?\s*$"),
    re.compile(r"^\s*[-–—]?\s*\d{1,3}\s*[-–—]?\s*$"),
]


def _strip_boilerplate_text(text: str) -> str:
    # Rimuovi blocchi boilerplate AIFA anche se fusi o spezzati in modo anomalo su più righe
    text = re.sub(
        r"(?is)Documento reso disponibile da AIFA il\s+\d{1,2}/\d{1,2}/\d{2,4}\s*"
        r"(?:Esula dalla competenza dell['’]AIFA.*?titolare AIC\)\.?)?",
        "",
        text,
    )
    text = re.sub(
        r"(?is)Esula dalla competenza dell['’]AIFA.*?(?:titolare AIC\)\.?|all['’]immissione in commercio\.?)",
        "",
        text,
    )
    text = re.sub(
        r"(?is)pertanto,\s*l['’]Agenzia non pu[òo] essere ritenuta responsabile.*?(?:titolare AIC\)\.?|all['’]immissione in commercio\.?)",
        "",
        text,
    )
    text = re.sub(r"(?im)\bAgenzia Italiana del Farmaco\b", "", text)
    return text


def extract_clean_text_from_pdf(pdf_bytes: bytes) -> str:
    doc = pymupdf.open(stream=pdf_bytes, filetype="pdf")
    cleaned_pages: List[str] = []
    try:
        for page in doc:
            raw = page.get_text("text") or ""
            raw = raw.replace("\u00a0", " ").replace("\r\n", "\n").replace("\r", "\n")
            kept_lines: List[str] = []
            for line in raw.split("\n"):
                s = line.strip()
                if not s:
                    kept_lines.append("")
                    continue
                if any(pat.match(s) for pat in AIFA_BOILERPLATE_PATTERNS):
                    continue
                kept_lines.append(line.rstrip())
            cleaned_pages.append("\n".join(kept_lines))
    finally:
        doc.close()

    full = _strip_boilerplate_text("\n".join(cleaned_pages))
    # Rimuovi sillabazione di fine riga ("sommini-\nstrazione" -> "somministrazione")
    full = re.sub(r"([a-zàèéìòù])-\n([a-zàèéìòù])", r"\1\2", full)
    full = re.sub(r"\n{3,}", "\n\n", full)
    return full.strip()


def reflow_section_body(body: str) -> str:
    """Pulisce il corpo di una sezione QRD rendendolo leggibile e compatto senza perdere struttura."""
    if not body:
        return ""
    lines = [ln.strip() for ln in body.split("\n")]
    out_paras: List[str] = []
    buf: List[str] = []

    def flush():
        if buf:
            out_paras.append(" ".join(buf))
            buf.clear()

    bullet_re = re.compile(r"^(?:[-•●▪◦*]|\d+\)|[a-z]\)|Tabella\s+\d)", re.IGNORECASE)
    subhead_re = re.compile(
        r"^(?:Posologia|Modo di somministrazione|Popolazioni speciali|Popolazione pediatrica|"
        r"Bambini e adolescenti|Anziani|Pazienti anziani|Compromissione renale|Insufficienza renale|"
        r"Compromissione epatica|Insufficienza epatica|Gravidanza|Allattamento|Fertilit[àa]|"
        r"Donne in et[àa] fertile|Meccanismo d['’]azione|Effetti farmacodinamici|Efficacia e sicurezza clinica|"
        r"Riassunto del profilo di sicurezza|Tabella delle reazioni avverse|Segnalazione delle reazioni avverse|"
        r"Descrizione di reazioni avverse selezionate)\b",
        re.IGNORECASE,
    )

    for ln in lines:
        if not ln:
            flush()
            continue
        if bullet_re.match(ln):
            flush()
            buf.append(ln)
        elif subhead_re.match(ln) and len(ln) <= 95:
            flush()
            out_paras.append(ln)
        else:
            if buf:
                prev = buf[-1]
                # Mantieni a capo se la riga precedente termina chiaramente con punto/due punti
                # e la nuova inizia con maiuscola su frase nuova lunga, altrimenti unisci
                if len(prev) > 60 and prev.endswith(":") and ln[0].isupper():
                    flush()
                    buf.append(ln)
                else:
                    buf.append(ln)
            else:
                buf.append(ln)
    flush()

    text = "\n\n".join(p for p in out_paras if p)
    text = re.sub(r"[ \t]{2,}", " ", text)
    text = re.sub(r"\n{3,}", "\n\n", text).strip()

    if len(text) > MAX_SECTION_CHARS:
        cut = text.rfind("\n", 0, MAX_SECTION_CHARS)
        if cut < MAX_SECTION_CHARS - 2000:
            cut = text.rfind(". ", 0, MAX_SECTION_CHARS)
        if cut < 1000:
            cut = MAX_SECTION_CHARS
        text = (
            text[:cut].rstrip()
            + "\n\n[Sezione sintetizzata per leggibilità mobile — testo integrale disponibile nel PDF ufficiale AIFA nella sezione 9.0]"
        )
    return text


def parse_qrd_sections(clean_text: str) -> Dict[str, str]:
    """Estrae le sezioni QRD 4.1, 4.2, 4.3, 4.4, 4.5, 4.6, 4.8, 5.1 dal primo documento RCP nel PDF."""
    if not clean_text or len(clean_text) < 400:
        return {}
    clean_text = _strip_boilerplate_text(clean_text)

    raw_matches: List[Tuple[int, int, str]] = []
    for code, pat in QRD_COMPILED:
        for m in pat.finditer(clean_text):
            raw_matches.append((m.start(), m.end(), code))

    if not raw_matches:
        return {}

    raw_matches.sort(key=lambda x: (x[0], -x[1]))

    # Rimuovi eventuali match sovrapposti
    dedup_matches: List[Tuple[int, int, str]] = []
    for st, en, code in raw_matches:
        if dedup_matches and st < dedup_matches[-1][1]:
            continue
        dedup_matches.append((st, en, code))

    # Trova l'inizio del PRIMO RCP completo (prima occorrenza di 4.1 o primo 4.x)
    start_idx = 0
    for i, (_, _, code) in enumerate(dedup_matches):
        if code == "4.1":
            start_idx = i
            break

    # Walk in ordine monotonico: ferma al secondo documento RCP (es. ripetizione di 4.1 o salto indietro)
    ordered: List[Tuple[int, int, str]] = []
    seen_codes: Set[str] = set()
    max_rank = -1
    doc_end_pos: Optional[int] = None

    for st, en, code in dedup_matches[start_idx:]:
        rank = SECTION_ORDER_INDEX[code]
        if code in seen_codes or rank < max_rank:
            # Inizia un secondo RCP concatenato nel PDF (es. altro dosaggio)
            doc_end_pos = st
            break
        ordered.append((st, en, code))
        seen_codes.add(code)
        max_rank = rank
        if code in ("6", "6.0", "6.1"):
            break

    if not ordered:
        return {}

    # Taglia ogni sezione tra la fine dell'intestazione e l'inizio della sezione successiva
    sections: Dict[str, str] = {}
    for idx, (st, en, code) in enumerate(ordered):
        if code not in TARGET_CODES:
            continue
        if idx + 1 < len(ordered):
            next_st = ordered[idx + 1][0]
        else:
            # Cerca marcatore 5.2 / 6. / Allegato / nuovo 1. DENOMINAZIONE dopo en
            tail = clean_text[en : doc_end_pos] if doc_end_pos else clean_text[en:]
            m_stop = ANNEX_STOP_RE.search(tail)
            if m_stop:
                next_st = en + m_stop.start()
            elif doc_end_pos is not None:
                next_st = doc_end_pos
            else:
                next_st = min(len(clean_text), en + MAX_SECTION_CHARS + 4000)

        body = reflow_section_body(clean_text[en:next_st])
        if body and len(body) >= 6:
            sections[code] = body

    # Rimuovi intestazione intermedia "5. PROPRIETA' FARMACOLOGICHE" in coda alla sezione 4.9
    if "4.9" in sections:
        sections["4.9"] = re.sub(
            r"(?im)\n*\s*5[\.\)]?[ \t]*(?:[-–—][ \t]*)?PROPRIET[ÀÁA'’]\s+FARMACOLOGICH[EI]\s*$",
            "",
            sections["4.9"],
        ).strip()

    return sections


# =============================================================================
# CLASSIFICATORE DETERMINISTICO DEI 5 BADGE CLINICI (SOLO DA TESTI REALI RCP)
# =============================================================================
# Priorità rigorosa di sicurezza: CONTRAINDICATED > CAUTION > SAFE > UNKNOWN
# MAI restituire SAFE come fallback se manca evidenza chiara!

def _split_sentences(text: str) -> List[str]:
    if not text:
        return []
    # Spezza su fine frase o fine paragrafo preservando contesto sufficiente
    chunks = re.split(r"(?<=[.!?;])\s+|\n{2,}", text)
    return [c.strip() for c in chunks if c.strip()]


def _extract_topic_text(text: str, topic_re: re.Pattern) -> str:
    sents = _split_sentences(text)
    matched: List[str] = []
    for i, s in enumerate(sents):
        if topic_re.search(s):
            matched.append(s)
            # Includi anche la frase immediatamente successiva se la prima è un breve sottotitolo
            if len(s) < 90 and i + 1 < len(sents):
                matched.append(sents[i + 1])
    return "\n".join(matched)


def _extract_46_subsection(sec46: str, target: str) -> str:
    """Estrae il sottoparagrafo Gravidanza o Allattamento dalla sezione 4.6 (includendo eventuale preambolo pertinente)."""
    if not sec46:
        return ""
    m_grav = re.search(r"(?im)(?:^|\n)\s*Gravidanza\b", sec46)
    m_all = re.search(r"(?im)(?:^|\n)\s*Allattamento\b", sec46)
    m_fert = re.search(r"(?im)(?:^|\n)\s*Fertilit[àáa]\b", sec46)

    preamble = sec46[: min(m.start() for m in (m_grav, m_all, m_fert) if m)].strip() if any((m_grav, m_all, m_fert)) else ""

    if target == "pregnancy":
        pre = preamble if (preamble and re.search(r"(?i)gravidanz|gestaz|feto|embrio", preamble)) else ""
        if m_grav:
            starts = [m.start() for m in (m_all, m_fert) if m and m.start() > m_grav.start()]
            end = min(starts) if starts else len(sec46)
            body = sec46[m_grav.start():end].strip()
            return (pre + "\n" + body).strip() if pre else body
        return _extract_topic_text(
            sec46,
            re.compile(r"(?i)\b(gravidanz\w*|gestaz\w*|trimestr\w*|feto|fetal\w*|embrio\w*|teratogen\w*|donne in et[àa] fertile)\b"),
        )
    else:
        pre = preamble if (preamble and re.search(r"(?i)allattament|latte materno|lattant", preamble)) else ""
        if m_all:
            end = m_fert.start() if (m_fert and m_fert.start() > m_all.start()) else len(sec46)
            body = sec46[m_all.start():end].strip()
            return (pre + "\n" + body).strip() if pre else body
        return _extract_topic_text(
            sec46,
            re.compile(r"(?i)\b(allattament\w*|latte materno|lattant\w*|neonati allattati|seno)\b"),
        )


NEGATED_CONTRA_RE = re.compile(
    r"(?i)\bnon\s+(?:[èe]\s+)?controindicat[oaie]\b"
)

CONTRA_PHRASES_RE = re.compile(
    r"(?i)(?<!non\s)(?<!non\sè\s)(?<!non\se'\s)\b("
    r"controindicat[oaie]|"
    r"non\s+deve\s+essere\s+(?:usat|utilizzat|somministrat|assunt|prescritt|impiegat)[oaie]|"
    r"non\s+devono\s+essere\s+(?:usat|utilizzat|somministrat|assunt|prescritt|impiegat)[oaie]|"
    r"non\s+deve\s+assumere|non\s+devono\s+assumere|"
    r"[èe]\s+vietat[oa]|"
    r"l['’]uso\s+[èe]\s+controindicato"
    r")\b"
)


def _has_real_contra_in_43(sec43: str, topic_re: re.Pattern) -> bool:
    if not sec43:
        return False
    for sent in _split_sentences(sec43):
        if topic_re.search(sent) and not NEGATED_CONTRA_RE.search(sent):
            # Evita falsi positivi di "vedere paragrafo 4.6" se dice solo di consultare senza controindicare
            if re.search(r"(?i)^\s*(?:vedere|vedi)\s+paragrafo", sent):
                continue
            return True
    return False


def classify_clinical_flags(sections: Dict[str, str]) -> Dict[str, str]:
    sec41 = sections.get("4.1", "")
    sec42 = sections.get("4.2", "")
    sec43 = sections.get("4.3", "")
    sec44 = sections.get("4.4", "")
    sec46 = sections.get("4.6", "")

    if not any((sec42, sec43, sec44, sec46)):
        return {
            "hepaticFlag": "UNKNOWN",
            "renalFlag": "UNKNOWN",
            "pregnancyFlag": "UNKNOWN",
            "lactationFlag": "UNKNOWN",
            "pediatricFlag": "UNKNOWN",
        }

    # --- 1. GRAVIDANZA ---
    preg_topic = re.compile(r"(?i)\b(gravidanz\w*|gestaz\w*|trimestre\s+di\s+gravidanza|donne\s+in\s+gravidanza)\b")
    preg_46 = _extract_46_subsection(sec46, "pregnancy")
    preg_caution_re = re.compile(
        r"(?i)\b("
        r"non\s+[èe]\s+raccomandat[oaie]|sconsigliat[oaie]|"
        r"preferibile\s+evitare|a\s+scopo\s+precauzionale|"
        r"solo\s+se\s+(?:strettamente\s+)?necessari|solo\s+in\s+caso\s+di\s+(?:effettiva|chiara|stretta)\s+necessit|"
        r"beneficio.*supera.*rischio|rapporto\s+(?:rischio|beneficio)|"
        r"usare\s+con\s+cautela|con\s+(?:estrema\s+|particolare\s+)?cautela|precauzione|"
        r"dati\s+(?:clinici\s+)?(?:limitati|insufficienti|scarsi)|"
        r"non\s+(?:vi\s+sono|esistono|sono\s+disponibili)\s+dati|nessun\s+dato|mancano\s+dati|"
        r"tossicit[àa]\s+(?:riproduttiva|embrio|fetale)|teratogen|"
        r"evitare\s+(?:l['’]uso|se\s+possibile|durante\s+la\s+gravidanza)|"
        r"rischio\s+potenziale|monitorare|sotto\s+stretto\s+controllo"
        r")\b"
    )
    preg_safe_re = re.compile(
        r"(?i)\b("
        r"pu[òo]\s+essere\s+(?:usat|utilizzat|somministrat|assunt|impiegat)[oa]\s+(?:durante\s+la\s+|in\s+)gravidanza|"
        r"compatibile\s+con\s+la\s+gravidanza|"
        r"non\s+(?:sono\s+previsti|si\s+prevedono|sono\s+attesi)\s+effetti\s+(?:durante\s+la\s+|in\s+)gravidanza|"
        r"non\s+vi\s+sono\s+restrizioni.*gravidanza|"
        r"un['’]ampia\s+quantit[àa]\s+di\s+dati.*non\s+indica\s+(?:alcuna\s+)?malform"
        r")\b"
    )

    if _has_real_contra_in_43(sec43, preg_topic) or (
        preg_46 and (
            CONTRA_PHRASES_RE.search(preg_46)
            or re.search(r"(?i)\bdeve\s+essere\s+(?:evitat[oa]|interrott[oa]|sospes[oa])\b", preg_46)
        )
    ):
        pregnancy_flag = "CONTRAINDICATED"
    elif preg_46 and preg_caution_re.search(preg_46):
        pregnancy_flag = "CAUTION"
    elif preg_46 and preg_safe_re.search(preg_46):
        pregnancy_flag = "SAFE"
    else:
        pregnancy_flag = "UNKNOWN"

    # --- 2. ALLATTAMENTO ---
    lact_topic = re.compile(r"(?i)\b(allattament\w*|latte\s+materno|madri\s+che\s+allattano|donne\s+che\s+allattano)\b")
    lact_46 = _extract_46_subsection(sec46, "lactation")
    # Esclude "decidere/valutare/stabilire se interrompere l'allattamento" (che è CAUTELA QRD standard, NON controindicazione!)
    lact_contra_extra = re.compile(
        r"(?i)\b("
        r"(?:deve\s+essere\s+|dovrebbe\s+essere\s+)interrott[oa]\s+l['’]allattamento|"
        r"(?<!se\s)interrompere\s+l['’]allattamento|(?<!se\s)sospendere\s+l['’]allattamento|"
        r"non\s+devono\s+allattare|evitare\s+l['’]allattamento"
        r")\b"
    )
    lact_caution_re = re.compile(
        r"(?i)\b("
        r"non\s+[èe]\s+raccomandat[oaie]|sconsigliat[oaie]|"
        r"non\s+[èe]\s+noto\s+se|non\s+si\s+sa\s+se|"
        r"non\s+(?:esistono|vi\s+sono|sono\s+disponibili)\s+(?:informazioni|dati)\s+sufficienti|"
        r"(?:decidere|decisione|valutare|stabilire)\s+se\s+interrompere|"
        r"rischio\s+per\s+i\s+(?:neonati|lattanti)\s+non\s+pu[òo]\s+essere\s+escluso|"
        r"non\s+pu[òo]\s+essere\s+escluso\s+un\s+rischio|"
        r"cautela|precauzione|attenzione|beneficio.*supera|monitorare|"
        r"aggiustamento\s+della\s+dose|escreto\s+nel\s+latte|escret[oa]\s+nel\s+latte|"
        r"preferibile\s+evitare|evitare\s+l['’]uso"
        r")\b"
    )
    lact_safe_re = re.compile(
        r"(?i)\b("
        r"pu[òo]\s+essere\s+(?:usat|utilizzat|somministrat|assunt|impiegat)[oa]\s+(?:durante\s+l['’]|nell['’])allattamento|"
        r"compatibile\s+con\s+l['’]allattamento|"
        r"non\s+(?:sono\s+previsti|si\s+prevedono|sono\s+attesi)\s+effetti\s+sui\s+(?:neonati|lattanti)|"
        r"non\s+[èe]\s+escret[oa]\s+nel\s+latte|non\s+passa\s+nel\s+latte\s+materno"
        r")\b"
    )

    lact_46_no_decide = re.sub(
        r"(?i)(?:decidere|decisione|valutare|stabilire)\s+(?:se\s+)?(?:continuare(?:\s*[/o]\s*)?|interrompere(?:\s*[/o]\s*)?|sospendere(?:\s*[/o]\s*)?)+l['’]allattamento",
        "valutare il rapporto beneficio rischio",
        lact_46,
    )
    if _has_real_contra_in_43(sec43, lact_topic) or (
        lact_46 and (CONTRA_PHRASES_RE.search(lact_46_no_decide) or lact_contra_extra.search(lact_46_no_decide))
    ):
        lactation_flag = "CONTRAINDICATED"
    elif lact_46 and lact_caution_re.search(lact_46):
        lactation_flag = "CAUTION"
    elif lact_46 and lact_safe_re.search(lact_46):
        lactation_flag = "SAFE"
    else:
        lactation_flag = "UNKNOWN"

    # Helper: rimuove le frasi esplicite di "nessun aggiustamento necessario" prima di valutare i segnali di cautela,
    # così "non è necessario alcun aggiustamento della dose" NON fa scattare falsamente "aggiustamento della dose" -> CAUTION!
    NO_ADJ_RE = re.compile(
        r"(?i)("
        r"non\s+[èe]\s+necessari[oa]\s+(?:un\s+|alcun[oa]?\s+)?(?:aggiustamento|adeguamento|modifica|riduzione)\s+(?:della\s+dose|del\s+dosaggio|posologic\w*)|"
        r"nessun\s+(?:aggiustamento|adeguamento|modifica)\s+(?:della\s+dose|posologic\w*)\s+[èe]\s+necessari[oa]|"
        r"non\s+richiede\s+(?:un\s+|alcun[oa]?\s+)?(?:aggiustamento|modifica)\s+(?:della\s+dose|posologic\w*)|"
        r"non\s+[èe]\s+richiest[oa]\s+(?:alcuna\s+|una\s+)?(?:modifica|riduzione|aggiustamento)\s+(?:della\s+dose|posologic\w*)|"
        r"senza\s+(?:alcun\s+)?aggiustamento\s+(?:della\s+dose|posologic\w*)|"
        r"(?:usat[oa]|somministrat[oa])\s+a\s+dosaggi?\s+normal[ei]|si\s+raccomanda\s+il\s+normale\s+dosaggio"
        r")"
    )

    # --- 3. FEGATO ---
    hep_topic = re.compile(
        r"(?i)\b(epatic[oaie]|fegato|cirrosi|child[\s\-]?pugh|epatotossic\w*|epatopat\w*|transaminasi|colestasi|insufficienza\s+epatica|compromissione\s+epatica)\b"
    )
    hep_42_44 = _extract_topic_text(sec42 + "\n\n" + sec44, hep_topic)
    hep_42_44_for_caution = NO_ADJ_RE.sub(" ", hep_42_44)
    hep_contra_in_text = re.compile(
        r"(?i)("
        r"(?:insufficienza|compromissione|disfunzione|malattia|patologia)\s+epatic\w*[^.\n]{0,90}(?<!non\s)(?:controindicat|non\s+deve\s+essere\s+(?:usat|somministrat|impiegat))|"
        r"(?<!non\s)(?:controindicat\w*|non\s+deve\s+essere\s+(?:usat|somministrat|impiegat)\w*)[^.\n]{0,90}(?:insufficienza|compromissione|disfunzione|malattia|patologia)\s+epatic|"
        r"child[\s\-]?pugh\s*(?:di\s+classe\s+)?c[^.\n]{0,70}(?:controindicat|non\s+deve)"
        r")"
    )
    hep_caution_re = re.compile(
        r"(?i)\b("
        r"cautela|riduzione\s+della\s+dose|ridurre\s+la\s+dose|dimezzare|"
        r"aggiustamento\s+(?:della\s+dose|posologic)|adeguamento\s+posologic|"
        r"modifica\s+(?:della\s+dose|posologic)|dose\s+(?:iniziale\s+pi[ùu]\s+bassa|massima|ridotta)|"
        r"non\s+si\s+deve\s+superare|non\s+superare|"
        r"non\s+[èe]\s+raccomandat[oaie]|sconsigliat[oaie]|"
        r"monitora(?:re|ggio)\s+(?:la\s+funzion\w*\s+epatic|gli\s+enzimi\s+epatici|le\s+transaminasi)|"
        r"controllo\s+della\s+funzion\w*\s+epatic|sospendere\s+il\s+trattamento|"
        r"aumento\s+degli\s+enzimi\s+epatici|epatotossic|danno\s+epatico|lesione\s+epatica|"
        r"potenziare\s+la\s+risposta|richiesta\s+di\s+\w+\s+(?:diminuisc|pu[òo]\s+diminuire)|"
        r"non\s+(?:sono\s+stati\s+condotti\s+studi|vi\s+sono\s+dati|esistono\s+dati|sono\s+state\s+stabilite)|dati\s+limitati|"
        r"child[\s\-]?pugh|(?:grave|severa)\s+compromissione\s+epatic|compromissione\s+epatica\s+(?:grave|severa|da\s+moderata\s+a\s+severa)"
        r")\b"
    )

    if _has_real_contra_in_43(sec43, hep_topic) or (hep_42_44 and hep_contra_in_text.search(hep_42_44)):
        hepatic_flag = "CONTRAINDICATED"
    elif hep_42_44_for_caution and hep_caution_re.search(hep_42_44_for_caution):
        hepatic_flag = "CAUTION"
    elif hep_42_44 and NO_ADJ_RE.search(hep_42_44):
        hepatic_flag = "SAFE"
    else:
        hepatic_flag = "UNKNOWN"

    # --- 4. RENE ---
    ren_topic = re.compile(
        r"(?i)\b(renal[ei]|rene|reni|creatinin\w*|clearance\s+della\s+creatinina|eGFR|VFG|CrCl|CLcr|dialisi|emodialisi|nefrotossic\w*|insufficienza\s+renale|compromissione\s+renale|danno\s+renale)\b"
    )
    ren_42_44 = _extract_topic_text(sec42 + "\n\n" + sec44, ren_topic)
    ren_42_44_for_caution = NO_ADJ_RE.sub(" ", ren_42_44)
    ren_contra_in_text = re.compile(
        r"(?i)("
        r"(?:insufficienza|compromissione|disfunzione)\s+renal\w*[^.\n]{0,90}(?<!non\s)(?:controindicat|non\s+deve\s+essere\s+(?:usat|somministrat|impiegat))|"
        r"(?<!non\s)(?:controindicat\w*|non\s+deve\s+essere\s+(?:usat|somministrat|impiegat)\w*)[^.\n]{0,90}(?:insufficienza|compromissione|disfunzione)\s+renal|"
        r"(?:dialisi|emodialisi)[^.\n]{0,70}(?<!non\s)controindicat"
        r")"
    )
    ren_caution_re = re.compile(
        r"(?i)\b("
        r"cautela|riduzione\s+della\s+dose|ridurre\s+la\s+dose|dimezzare|"
        r"aggiustamento\s+(?:della\s+dose|posologic)|adeguamento\s+posologic|adattare\s+il\s+dosaggio|"
        r"modifica\s+(?:della\s+dose|posologic)|dose\s+(?:iniziale\s+pi[ùu]\s+bassa|massima|ridotta)|"
        r"non\s+si\s+deve\s+superare|prolungare\s+l['’]intervallo|intervallo\s+tra\s+le\s+dosi|"
        r"non\s+[èe]\s+raccomandat[oaie]|sconsigliat[oaie]|"
        r"monitora(?:re|ggio)\s+(?:la\s+funzion\w*\s+renal|la\s+creatinin|gli\s+elettroliti|il\s+potassio|del\s+loro\s+INR)|"
        r"controllo\s+della\s+funzion\w*\s+renal|valutare\s+la\s+funzione\s+renale|nefrotossic|"
        r"richiesta\s+di\s+\w+\s+(?:diminuisc|pu[òo]\s+diminuire)|"
        r"(?:clearance|clcr|crcl|egfr|vfg)[^.\n]{0,25}<\s*\d+|"
        r"dialisi|emodialisi|(?:grave|severa)\s+compromissione\s+(?:renale|dei\s+reni)|compromissione\s+renale\s+(?:grave|severa)|"
        r"non\s+(?:sono\s+stati\s+condotti\s+studi|vi\s+sono\s+dati|esistono\s+dati)|dati\s+limitati"
        r")\b"
    )

    if _has_real_contra_in_43(sec43, ren_topic) or (ren_42_44 and ren_contra_in_text.search(ren_42_44)):
        renal_flag = "CONTRAINDICATED"
    elif ren_42_44_for_caution and ren_caution_re.search(ren_42_44_for_caution):
        renal_flag = "CAUTION"
    elif ren_42_44 and NO_ADJ_RE.search(ren_42_44):
        renal_flag = "SAFE"
    else:
        renal_flag = "UNKNOWN"

    # --- 5. PEDIATRIA ---
    ped_topic = re.compile(
        r"(?i)\b(popolazione\s+pediatric\w*|pediatric[oaie]|bambin[oi]|adolescent[ei]|neonat[oi]|lattant[ei]|et[àa]\s+inferiore\s+a\s+\d+\s+anni)\b"
    )
    ped_42_44 = _extract_topic_text(sec42 + "\n\n" + sec44, ped_topic)
    ped_41 = _extract_topic_text(sec41, ped_topic)
    ped_contra_in_text = re.compile(
        r"(?i)("
        r"(?:bambin[oi]|adolescent[ei]|popolazione\s+pediatric\w*|neonat[oi]|et[àa]\s+inferiore\s+a\s+\d+\s+anni)[^.\n]{0,90}(?<!non\s)(?:controindicat|non\s+deve\s+essere\s+(?:usat|somministrat|impiegat))|"
        r"(?<!non\s)(?:controindicat\w*|non\s+deve\s+essere\s+(?:usat|somministrat|impiegat)\w*)[^.\n]{0,90}(?:bambin[oi]|adolescent[ei]|popolazione\s+pediatric\w*|neonat[oi])"
        r")"
    )
    ped_caution_re = re.compile(
        r"(?i)\b("
        r"sicurezza\s+e\s+l['’]efficacia[^.\n]{0,140}non\s+sono\s+(?:ancora\s+)?state\s+stabilite|"
        r"non\s+sono\s+(?:ancora\s+)?state\s+stabilite\s+la\s+sicurezza\s+e\s+l['’]efficacia|"
        r"non\s+[èe]\s+raccomandat[oaie]|sconsigliat[oaie]|uso\s+non\s+raccomandato|"
        r"non\s+[èe]\s+indicat[oa]\s+(?:nei\s+bambini|nella\s+popolazione\s+pediatrica|al\s+di\s+sotto)|"
        r"non\s+esiste\s+(?:alcuna\s+indicazione|un\s+uso\s+pertinente)|nessun\s+uso\s+rilevante|"
        r"non\s+(?:vi\s+sono|ci\s+sono|esistono|sono\s+disponibili)\s+dati|dati\s+(?:disponibili\s+)?(?:sono\s+)?(?:limitati|insufficienti)|"
        r"cautela|solo\s+sotto\s+(?:stretto\s+)?controllo|"
        r"et[àa]\s+inferiore\s+a\s+\d+\s+anni[^.\n]{0,60}(?:non\s+raccomandat|non\s+stabilit|non\s+indicat|evitare)"
        r")\b"
    )
    ped_safe_re = re.compile(
        r"(?i)\b("
        r"(?:indicat[oa]|approvat[oa])\s+(?:negli\s+adulti\s*,?\s*(?:negli\s+adolescenti\s*)?e\s+)?nei\s+bambin|"
        r"(?:posologia|dose|dosaggio)[^.\n]{0,60}(?:bambin[oi]|pediatric|mg/kg)|"
        r"bambin[oi]\s+(?:e\s+adolescenti\s+)?(?:a\s+partire\s+da|di\s+et[àa]\s+(?:superiore|pari\s+o\s+superiore)|dai?\s+\d+)|"
        r"mg/kg(?:/die|\s+al\s+giorno|\s+di\s+peso)"
        r")\b"
    )

    if _has_real_contra_in_43(sec43, ped_topic) or (ped_42_44 and ped_contra_in_text.search(ped_42_44)):
        pediatric_flag = "CONTRAINDICATED"
    elif ped_42_44 and ped_caution_re.search(ped_42_44):
        pediatric_flag = "CAUTION"
    elif (ped_42_44 and ped_safe_re.search(ped_42_44)) or (ped_41 and ped_safe_re.search(ped_41)):
        pediatric_flag = "SAFE"
    else:
        pediatric_flag = "UNKNOWN"

    return {
        "hepaticFlag": hepatic_flag,
        "renalFlag": renal_flag,
        "pregnancyFlag": pregnancy_flag,
        "lactationFlag": lactation_flag,
        "pediatricFlag": pediatric_flag,
    }


# =============================================================================
# DOWNLOADER PARALLELO RESUMABLE CON RETRY/BACKOFF E FALLBACK A CASCATA
# =============================================================================

_thread_local = threading.local()


def get_session() -> requests.Session:
    s = getattr(_thread_local, "session", None)
    if s is None:
        s = requests.Session()
        s.headers.update(HEADERS)
        adapter = requests.adapters.HTTPAdapter(pool_connections=10, pool_maxsize=10)
        s.mount("https://", adapter)
        s.mount("http://", adapter)
        _thread_local.session = s
    return s


def fetch_and_extract_aic6(
    aic6: str,
    urls: List[str],
    texts_dir: Path,
    failed_cache: Dict[str, str],
    failed_lock: threading.Lock,
    retry_failed: bool = False,
    pacing_s: float = 0.06,
) -> Tuple[Optional[Dict[str, str]], str]:
    """
    Scarica (o legge da cache locale) il PDF RCP ufficiale AIFA per un singolo AIC-6.
    Restituisce (sections_dict | None, status_reason).
    """
    txt_file = texts_dir / f"{aic6}.txt.gz"

    # 1. Cache hit locale (zero chiamate HTTP!)
    if txt_file.exists():
        try:
            with gzip.open(txt_file, "rt", encoding="utf-8") as gz:
                clean_text = gz.read()
            secs = parse_qrd_sections(clean_text)
            if secs:
                return secs, "cache_ok"
            return None, "cache_no_qrd"
        except Exception:
            pass

    if not retry_failed:
        with failed_lock:
            prev_fail = failed_cache.get(aic6)
        if prev_fail:
            return None, f"cached_fail:{prev_fail}"

    if not urls:
        with failed_lock:
            failed_cache[aic6] = "no_url"
        return None, "no_url"

    sess = get_session()
    last_reason = "unknown"

    for url in urls:
        for attempt in range(3):
            try:
                if pacing_s > 0:
                    time.sleep(pacing_s)
                resp = sess.get(url, timeout=25)
                if resp.status_code == 200:
                    data = resp.content
                    if len(data) < 500 or data[:4] != b"%PDF":
                        last_reason = "not_pdf"
                        break
                    try:
                        clean_text = extract_clean_text_from_pdf(data)
                    except Exception as e:
                        last_reason = f"pdf_err:{type(e).__name__}"
                        break
                    if len(clean_text) < 400:
                        last_reason = "scanned_or_empty"
                        break
                    # Salva sempre il testo estratto in cache gzip!
                    tmp = txt_file.with_suffix(".gz.tmp")
                    with gzip.open(tmp, "wt", encoding="utf-8", compresslevel=6) as gz:
                        gz.write(clean_text)
                    tmp.replace(txt_file)
                    secs = parse_qrd_sections(clean_text)
                    if secs:
                        return secs, "downloaded_ok"
                    last_reason = "no_qrd_sections"
                    break
                elif resp.status_code in (429, 500, 502, 503, 504):
                    last_reason = f"http_{resp.status_code}"
                    time.sleep(min(8.0, 1.0 * (2 ** attempt)))
                    continue
                else:
                    last_reason = f"http_{resp.status_code}"
                    break
            except requests.RequestException as e:
                last_reason = f"net_{type(e).__name__}"
                time.sleep(min(6.0, 0.8 * (2 ** attempt)))

    with failed_lock:
        failed_cache[aic6] = last_reason
    return None, last_reason


def is_full_enough(secs: Optional[Dict[str, str]]) -> bool:
    if not secs:
        return False
    return ("4.1" in secs and len(secs) >= 5) or len(secs) >= 6


def is_acceptable_partial(secs: Optional[Dict[str, str]]) -> bool:
    if not secs:
        return False
    total_chars = sum(len(v) for v in secs.values())
    return len(secs) >= 2 and total_chars >= 250


def process_group(
    group_key: str,
    candidates: List[dict],
    texts_dir: Path,
    failed_cache: Dict[str, str],
    failed_lock: threading.Lock,
    retry_failed: bool,
    max_candidates: int = 8,
) -> Tuple[str, Optional[str], Optional[Dict[str, str]], str]:
    """
    Fallback a cascata: prova l'originatore (candidato #1), poi il 2°, 3°... (generici)
    finché non ottiene un RCP completo e valido.
    """
    best_aic6: Optional[str] = None
    best_secs: Optional[Dict[str, str]] = None
    best_reason = "no_candidates"

    for cand in candidates[:max_candidates]:
        aic6 = cand["aic6"]
        urls = cand["urls"]
        secs, reason = fetch_and_extract_aic6(
            aic6, urls, texts_dir, failed_cache, failed_lock, retry_failed=retry_failed
        )
        if is_full_enough(secs):
            return group_key, aic6, secs, reason
        if is_acceptable_partial(secs):
            if best_secs is None or len(secs) > len(best_secs):
                best_aic6 = aic6
                best_secs = secs
                best_reason = f"partial_{len(secs)}:{reason}"
        else:
            if best_secs is None:
                best_reason = reason

    return group_key, best_aic6, best_secs, best_reason


# =============================================================================
# CARICAMENTO METADATI AIFA & RAGGRUPPAMENTO PER ATC-7
# =============================================================================

def load_aifa_csv_metadata(csv_path: Path, valid_aic6s: Set[str]) -> Dict[str, dict]:
    meta: Dict[str, dict] = {}
    with open(csv_path, "r", encoding="utf-8-sig", errors="replace") as f:
        reader = csv.DictReader(f, delimiter=";")
        for row in reader:
            aic6 = (row.get("COD_FARMACO") or "").strip().zfill(6)
            if aic6 not in valid_aic6s:
                continue
            link_rcp = (row.get("LINK_RCP") or "").strip()
            forma = (row.get("FORMA") or "").strip()
            proc = (row.get("TIPO_PROCEDURA") or "").strip()
            entry = meta.get(aic6)
            if entry is None:
                entry = {"urls": [], "forma": forma, "proc": proc}
                meta[aic6] = entry
            if link_rcp and link_rcp not in entry["urls"]:
                entry["urls"].append(link_rcp)
            if forma and not entry["forma"]:
                entry["forma"] = forma
            if proc and not entry["proc"]:
                entry["proc"] = proc
    return meta


def build_drug_groups(
    db_drugs: List[dict],
    aifa_meta: Dict[str, dict],
) -> Tuple[Dict[str, List[dict]], Dict[int, str], Dict[str, str]]:
    """
    Raggruppa tutti i farmaci per ATC-7 (ignorando i sali!).
    Se un ATC-7 ha più macro-vie distinte (es. sistemica vs topica), crea sottogruppi
    `ATC7__ROUTE` ma registra anche `group_to_pure_atc7` per fallback cross-route automatico.
    """
    # Calcola quali ATC-7 hanno > 1 macro-via
    atc7_routes: Dict[str, Set[str]] = defaultdict(set)
    for d in db_drugs:
        atc = d["atcCode"].strip().upper()
        if len(atc) == 7:
            route = macro_route(aifa_meta.get(d["aic6"], {}).get("forma", ""))
            atc7_routes[atc].add(route)

    multi_route_atcs = {atc for atc, routes in atc7_routes.items() if len(routes) > 1}

    groups: Dict[str, List[dict]] = defaultdict(list)
    drug_to_group: Dict[int, str] = {}
    group_to_pure_atc7: Dict[str, str] = {}

    for d in db_drugs:
        aic6 = d["aic6"]
        atc = d["atcCode"].strip().upper()
        meta = aifa_meta.get(aic6, {"urls": [], "forma": "", "proc": ""})
        route = macro_route(meta["forma"])

        if len(atc) == 7:
            if atc in multi_route_atcs:
                gkey = f"{atc}__{route}"
                group_to_pure_atc7[gkey] = atc
            else:
                gkey = atc
                group_to_pure_atc7[gkey] = atc
        else:
            ing_key = strip_italian_salts(d["activeIngredients"]) or norm_key(d["brandName"]) or aic6
            gkey = f"{atc or 'NOATC'}__{ing_key[:48]}"

        cand = {
            "id": d["id"],
            "aic6": aic6,
            "brandName": d["brandName"],
            "activeIngredients": d["activeIngredients"],
            "atcCode": atc,
            "isGeneric": d["isGeneric"],
            "urls": list(meta["urls"]),
            "proc": meta["proc"],
            "route": route,
        }
        groups[gkey].append(cand)
        drug_to_group[d["id"]] = gkey

    # Ordina i candidati dentro ogni gruppo: Originatore storico (AIC6 cronologicamente più basso) prima, poi generici
    def cand_sort_key(c: dict) -> tuple:
        has_url = 0 if c["urls"] else 1
        is_gen = 0 if c["isGeneric"] == 0 else 1
        return (has_url, is_gen, c["aic6"])

    for gkey in groups:
        groups[gkey].sort(key=cand_sort_key)

    return groups, drug_to_group, group_to_pure_atc7


# =============================================================================
# MIGRAZIONE SCHEMA & INIEZIONE ATOMICA IN prontuario_completo.db
# =============================================================================

def inject_rcp_into_database(
    db_path: Path,
    drug_to_assigned_group: Dict[int, str],
    group_sections: Dict[str, Dict[str, str]],
    group_flags: Dict[str, Dict[str, str]],
) -> None:
    print(f"\n[DB] Aggiornamento schema Room + iniezione RCP condivisi in: {db_path}")
    conn = sqlite3.connect(str(db_path))
    try:
        conn.execute("PRAGMA foreign_keys = OFF")
        conn.execute("PRAGMA synchronous = OFF")
        cur = conn.cursor()

        # 1. Verifica/aggiungi colonna `rcpGroupKey` su `drugs` (esatto DDL Room!)
        drug_cols = {r[1] for r in cur.execute("PRAGMA table_info(drugs)").fetchall()}
        if "rcpGroupKey" not in drug_cols:
            cur.execute("ALTER TABLE `drugs` ADD COLUMN `rcpGroupKey` TEXT NOT NULL DEFAULT ''")

        # 2. Crea tabella condivisa `rcp_group_sections` (esatto DDL Room!)
        cur.execute(
            """
            CREATE TABLE IF NOT EXISTS `rcp_group_sections` (
                `id` INTEGER PRIMARY KEY AUTOINCREMENT NOT NULL,
                `groupKey` TEXT NOT NULL,
                `sectionCode` TEXT NOT NULL,
                `sectionTitle` TEXT NOT NULL,
                `contentText` TEXT NOT NULL
            )
            """
        )
        cur.execute(
            "CREATE INDEX IF NOT EXISTS `index_rcp_group_sections_groupKey` ON `rcp_group_sections` (`groupKey`)"
        )

        # 3. Svuota e popola `rcp_group_sections` (UNA SOLA COPIA per gruppo ATC-7!)
        cur.execute("DELETE FROM rcp_group_sections")
        group_rows = []
        for gkey in sorted(group_sections.keys()):
            secs = group_sections[gkey]
            for code, canon_title in TARGET_SECTIONS:
                body = secs.get(code)
                if body:
                    group_rows.append((gkey, code, canon_title, body))
        cur.executemany(
            "INSERT INTO rcp_group_sections (groupKey, sectionCode, sectionTitle, contentText) VALUES (?, ?, ?, ?)",
            group_rows,
        )

        # 4. Propaga `rcpGroupKey` e i 5 flag clinici al 100% dei farmaci coperti
        #    e rimuove eventuali vecchie 4.1-5.1 duplicate per-drug (preservando SEMPRE 1.0 e 9.0!)
        covered_drug_ids = list(drug_to_assigned_group.keys())
        drug_updates = []
        for drug_id, gkey in drug_to_assigned_group.items():
            fl = group_flags[gkey]
            drug_updates.append((
                fl["hepaticFlag"],
                fl["renalFlag"],
                fl["pregnancyFlag"],
                fl["lactationFlag"],
                fl["pediatricFlag"],
                gkey,
                drug_id,
            ))

        cur.executemany(
            """
            UPDATE drugs
            SET hepaticFlag = ?,
                renalFlag = ?,
                pregnancyFlag = ?,
                lactationFlag = ?,
                pediatricFlag = ?,
                rcpGroupKey = ?
            WHERE id = ?
            """,
            drug_updates,
        )

        # Rimuovi vecchie sezioni 4.1-5.1 solo sui farmaci che ora usano l'RCP ufficiale condiviso
        # (sezioni 1.0 e 9.0 di ogni singolo AIC-6 restano 100% intatte!)
        batch_size = 500
        for i in range(0, len(covered_drug_ids), batch_size):
            batch = covered_drug_ids[i : i + batch_size]
            ph = ",".join("?" for _ in batch)
            cur.execute(
                f"DELETE FROM rcp_sections WHERE drugId IN ({ph}) AND sectionCode NOT IN ('1.0', '9.0')",
                batch,
            )

        # 5. Aggiorna room_master_table identity_hash + FTS4 rebuild
        if ROOM_IDENTITY_HASH and ROOM_IDENTITY_HASH != "__PENDING_KSP_HASH__":
            cur.execute(
                "INSERT OR REPLACE INTO room_master_table (id, identity_hash) VALUES (42, ?)",
                (ROOM_IDENTITY_HASH,),
            )

        cur.execute("INSERT INTO drugs_fts(drugs_fts) VALUES('rebuild')")
        cur.execute("INSERT INTO icd10_fts(icd10_fts) VALUES('rebuild')")
        cur.execute(f"PRAGMA user_version = {ROOM_DB_VERSION}")
        conn.commit()

        # 6. VACUUM + ANALYZE + verifiche integrità
        print("[DB] Esecuzione VACUUM e ANALYZE...")
        conn.execute("VACUUM")
        conn.execute("ANALYZE")
        conn.commit()

        ic = cur.execute("PRAGMA integrity_check").fetchone()[0]
        fk = cur.execute("PRAGMA foreign_key_check").fetchall()
        assert ic == "ok", f"Integrity check fallito: {ic}"
        assert len(fk) == 0, f"Foreign key check fallito: {len(fk)} righe"
    finally:
        conn.close()


# =============================================================================
# REPORT FINALE OBBLIGATORIO (DEDUPLICA + TARGET DRUGS + ORIGINATORE VS GENERICO)
# =============================================================================

def print_final_report(db_path: Path) -> None:
    conn = sqlite3.connect(str(db_path))
    cur = conn.cursor()

    total_drugs = cur.execute("SELECT COUNT(*) FROM drugs").fetchone()[0]
    distinct_aic6 = cur.execute("SELECT COUNT(DISTINCT aic6) FROM drugs").fetchone()[0]
    dup_aic6 = cur.execute("SELECT aic6, COUNT(*) FROM drugs GROUP BY aic6 HAVING COUNT(*) > 1").fetchall()

    covered_shared = cur.execute(
        "SELECT COUNT(*) FROM drugs WHERE rcpGroupKey != '' AND EXISTS (SELECT 1 FROM rcp_group_sections g WHERE g.groupKey = drugs.rcpGroupKey AND g.sectionCode = '4.1')"
    ).fetchone()[0]
    covered_any = cur.execute(
        """
        SELECT COUNT(*) FROM drugs d
        WHERE (d.rcpGroupKey != '' AND EXISTS (SELECT 1 FROM rcp_group_sections g WHERE g.groupKey = d.rcpGroupKey AND g.sectionCode IN ('4.1','4.2','4.3','4.4','4.6','4.8','5.1')))
           OR EXISTS (SELECT 1 FROM rcp_sections r WHERE r.drugId = d.id AND r.sectionCode IN ('4.1','4.2','4.3','4.4','4.6','4.8','5.1'))
        """
    ).fetchone()[0]
    shared_groups = cur.execute("SELECT COUNT(DISTINCT groupKey) FROM rcp_group_sections").fetchone()[0]
    shared_secs = cur.execute("SELECT COUNT(*) FROM rcp_group_sections").fetchone()[0]
    indiv_secs = cur.execute("SELECT COUNT(*) FROM rcp_sections").fetchone()[0]
    size_mb = db_path.stat().st_size / (1024 * 1024)

    print("\n" + "=" * 78)
    print("REPORT FINALE COPERTURA RCP AIFA & INTEGRITA' DATABASE")
    print("=" * 78)
    print(f"Deduplica globale AIC-6: {distinct_aic6:,} / {total_drugs:,} univoci (duplicati: {len(dup_aic6)})")
    print(f"Farmaci con RCP clinico 4.1-5.1 popolato: {covered_any:,} / {total_drugs:,} ({covered_any * 100.0 / total_drugs:.2f}%)")
    print(f"  - Con sezione 4.1 condivisa ufficiale AIFA: {covered_shared:,}")
    print(f"  - Gruppi condivisi in rcp_group_sections: {shared_groups:,} ({shared_secs:,} sezioni 4.1-5.1)")
    print(f"  - Sezioni individuali in rcp_sections (1.0 + 9.0): {indiv_secs:,}")
    print(f"Dimensione finale prontuario_completo.db (post-VACUUM): {size_mb:.2f} MB")
    print(f"Identity hash Room: {cur.execute('SELECT identity_hash FROM room_master_table WHERE id=42').fetchone()[0]}")

    print("\n--- Distribuzione dei 5 badge clinici (su 9.600 farmaci) ---")
    for col in ("hepaticFlag", "renalFlag", "pregnancyFlag", "lactationFlag", "pediatricFlag"):
        dist = dict(cur.execute(f"SELECT {col}, COUNT(*) FROM drugs GROUP BY {col}").fetchall())
        print(f"  {col:15s}: {dist}")

    def inspect_drug(prefix: str):
        row = cur.execute(
            """
            SELECT id, aic6, brandName, activeIngredients, atcCode, rcpGroupKey,
                   hepaticFlag, renalFlag, pregnancyFlag, lactationFlag, pediatricFlag
            FROM drugs
            WHERE LOWER(brandName) LIKE ?
            ORDER BY CASE WHEN LOWER(brandName) = LOWER(?) THEN 0 ELSE 1 END, LENGTH(brandName), id
            LIMIT 1
            """,
            (prefix.lower() + "%", prefix),
        ).fetchone()
        if not row:
            print(f"  [NON TROVATO] {prefix}")
            return None
        did, aic6, bname, ing, atc, gkey, f_hep, f_ren, f_preg, f_lact, f_ped = row
        def sec_num_key(c: str):
            p = c.split(".")
            return (int(p[0]) if p[0].isdigit() else 99, int(p[1]) if len(p) > 1 and p[1].isdigit() else 0)
        g_codes = [r[0] for r in cur.execute("SELECT sectionCode FROM rcp_group_sections WHERE groupKey=?", (gkey,)).fetchall()] if gkey else []
        d_codes = [r[0] for r in cur.execute("SELECT sectionCode FROM rcp_sections WHERE drugId=?", (did,)).fetchall()]
        all_codes = sorted(set(g_codes + d_codes), key=sec_num_key)
        flags = (f_hep, f_ren, f_preg, f_lact, f_ped)
        print(
            f"  {bname:28s} | AIC6={aic6} | ATC={atc} | grp={gkey:10s} | "
            f"sezioni({len(all_codes)})={all_codes}"
        )
        return (bname, aic6, atc, gkey, sorted(g_codes, key=sec_num_key), flags)

    print("\n--- Copertura per singola sezione QRD (su 9.600 farmaci) ---")
    for code, title in TARGET_SECTIONS:
        cnt = cur.execute(
            "SELECT COUNT(*) FROM drugs d WHERE d.rcpGroupKey != '' AND EXISTS (SELECT 1 FROM rcp_group_sections g WHERE g.groupKey = d.rcpGroupKey AND g.sectionCode = ?)",
            (code,),
        ).fetchone()[0]
        print(f"  {code:4s} {title:65s}: {cnt:,} / {total_drugs:,} ({cnt * 100.0 / total_drugs:.2f}%)")

    print("\n--- Verifica farmaci richiesti esplicitamente ---")
    for name in ["Abasaglar", "Acido Alendronico", "Alapril", "Amlodipina Abc", "Atimos", "Blopress", "Cefixima", "Denbrayce"]:
        inspect_drug(name)

    print("\n--- Test comparativo obbligatorio: Originatore vs Generico ---")
    pairs = [
        ("Norvasc", "Amlodipina Abc"),
        ("Pantorc", "Pantoprazolo EG"),
        ("Lasix", "Furosemide TEVA"),
    ]
    for orig, gen in pairs:
        print(f"\n  Confronto: {orig}  vs  {gen}")
        r1 = inspect_drug(orig)
        r2 = inspect_drug(gen)
        if r1 and r2:
            same_secs = r1[4] == r2[4] and len(r1[4]) >= 4
            same_flags = r1[5] == r2[5]
            print(f"    -> MATCH 4.1-5.1 IDENTICO: {same_secs} | MATCH 5 BADGE IDENTICI: {same_flags}")

    conn.close()


# =============================================================================
# MAIN
# =============================================================================

def main() -> None:
    parser = argparse.ArgumentParser(description="Scarica RCP ufficiali AIFA e popola prontuario_completo.db")
    parser.add_argument("--db", type=Path, default=Path(__file__).resolve().parent / "prontuario_completo.db")
    parser.add_argument("--csv", type=Path, default=Path(__file__).resolve().parent / "raw_cache" / "aifa_confezioni_fornitura.csv")
    parser.add_argument("--cache-dir", type=Path, default=Path(__file__).resolve().parent / "rcp_cache")
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--retry-failed", action="store_true")
    parser.add_argument("--test-aics", type=str, default="", help="Comma-separated AIC6s for dry-run parser/classifier test")
    parser.add_argument("--parse-only", action="store_true", help="Non effettua download HTTP, usa solo cache locale")
    args = parser.parse_args()

    texts_dir = args.cache_dir / "texts"
    texts_dir.mkdir(parents=True, exist_ok=True)
    status_file = args.cache_dir / "status.json"

    failed_cache: Dict[str, str] = {}
    if status_file.exists():
        try:
            failed_cache = json.loads(status_file.read_text(encoding="utf-8"))
        except Exception:
            failed_cache = {}
    failed_lock = threading.Lock()

    conn = sqlite3.connect(str(args.db))
    rows = conn.execute(
        "SELECT id, aic6, brandName, activeIngredients, atcCode, isGeneric FROM drugs ORDER BY id"
    ).fetchall()
    conn.close()
    db_drugs = [
        {
            "id": r[0], "aic6": r[1], "brandName": r[2],
            "activeIngredients": r[3], "atcCode": r[4], "isGeneric": r[5],
        }
        for r in rows
    ]
    valid_aic6s = {d["aic6"] for d in db_drugs}
    print(f"[Init] Farmaci nel DB: {len(db_drugs):,} | Caricamento metadati AIFA CSV...")
    aifa_meta = load_aifa_csv_metadata(args.csv, valid_aic6s)

    # Modalità test rapido su specifici AIC-6
    if args.test_aics:
        test_list = [a.strip().zfill(6) for a in args.test_aics.split(",") if a.strip()]
        by_aic = {d["aic6"]: d for d in db_drugs}
        for aic6 in test_list:
            d = by_aic.get(aic6)
            if not d:
                print(f"AIC6 {aic6} non trovato nel DB")
                continue
            urls = aifa_meta.get(aic6, {}).get("urls", [])
            secs, reason = fetch_and_extract_aic6(aic6, urls, texts_dir, failed_cache, failed_lock, retry_failed=True)
            flags = classify_clinical_flags(secs or {})
            print(f"\n=== {d['brandName']} ({aic6}, {d['atcCode']}) [{reason}] ===")
            print(f"  Sezioni ({len(secs or {})}): {sorted((secs or {}).keys())} | Tot chars: {sum(len(v) for v in (secs or {}).values()):,}")
            print(f"  Flags: {flags}")
            for k in ("4.1", "4.3", "4.6"):
                if secs and k in secs:
                    print(f"  [{k}]: {secs[k][:200].replace(chr(10), ' ')}...")
        return

    t0 = time.perf_counter()
    groups, drug_to_group, group_to_pure_atc7 = build_drug_groups(db_drugs, aifa_meta)
    print(f"[1/4] Raggruppamento completato: {len(groups):,} gruppi unici (da {len(db_drugs):,} farmaci)")

    # PASSO 1: Download & parsing parallelo per tutti i gruppi con fallback a cascata
    group_sections: Dict[str, Dict[str, str]] = {}
    group_source_aic6: Dict[str, str] = {}
    failed_groups: List[str] = []

    if args.parse_only:
        for gkey, cands in groups.items():
            best_aic, best_secs = None, None
            for c in cands:
                tf = texts_dir / f"{c['aic6']}.txt.gz"
                if tf.exists():
                    with gzip.open(tf, "rt", encoding="utf-8") as gz:
                        secs = parse_qrd_sections(gz.read())
                    if secs and (best_secs is None or len(secs) > len(best_secs)):
                        best_aic, best_secs = c["aic6"], secs
                        if len(secs) == len(TARGET_SECTIONS):
                            break
            if best_secs:
                group_sections[gkey] = best_secs
                group_source_aic6[gkey] = best_aic
            else:
                failed_groups.append(gkey)
    else:
        print(f"[2/4] Scaricamento & parsing RCP ufficiali AIFA ({args.workers} worker paralleli, cache riprendibile)...")
        done_cnt = 0
        ok_cnt = 0
        total_g = len(groups)
        last_save = time.perf_counter()

        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            futs = {
                pool.submit(
                    process_group, gkey, cands, texts_dir, failed_cache, failed_lock, args.retry_failed
                ): gkey
                for gkey, cands in groups.items()
            }
            for fut in as_completed(futs):
                gkey, src_aic, secs, reason = fut.result()
                done_cnt += 1
                if secs:
                    group_sections[gkey] = secs
                    group_source_aic6[gkey] = src_aic or ""
                    ok_cnt += 1
                else:
                    failed_groups.append(gkey)

                if done_cnt % 100 == 0 or done_cnt == total_g:
                    elapsed = time.perf_counter() - t0
                    rate = done_cnt / max(elapsed, 0.1)
                    print(
                        f"  Progresso gruppi: {done_cnt:,}/{total_g:,} | "
                        f"OK: {ok_cnt:,} ({ok_cnt * 100.0 / done_cnt:.1f}%) | "
                        f"{rate:.1f} grp/s | {elapsed:.0f}s",
                        flush=True,
                    )
                if time.perf_counter() - last_save > 25:
                    with failed_lock:
                        status_file.write_text(json.dumps(failed_cache, indent=0), encoding="utf-8")
                    last_save = time.perf_counter()

        with failed_lock:
            status_file.write_text(json.dumps(failed_cache, indent=0), encoding="utf-8")

    # PASSO 2: Fallback cross-route sull'ATC-7 puro per i sottogruppi `ATC7__ROUTE` falliti
    pure_atc7_sections: Dict[str, Dict[str, str]] = {}
    for gkey, secs in group_sections.items():
        pure = group_to_pure_atc7.get(gkey)
        if pure:
            prev = pure_atc7_sections.get(pure)
            if prev is None or len(secs) > len(prev):
                pure_atc7_sections[pure] = secs

    drug_to_assigned_group: Dict[int, str] = {}
    uncovered_drugs: List[dict] = []

    for d in db_drugs:
        did = d["id"]
        gkey = drug_to_group[did]
        if gkey in group_sections:
            drug_to_assigned_group[did] = gkey
        else:
            pure = group_to_pure_atc7.get(gkey)
            if pure and pure in pure_atc7_sections:
                # Crea gruppo ATC-7 puro condiviso
                if pure not in group_sections:
                    group_sections[pure] = pure_atc7_sections[pure]
                drug_to_assigned_group[did] = pure
            else:
                uncovered_drugs.append(d)

    print(
        f"[3/4] Copertura dopo propagazione ATC-7: {len(drug_to_assigned_group):,}/{len(db_drugs):,} "
        f"(scoperti per ripescaggio individuale: {len(uncovered_drugs):,})"
    )

    # PASSO 3: Ripescaggio diretto per singolo AIC-6 sui farmaci eventualmente rimasti scoperti
    if uncovered_drugs and not args.parse_only:
        rescued = 0
        # Prova anche eventuali candidati > max_candidates dello stesso gruppo o fetch diretto
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            futs = {}
            for d in uncovered_drugs:
                aic6 = d["aic6"]
                urls = aifa_meta.get(aic6, {}).get("urls", [])
                futs[
                    pool.submit(
                        fetch_and_extract_aic6,
                        aic6, urls, texts_dir, failed_cache, failed_lock, retry_failed=False
                    )
                ] = d
            for fut in as_completed(futs):
                d = futs[fut]
                secs, _ = fut.result()
                if is_acceptable_partial(secs):
                    gkey = drug_to_group[d["id"]]
                    if gkey not in group_sections or len(secs) > len(group_sections[gkey]):
                        group_sections[gkey] = secs
                    drug_to_assigned_group[d["id"]] = gkey
                    rescued += 1

        # Propaga nuovamente nel caso un ripescaggio abbia sbloccato l'intero gruppo ATC-7!
        for d in uncovered_drugs:
            if d["id"] not in drug_to_assigned_group:
                gkey = drug_to_group[d["id"]]
                if gkey in group_sections:
                    drug_to_assigned_group[d["id"]] = gkey
                    rescued += 1

        with failed_lock:
            status_file.write_text(json.dumps(failed_cache, indent=0), encoding="utf-8")
        print(f"  -> Ripescaggio individuale completato: +{rescued:,} farmaci recuperati!")

    # PASSO 4: Calcolo deterministico dei 5 flag clinici per ogni gruppo coperto
    group_flags: Dict[str, Dict[str, str]] = {}
    for gkey, secs in group_sections.items():
        group_flags[gkey] = classify_clinical_flags(secs)

    # Iniezione atomica nel DB + VACUUM + report
    inject_rcp_into_database(args.db, drug_to_assigned_group, group_sections, group_flags)
    print_final_report(args.db)
    print(f"\nTempo totale fetch_rcp.py: {time.perf_counter() - t0:.1f}s")


if __name__ == "__main__":
    main()
