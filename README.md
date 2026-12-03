# Pharmacy for Meds — Prontuario DB Auto-Updater (GitHub Actions + Delta Releases)

Repository autonomo di aggiornamento mensile incrementale per `prontuario_completo.db`, collegato all'app Android **Pharmacy for Meds** (`https://github.com/MatAsr2297/prontuario-db-updates`).

## Contenuto
- `.github/workflows/monthly_update.yml`: GitHub Action automatica ogni **1° del mese alle 04:00 UTC** (più avvio manuale `workflow_dispatch`).
- `scripts/generate_delta.py`: scarica la release precedente, aggiorna AIFA + DDInter 2.0 + ICD-10 + ICD-9-CM preservando gli ID stabili (`aic6 -> id`), scarica gli RCP ufficiali AIFA **solo per i nuovi ATC-7**, calcola la patch incrementale compressa `delta_<old>_to_<new>.sql.gz`, verifica la patch in una transazione di prova e genera `manifest.json` + `prontuario_completo.db.gz`.
- `scripts/publish_baseline.py`: prepara e pubblica la prima Release iniziale (`v2026.12.03`) a partire dal `prontuario_completo.db` locale già completo.

## Prima configurazione (una tantum)
1. Inizializza e carica il contenuto di questa cartella `github_updater/` su `https://github.com/MatAsr2297/prontuario-db-updates`:
   ```bash
   cd github_updater
   git init -b main
   git add .
   git commit -m "Setup monthly incremental prontuario DB updater"
   git remote add origin https://github.com/MatAsr2297/prontuario-db-updates.git
   git push -u origin main
   ```
2. Pubblica la prima Release baseline (`v2026.12.03`) con gli asset già generati in `dist/` (`dist/manifest.json` e `dist/prontuario_completo.db.gz`):
   - **Con script Python + Personal Access Token (con permesso `repo`):**
     ```bash
     python scripts/publish_baseline.py --publish --token <TUO_GITHUB_PAT>
     ```
   - **Oppure da interfaccia web GitHub:** apri `https://github.com/MatAsr2297/prontuario-db-updates/releases/new`, imposta Tag **`v2026.12.03`**, carica `dist/manifest.json` e `dist/prontuario_completo.db.gz`, e pubblica come *Latest release*.
3. Dal mese successivo, la GitHub Action **Monthly Prontuario DB Delta Update** si occuperà automaticamente di scaricare le novità AIFA/DDInter, generare il delta leggero (pochi KB/MB) e pubblicare la nuova Release!
