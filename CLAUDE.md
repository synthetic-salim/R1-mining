# R1-Mining

Apo/holo-Konformationsanalyse von Rezeptorkandidaten. Ziel: Proteine finden,
die bei Ligandenbindung eine Formänderung zeigen, die groß und zugänglich
genug ist, dass ein Binder sie unterscheiden kann.

**Sprache: Deutsch.** Code-Kommentare und Ausgaben des Skripts auch.

## Erst lesen

[`NOTES.md`](NOTES.md) ist der inhaltliche Stand: Tabelle aller bewerteten
Kandidaten, pro Kandidat die Vorbehalte, offene Baustellen an der Pipeline,
nächste Schritte. **Immer zuerst lesen** — die Chat-Historie ist pro Rechner
und pro Sitzung verloren, NOTES.md nicht. Wenn ein Lauf ein neues Urteil
ergibt, gehört es dorthin, nicht nur in die Antwort.

## Aufbau

    r1_pipeline.py        die Analyse. Nur numpy, liest mmCIF als Text.
    fetch_structures.py   lädt die .cif aus den PDB-IDs der Configs nach
    config_*.json         ein Kandidat pro Datei
    runs/                 Reports, vom "ausgabe"-Feld der Config geschrieben
    ApoHolo/              Strukturdaten, NICHT im Repo (.gitignore)
    NOTES.md              Befunde und Vorbehalte

Nach einem frischen Clone:

    python -m venv .venv
    .venv/Scripts/python.exe -m pip install numpy    # Windows
    .venv/bin/python -m pip install numpy            # Linux/macOS
    python fetch_structures.py
    python r1_pipeline.py config_bxle.json

Der letzte Befehl ist die Gegenprobe und muss
`Patch 1: ... (12 Reste, 814 A^2)` liefern.

**Welcher Interpreter, ist pro Rechner verschieden** — erst prüfen, nicht
annehmen:

    (Get-Command py, python, python3 -ErrorAction SilentlyContinue).Source
    $env:VIRTUAL_ENV

- Auf einem Rechner der Serie gibt es **kein `py`**; dort ist der venv-Weg
  oben der richtige, und `python` muss das venv-Interpreter sein, sonst
  fehlt numpy.
- Auf dem anderen existiert `py` und zeigt auf ein System-Python **mit**
  numpy (3.14.10 / numpy 2.5.5, kein venv); dort genügt `py <skript>`.

Die Doku nennt `python`, weil das überall funktioniert, sobald ein venv
aktiv ist. Wenn ein Befehl aus dieser Datei scheitert, liegt es fast immer
hieran und nicht am Skript.

## Wie gerechnet wird

Superpositionsfrei über Differenz-Distanzmatrizen interner Cα-Cα-Abstände.
Zwei Modi, nach Mechanismus zu wählen:

- `shift` — Verschiebung pro Rest. Lokale Umlagerung.
- `composite` — Restpaare, die im Referenzzustand weit und in allen
  holo-Ketten nah sind. Scharnierbewegung / Venusfliegenfalle.

Bei Unklarheit beide laufen lassen und vergleichen.

## Regeln für neue Kandidaten

Diese Regeln sind nicht Stilfragen — jede einzelne stammt aus einem Fehler,
der schon passiert ist.

1. **Pfade in der JSON mit Schrägstrichen**, relativ zur Repo-Wurzel
   (`ApoHolo/XylF_coords`), nie absolut. Sonst läuft es auf dem anderen
   Rechner nicht.

2. **Vor dem Schreiben der Config die Dateien inventarisieren**, nicht raten:
   welche Ketten, welche HETATM-Reste, welche Restnummern. `lese_cif` und
   `heteroatome` sind dafür da. Ligandencodes aus dem Gedächtnis sind falsch —
   bei XylF war XYS geraten, richtig ist XYP.

3. **HETATM pro Kette prüfen, nicht pro Datei.** `heteroatome()` zählt über
   die ganze Datei. Genau das hat bei DctB verdeckt, dass das Succinat in
   3E4O nur in Kette A sitzt und Kette B leer ist — und eine leere Kette
   stand dadurch in `holo`.

4. **`null` braucht mindestens 3 Ketten im gleichen Zustand.** Gibt es die
   nicht, sagen statt mit weniger rechnen. Die S/N-Zahl, die das Skript bei
   weniger ausgibt, ist nicht lesbar.

5. **`null` muss aus demselben Kristall kommen wie `holo`,** sonst misst der
   z-Wert den Kristallunterschied. Das ist der DctB-Fehler: das Rauschen kam
   aus 2ZBB (eine Elementarzelle, also Rauschen *innerhalb* eines Kristalls),
   das Signal war ein Unterschied *zwischen* Kristallen. Ergebnis: z-Werte
   bis 47 — und ein Blindtest mit der unbeladenen Kette als `holo` liefert z
   bis 48. Der Test war blind.

   → **Der DctB-Abschnitt in [`NOTES.md`](NOTES.md) erklärt das vollständig,
   mit Zahlen und drei nachrechenbaren Configs.** Das ist das Lehrstück zu
   dieser Pipeline; wer verstehen will, wie sie in die Irre führt, liest
   dort.

6. **Liganden, die binden ohne zu schalten, gehören in `null`,** nicht in
   `holo`. Das ist die wertvollste Kontrolle. Zwei Formen, nach Qualität:
   - beladene und unbeladene Kette in **derselben Elementarzelle**
     (Goldstandard)
   - Ligand gebunden, aber Konformation offen — XylFs 3M9X, das mit 0,16 Å
     auf apo-Niveau bleibt, während geschlossen 1,74 Å zeigt

7. **Ein Signal ohne Kontrolle ist kein Signal.** Die Pipeline fragt nicht
   „ändert der Ligand die Form", sondern „unterscheiden sich diese beiden
   Dateien". Dass der Ligand der Grund ist, muss das Studiendesign
   sicherstellen, nicht das Skript.

8. **Patches auf Durchmesser prüfen.** `max_dist` in `patches()` ist mit
   12,0 Å fest verdrahtet und kettet über große Proteine getrennte Gruppen
   zusammen. Bei AlgQ1 ergab das einen „Patch" von 45,7 Å Durchmesser. Bei
   mehr als ~25 Å neu clustern.

## Größenordnungen

| | |
|---|---|
| echtes Scharniersignal | 1,4–2,2 Å mittlere DDM-Änderung |
| Rauschen zwischen Ketten gleichen Zustands | 0,2–0,5 Å |
| Scaffold-Paratop deckt | 700–900 Å² |
| SASA-Schwelle exponiert | 20 Å² |

Alles unter ~0,5 Å ist Rauschen. CmpA lag bei 0,11–0,24 und wurde verworfen.

## Git

Identität ist repo-lokal gesetzt (`synthetic-salim`, noreply-Adresse), nicht
global — der eine Rechner ist ein Arbeitsplatzrechner. Bei einem frischen
Clone neu setzen.

`ApoHolo/` bleibt draußen: die Strukturen sind öffentliche PDB-Einträge und
via `fetch_structures.py` reproduzierbar. Keine Strukturdaten committen.
