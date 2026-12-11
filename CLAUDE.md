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
                          main() = _analyse() + steckbrief()
    fetch_structures.py   lädt die .cif aus den PDB-IDs der Configs nach
    sequenz.py            Löslichkeits-Screen aus der Sequenz
    build_site.py         baut site/daten.json aus den Configs
    site/                 interaktive Übersicht (3D-Cα-Spur, Patch, Ligand)
    config_*.json         ein Kandidat pro Datei
    runs/hits/            Reports der Kandidaten, die weiterverfolgt werden
    runs/miss/            Reports der verworfenen — als Lehrstück behalten
    ApoHolo/              Strukturdaten, NICHT im Repo (.gitignore)
    NOTES.md              Befunde und Vorbehalte

Reports schreibt das `"ausgabe"`-Feld der Config. **Wechselt ein Kandidat die
Schublade, muss `"ausgabe"` mitwandern**, sonst landet der nächste Lauf wieder
in der alten. Das Kriterium steht in [`runs/README.md`](runs/README.md).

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
   zusammen. Bei mehr als ~25 Å neu clustern. Das hat schon drei Befunde
   verfälscht: AlgQ1 45,7 Å, CBP 42,2 Å, XylF 32,7 Å.

   → **Eine Fläche im 700–900-Fenster ist kein Gütesiegel.** XylFs 800 Å²
   standen zwei Serien lang als Treffer in der Tabelle, gerade *weil* die
   Zahl gut aussah und niemand nachgesehen hat; übrig bleiben 146 Å².
   `python build_site.py` prüft jeden Patch von selbst und zeigt beide
   Fassungen — der schnellste Weg, einen neuen Kandidaten gegenzuprüfen.

9. **Jede Config braucht einen `steckbrief`.** Das Skript druckt ihn unter
   den Report — auch unter einen ohne Treffer. Ein Report muss allein lesbar
   sein: die Zahlen sagen, *wie stark* sich etwas bewegt, nicht was das
   Protein misst, welche Faltungsklasse es hat und was uns das bringt.
   Felder, alle optional, Reihenfolge macht das Skript:

       protein, organismus, analyt, rolle, domaene,
       mechanismus, mehrwert, vorbehalt

   `rolle`, `domaene` und `mechanismus` **aus der mmCIF belegen**, nicht aus
   dem Gedächtnis — `_struct.title`, `_struct_keywords.pdbx_keywords` und
   `_struct_keywords.text` stehen in jeder Datei. Dort stand etwa, dass DctB
   eine PAS-Doppeldomäne ist und kein SBP, und dass CBP laut Hinterlegung
   selbst als Signalgeber geführt wird. `vorbehalt` ist Pflicht, sobald einer
   bekannt ist: der Report wird sonst optimistischer gelesen, als er ist.

   **Nur ASCII** im Steckbrief. Die Reports werden ohne `encoding=` geöffnet,
   also in der Codepage des Rechners — „A^2" statt „Å²", wie in der übrigen
   Ausgabe.

10. **Der Patch muss seine eigene Form ändern.** Maßgeblich ist die größte
    Änderung der Cα-Abstände **innerhalb** des Patches. Bleibt die unter dem
    Rauschband von 0,5 Å, ist der Patch in apo und holo gleich geformt — ein
    Binder sieht dort zweimal dasselbe und kann die Zustände nicht
    unterscheiden, wie groß das Signal im übrigen Protein auch ist.

    Das ist nicht dasselbe wie ein hoher DDM-Wert. **Der DDM-Wert eines
    Restes ist nicht seine Eigenbewegung**, sondern die Änderung seiner
    Abstände zu *allen* Resten; ein stillstehender Rest bekommt einen hohen
    Wert, sobald sich der andere Lappen gegen ihn dreht. Beispiel: CBPs
    dritter Patch (Reste 22–24, 209 Å²) hat DDM-Werte um 4,8 Å und eine
    Eigenform-Änderung von 0,10 Å — als Sensorstelle wertlos.
    `build_site.py` gibt die Zahl als `eigen_max` aus, die Seite markiert
    solche Patches als „formgleich".

11. **Prüfschwellen mit Toleranz, nicht als harte Kante.** Die „~25 Å" aus
    Regel 8 waren in `build_site.py` zuerst exakt 25,0 — und zerlegten XylFs
    Patch bei 25,1 Å Durchmesser eine Stufe zu weit, was einen falschen
    Befund („formgleich, als Sensor wertlos") erzeugte. Jetzt 8 % Toleranz.
    Wer eine Gegenprüfung einbaut, prüft auch sie gegen: eine Schwelle, die
    als „ungefähr" formuliert ist, darf nicht binär entscheiden.

    Zweite Hälfte derselben Regel: **was eine Prüfung aussortiert, muss
    sichtbar bleiben.** Exponierte Kernreste, deren Gruppe unter `patch_min`
    fällt, verschwanden auf der Seite lautlos — bei XylF der Rest 42, der im
    Report steht. Der Report nennt sie „Einzelreste (verworfen)"; die Seite
    zeichnet sie als offene Ringe.

12. **Der Löslichkeits-Screen in [`sequenz.py`](sequenz.py) ist kein
    Vorhersagemodell.** Er rechnet nur Größen, die exakt aus der Sequenz
    folgen — GRAVY (Kyte-Doolittle 1982), pI und Nettoladung (EMBOSS-pKa),
    Turn-Anteil N/G/P/S, Cystein, längste hydrophobe Folge — und gibt
    **bewusst kein Gesamturteil**. Grund: Protein-Sol ist ein trainiertes
    10-Feature-Modell, das ohne seinen Datensatz nicht nachbaubar ist, und
    die Koeffizienten von Wilkinson-Harrison werden in den Quellen
    widersprüchlich wiedergegeben. Koeffizienten aus zweiter Hand abschreiben
    wäre Regel 2 verletzt.

    Für eine validierte Zahl `site/sequenzen.fasta` bei
    protein-sol.manchester.ac.uk einsetzen — **vorher Tags und Signalpeptid
    abschneiden**, sonst bewertet man den Vektor. Die Erkennung dafür steckt
    in `tags_erkennen()`: DctB trägt His6 plus Thrombin-Stelle (21 Reste,
    verschiebt den pI um 0,5), BxlE ein Signalpeptid (Modell ab Rest 38).

    **Der pI wird in zwei pKa-Sätzen ausgegeben**, EMBOSS und
    Bjellqvist/ProtParam, weil dieselbe Sequenz je nach Satz um bis zu 0,6
    Einheiten abweicht (AlgQ1: 8,44 gegen 7,84). Wer Zahlen mit einem anderen
    Werkzeug vergleicht, muss den Satz kennen — ein pI ohne Angabe des
    pKa-Satzes ist keine vergleichbare Zahl. Die residuenspezifischen
    Terminus-Korrekturen von ProtParam sind nicht drin (< 0,1 Einheiten).

    Zwei Vorbehalte, die mitgenannt werden müssen: die Sequenz ist die
    **hinterlegte Konstruktsequenz**, nicht die aufgelöste (BxlE: 436 gegen
    398 Reste), und **jeder Kandidat dieser Serie hat eine Kristallstruktur**,
    ist also ohnehin exprimierbar. Der Screen taugt zum Vergleich und für
    verkürzte Konstrukte, nicht als Urteil über die bestehenden.

## Größenordnungen

| | |
|---|---|
| echtes Scharniersignal | 1,4–2,2 Å mittlere DDM-Änderung |
| Rauschen zwischen Ketten gleichen Zustands | 0,2–0,5 Å |
| Scaffold-Paratop deckt | 700–900 Å² |
| SASA-Schwelle exponiert | 20 Å² |
| Patchdurchmesser, darüber neu clustern | ~25 Å |
| Eigenform-Änderung im Patch, darunter wertlos | 0,5 Å |

Alles unter ~0,5 Å ist Rauschen. CmpA lag bei 0,11–0,24 und wurde verworfen.

## Git

Identität ist repo-lokal gesetzt (`synthetic-salim`, noreply-Adresse), nicht
global — der eine Rechner ist ein Arbeitsplatzrechner. Bei einem frischen
Clone neu setzen.

`ApoHolo/` bleibt draußen: die Strukturen sind öffentliche PDB-Einträge und
via `fetch_structures.py` reproduzierbar. Keine Strukturdaten committen.
