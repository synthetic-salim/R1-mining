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
    config_*.json         ein Kandidat pro Datei, von Hand gepflegt
    runs/hits/            Reports der Kandidaten, die weiterverfolgt werden
    runs/miss/            Reports der verworfenen — als Lehrstück behalten

  Das Sieb: maschinelle Vorsortierung, Reihenfolge wie aufgeführt

    warteschlange.py      arbeitet warteschlange.txt unbeaufsichtigt ab
    familie.py            füllt die Warteschlange aus einer CATH/Pfam-Familie
    suche.py              alle PDB-Einträge zu einer UniProt-ID (braucht Netz)
    triage.py             stuft ein, wie stark die Kontrollen sind
    config_bauen.py       schreibt einen Config-VORSCHLAG nach vorschlaege/
    nummerierung.py       zieht abweichende Kettennummerierung gerade
    durchlauf.py          rechnet die Vorschläge, sammelt kandidaten/ergebnisse.tsv
    pruefung.py           Regel 8 und 10 auf die im Band, -> geprueft.tsv/.md
    morgen.py             eine Tabelle, nach der sich entscheiden lässt
    kandidaten/           PDB-Metadaten (nicht im Repo) + die Tabellen (schon)
    vorschlaege/          die erzeugten Configs
    runs/sieb/            ihre Reports — ungeprüft, siehe runs/README.md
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
`Patch 1: ... (12 Reste, 814 A^2)` liefern. Dieselbe Pruefung und acht
weitere macht

    python selbsttest.py

auf einen Schlag -- **nach jeder Aenderung an der Pipeline laufen lassen.**
Drei der neun Erwartungen sind Kontrollen, die 0 liefern muessen; das sind
die wichtigeren. Eine Pipeline, die zwischen gleichartigen Ketten etwas
findet, ist kaputt, egal wie gut ihre Treffer aussehen.

Eine Abweichung heisst nicht automatisch, dass die Pipeline kaputt ist -- sie
heisst, dass Ergebnis und NOTES.md auseinanderlaufen. Was von beiden falsch
ist, entscheidet der Mensch. **Erwartungen fuer `config_dctb.json` und
`config_dctb_blindtest.json` stehen bewusst nicht drin:** deren Ergebnisse
sind widerlegte Artefakte, ein Test darauf wuerde die Pipeline auf einen
Fehler festnageln. Getestet wird stattdessen die Gegenprobe.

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

   → **Und „anderer Ligand" ist nicht „unbeladen".** Wer den Kettenliganden
   gegen *einen* Hauptcode vergleicht, erklärt alles andere zu apo. Das
   hat am 14.12.2026 AlgQ1 und LAO durch ihr eigenes Sieb fallen lassen:
   bei AlgQ1 steckt die Oligolänge im Code (`BEM*2` ≠ `BEM*3`), bei LAO
   ist es die Mehrfachspezifität (Lys, Arg **und** His). Beide Male stand
   die geschlossene Kette im Nenner und eine davon als Referenz. Drei
   Töpfe statt zwei: beladen, anders beladen, frei — und was anders
   beladen ist, geht nie nach `null`. Der Sieblauf-Abschnitt in
   [`NOTES.md`](NOTES.md) hat die Zahlen.

   → **Und ein Puffer ist kein Analyt.** `triage.PUFFER` führte PEG, PGE,
   1PE und P6G, aber nicht `PG4` — dasselbe Tetraethylenglykol eine
   Stufe weiter —, und nicht `TLA`, die L-Weinsäure zum gelisteten
   D-Isomer `TAR`. Acht Configs waren dadurch nach einem
   Kryoschutzmittel sortiert; Q9CES5 stand mit dem Analyten
   „TETRAETHYLENE GLYCOL" in der Tabelle, P0AEY0 fiel nach der Korrektur
   von 3,23 Å auf 1,74 Å, und drei Kandidaten hatten überhaupt keinen
   Nicht-Puffer-Liganden. Ein Stoff steht in der Liste, einer seiner
   Codes nicht — und das fällt nicht auf, weil die Liste vollständig
   aussieht.
   **Neue Codes über `_chem_comp.name` aus der mmCIF belegen**, nicht aus
   dem Gedächtnis ergänzen; die Namen stehen in jeder Datei.

   → **Und umgekehrt: `PUFFER` ist global, die Frage ist es nicht.** FE
   und CO3 sind Kristallisationsbestandteil bei einem Zuckerbindeprotein
   und der **Analyt** bei einem Transferrin; PO4 ist Puffer überall außer
   bei einem Phosphatbindeprotein. Am 18.12.2026 hat die Liste dadurch
   sechs Kandidaten als „kein Ligand" verworfen — darunter FutA2, wo
   2VOZ „Apo FutA2" heißt und 2VP1 „Fe-FutA2". Global streichen wäre der
   größere Fehler. Stattdessen **eine Ausnahme je Kandidat, mit Beleg aus
   der Hinterlegung**, in [`kandidaten/analyten.tsv`](kandidaten/analyten.tsv);
   `triage.ausnahmen()` liest sie. Und wenn gar kein Nicht-Puffer-Ligand
   übrig bleibt, nennt die Notizspalte, **welche** Codes gefiltert wurden
   und welche sich zwischen den Einträgen unterscheiden — ein
   Zustandskontrast unter lauter „Puffern" ist der Fall, den ein Mensch
   ansehen muss. „UNBRAUCHBAR" allein verbirgt ihn.

   → **Und eine Kettenkennung ist nicht automatisch ein Protein.**
   Oligosaccharide und viele Liganden bekommen in mmCIF eine eigene
   `auth_asym_id`: 1ZU0 hat genau eine Polymerkette A, die NAG sitzt auf
   Kennung B. Wer die Ketten aus den Metadaten einsammelt, ohne gegen die
   Polymer-Einheiten zu prüfen, erfindet leere Proteinketten — und damit
   Gold-Kontrollen, die es nicht gibt. Am 15.12.2026 fiel dadurch die
   Zahl der Gold-Kandidaten im Sieb von 66 auf 20; AlgQ1, CBP, D1AWE0 und
   BxlE verloren ihre Einstufung, DctB behielt sie zu Recht. Zwei
   Konsequenzen, beide in `triage.ketten_zustand`:

   - Ligandenketten werden nicht zu Proteinketten. Ihr Ligand geht
     trotzdem nicht verloren, sonst fallen die Zuckerbindeproteine durch
     — er wird den Polymerketten zugeschlagen.
   - Hat ein Eintrag **mehrere** Polymer-Einheiten, muss zusätzlich die
     Accession stimmen, sonst analysiert man das falsche Molekül eines
     Komplexes (2I58: A,B das eine Protein, C,D das andere). Bei einer
     einzigen Einheit darf sie *nicht* geprüft werden — sonst verliert
     man Einträge, die unter einer anderen Accession geführt sind und
     die nur die Sequenzsuche findet (CBPs 8I5J, 8I5K).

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

   → **Präzisierung (LAO).** Der eigentliche Satz ist allgemeiner: *der
   Nenner muss dieselbe Variationsquelle enthalten wie der Zähler.* „Aus
   demselben Kristall" ist der Spezialfall für ein Signal innerhalb eines
   Kristalls. Ist das Signal ein Vergleich **zwischen** Kristallen — und das
   ist es bei fast jedem apo/holo-Paar —, dann gehören auch **mehrere
   Einträge desselben Zustands aus verschiedenen Kristallen** in `null`.
   Bei LAO sind das drei ligandenfreie Ketten aus drei Kristallen: Streuung
   0,25–0,53 Å gegen 2,15 Å Signal, S/N 8,4. Das ist die erste S/N-Zahl der
   Serie, die etwas misst. **Bei einem neuen Kandidaten zuerst nachsehen, wie
   viele Einträge es für dieselbe UniProt-ID gibt** — bei LAO waren es 23.
   Unter drei unabhängigen Kristallen desselben Zustands lässt sich ein
   Befund hinterher nicht absichern; dann lieber gar nicht anfangen. Zwei
   Fallen dabei, beide am 14.12.2026 aufgelaufen:

   - **Die Search-API unterzählt.** Einträge, die ihre Referenz nicht als
     `UNP` führen, fehlen in der Abfrage über
     `...reference_sequence_identifiers.database_accession` — bei AlgQ1
     meldete sie 5 statt 7 (1Y3N und 1Y3P fehlten). Gegen die Titel und
     die vorhandenen Dateien gegenprüfen.
   - **Mehrere Einträge sind nicht mehrere Kristalle.** Bei CBP sind vier
     Einträge zwei Datensätze: 1ZU0 und 4GFR teilen Messdatum
     (2004-07-31), Raumgruppe und Zelle auf 0,02 Å. **Das Messdatum
     (`diffrn_detector.pdbx_collection_date`) vergleichen**, nicht das
     Hinterlegungsdatum — Neuverfeinerungen werden Jahre später
     hinterlegt.

   Und die Grenze des Tests: **Zustand und Raumgruppe sind bei apo/holo
   praktisch nie getrennt** — ein Protein, das seine Form ändert,
   kristallisiert anders. Der Test trennt das nicht, er *begrenzt* die
   Packungswirkung, indem er sie innerhalb eines Zustands über möglichst
   verschiedene Kristalle, Zellen und Gitterumgebungen misst. Eine
   Schranke ist nur so viel wert wie die Bandbreite, aus der sie stammt:
   AlgQ1s 0,26 Å aus sechs Kristallen und zwei Zelltypen sagt etwas,
   BxlEs 0,11 Å aus zwei Ketten eines Kristalls fast nichts.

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

    → **Dasselbe galt für die Fläche.** `pruefung.py` prüfte gegen exakt
    500,0, obwohl diese Datei und sein eigener Docstring „~500 Å²"
    schreiben — und verwarf am 18.12.2026 Q9CES5 mit 491 Å² und P19491
    mit 479 Å², also 2 % und 4 % darunter. Jetzt dieselben 8 %, und der
    knappe Fall bleibt als „knapp unter 500" in der Begründung stehen.

    → **Und eine Prüfung, die zwischengespeichert wird, muss ihren
    Cache an den Regeln hängen, nicht nur an den Daten.** `pruefung.py`
    verglich das Alter jeder Config mit dem der Ergebnistabelle — die es
    nach jedem Kandidaten selbst neu schrieb. Ab dem zweiten Kandidaten
    galt damit alles als aktuell: **pro Lauf wurde genau ein Kandidat neu
    geprüft.** Die Tabelle, nach der entschieden wird, zeigte dadurch
    Urteile, die gegen längst ersetzte Configs gefällt worden waren; ein
    vollständiger Neulauf bewegte 15 davon, neun nach „KEIN PATCH".
    Zeitstempel einmal vor der Schleife merken, und die Mtime der
    prüfenden Skripte mit einrechnen.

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

13. **Ketten müssen untereinander vergleichbar sein, nicht bloß dasselbe
    Protein sein.** Die Pipeline rechnet über die **gemeinsamen** Reste;
    eine Kette, die aus der Reihe fällt, schneidet sie für alle anderen
    mit weg. Drei Formen, alle am 14./15.12.2026 aufgelaufen:

    - **Verkürztes Konstrukt** — LAOs 6XKS mit 145 von 238 Resten drückte
      die gemeinsamen Reste von 236 auf 144, und das „Signal" von 2,2 auf
      7,1 Å.
    - **Fusion** — Q63226s 5L2E mit 688 statt 265 Resten. Maßgeblich ist
      die Länge, die sich **wiederholt**, nicht der Median: bei MBP sind
      die Fusionen in der Mehrheit, der Median liegt bei 464 Resten und
      hätte die 370 des echten Proteins aussortiert.
    - **Nummerierungsversatz** — MBPs `1ez9 B` ist mit 1001–1370
      durchnummeriert, Lactoferrins `1cb6 A` mit 1001–1691, Q5SK82 trägt
      pro Tetramerkette einen eigenen Tausender. Der gemeinsame
      Restbereich wird leer, der Lauf bricht mit „kein gemeinsamer
      Restbereich" ab. **Behoben am 18.12.2026:**
      [`nummerierung.py`](nummerierung.py) belegt jede Kette über die
      **Restnamen** gegen die häufigste Nummerierung und schreibt das
      Ergebnis als `"versatz"` in die Config; `r1_pipeline` und
      `build_site` wenden ihn an. Neun der zehn abgebrochenen Läufe
      rechnen seitdem.

      → **Der Versatz um EINS ist der gefährlichere, weil er nicht
      abbricht.** MBPs `8c8f A` steht auf 2–371 statt 1–370 — dieselbe
      Sequenz, um einen Rest weitergezählt — und war die **Referenz** der
      Config. Die Pipeline paart über die Restnummer, stellt also Rest
      *i* gegen Rest *i−1*; benachbarte Cα liegen 3,8 Å auseinander, und
      das Ergebnis ist eine diffuse Erhöhung über die ganze Matrix, die
      nach Signal aussieht. Gefunden auch bei Lactoferrin (`2bjj X`,
      `7jrd B`) und P42264 (`4e0w A`, `8bsu A`). Deshalb wird **jede**
      Kette belegt, nicht nur die mit Tausenderversatz. Zwei Schranken
      dabei: der Anker ist die **häufigste** Nummerierung und nicht die
      längste Kette (sonst gilt MBPs Homolog `1jvx A` als richtig und die
      16 korrekten Ketten als verschoben), und ein Versatz ist nur ein
      Vielfaches von 1000 oder ein kleiner Wert — ohne diese Schranke
      schob die Suche bei P42260 die Ligandenbindedomäne mit −427 auf die
      N-terminale Domäne und traf dabei 88 % der Restnamen.

    Die **UniProt-Länge ist dabei Obergrenze, nicht Anker**: ein Konstrukt
    kann nicht länger sein als das Protein plus Tag, aber sehr wohl
    kürzer. Als Anker wäre sie der größere Fehler — die
    Glutamatrezeptoren der Serie sind durchweg als isolierte
    Ligandenbindedomäne kristallisiert (P19493: 257 von 902 Resten),
    DctBs 2ZBB ist die Sensordomäne (305 von 621).

14. **Was als „Signal" gemeldet wird, muss aus den holo-Ketten kommen.**
    `durchlauf.report_lesen` nahm das Maximum über die ganze DDM-Rangfolge,
    also auch über Ketten in `null`. Von 165 Siebläufen waren dadurch 18
    zu hoch gemeldet, keiner zu niedrig — bis zu 12,9 Å, wo die beladenen
    Ketten bei 1,5 Å standen. Die Spalte misst sonst „größte Abweichung
    irgendeiner Kette", und das ist keine Signalzahl.

## Größenordnungen

| | |
|---|---|
| echtes Scharniersignal | 1,4–2,2 Å mittlere DDM-Änderung |
| Rauschen zwischen Ketten gleichen Zustands | 0,2–0,5 Å |
| Scaffold-Paratop **bedeckt** insgesamt | 700–900 Å² |
| Patchfläche, die sich **bewegen** muss | ≥ ~500 Å² |
| SASA-Schwelle exponiert | 20 Å² |
| Patchdurchmesser, darüber neu clustern | ~25 Å |
| Eigenform-Änderung im Patch, darunter wertlos | 0,5 Å |

Alles unter ~0,5 Å ist Rauschen. CmpA lag bei 0,11–0,24 und wurde verworfen.

**Die beiden Flächenzahlen sind zwei verschiedene Dinge und wurden in der
Serie lange verwechselt.** 700–900 Å² ist, was ein Paratop überhaupt
*bedeckt* — daraus folgt keine Untergrenze dafür, wie viel davon seine
Form ändern muss. Maßgeblich für einen Sensor ist die bewegliche Fläche,
und **~500 Å² genügen** (Entscheidung vom 14.12.2026): sie passen mit Rand
in ein Paratop. Bis dahin waren AlgQ1 (517 Å²) und XylF (504 Å²) als
„Patch zu klein“ geführt, weil ihre Fläche gegen das falsche Fenster
gehalten wurde. Darunter liegt weiterhin SpuD mit 441 Å².

Die Fläche allein entscheidet aber nach wie vor nichts: Durchmesser
(Regel 8) und Eigenform-Änderung (Regel 10) sind davon unberührt und
müssen weiter geprüft werden.

## Git

Identität ist repo-lokal gesetzt (`synthetic-salim`, noreply-Adresse), nicht
global — der eine Rechner ist ein Arbeitsplatzrechner. Bei einem frischen
Clone neu setzen.

`ApoHolo/` bleibt draußen: die Strukturen sind öffentliche PDB-Einträge und
via `fetch_structures.py` reproduzierbar. Keine Strukturdaten committen.
