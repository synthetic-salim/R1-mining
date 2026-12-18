# R1-Mining: Stand der Kandidatenbewertung

Arbeitsnotizen zur apo/holo-Konformationsanalyse mit [`r1_pipeline.py`](r1_pipeline.py).
Die Zahlen stehen in [`runs/hits/`](runs/hits/) und
[`runs/miss/`](runs/miss/); hier steht, was sie bedeuten, und in
[`runs/README.md`](runs/README.md), warum welcher Report wo liegt.

Stand: 14.12.2026

## Wie gerechnet wird

Superpositionsfrei über Differenz-Distanzmatrizen interner Cα-Cα-Abstände.
Zwei Modi:

- `shift` — Verschiebung pro Rest gegen eine Nullverteilung. Braucht
  mindestens 3 Ketten im gleichen Zustand, sonst ist das z sinnlos.
- `composite` — Restpaare, die im Referenzzustand weit auseinander und in
  allen holo-Ketten nah sind. Für Scharnierbewegungen (Venusfliegenfalle).
  Benutzt `null` **nicht** für die Kernfindung, nur für die S/N-Zahl.

Strukturdaten liegen nicht im Repo. Nachladen mit:

    python fetch_structures.py

`python` heisst hier das Interpreter des venv (`.venv/Scripts/python.exe` bzw.
`.venv/bin/python`) -- die Pipeline braucht numpy, ein System-Python ohne venv
bricht ab. Ein `py`-Launcher existiert nicht auf jedem Rechner.

## Ergebnisse

| Kandidat | Analyt | holo-DDM (Å) | n holo | Patch | Fläche | % bewegl. | Urteil |
|---|---|---|---|---|---|---|---|
| LAO | Histidin | 2,15 | 2 | 16 Reste | 703 Å² | 24 % | nur Pipeline-Test, Sensor existiert |
| AlgQ1 | Alginat-Oligos | 2,11–2,20 | 7 | 7 Reste¹ | 517 Å² | 23 % | **bestbelegter Kandidat, Patch reicht** |
| BxlE | Xylobiose | 1,45–1,46 | 2 | 12 Reste | 814 Å² | 20 % | bester Patch, Kristallform offen |
| XylF | Xylose | 1,74–1,78 | 3 | 11 Reste⁴ | 504 Å² | 17 % | **Treffer**, Kontrolle top |
| SpuD | Putrescin | 1,95–1,96 | 2 | 8 Reste | 441 Å² | 18 % | Patch knapp unter 500 Å² |
| CBP | Chitobiose | 2,97 | 1 | 14 Reste³ | 860 Å² | 25 % | stärkstes Signal, **kein Nenner** |
| CmpA | Bicarbonat | 0,11–0,24 | 2 | 0 | — | — | verworfen: kein Signal |
| DctB | Succinat | 0,23² | 1 | 0 | — | — | verworfen: Kristallartefakt |

¹ Das Skript meldet 15 Reste / 962 Å² — das ist ein Verkettungsartefakt, siehe unten.
² Gegen die leere Kette desselben Kristalls. Gegen apo aus einem anderen
  Kristall scheinbar 0,68 Å — das ist der Artefakt.
³ Das Skript meldet 34 Reste / 2089 Å² bei 42,2 Å Durchmesser — dasselbe
  Verkettungsartefakt wie bei AlgQ1, siehe unten.
⁴ Das Skript meldet 14 Reste / 800 Å², die haben aber 32,7 Å Durchmesser.
  Bei 8 Å bleiben 11 Reste / 504 Å² bei 25,1 Å. Siehe unten.

## Kristallform-Test (14.12.2026) — für die ganze Serie durchgerechnet

Der LAO-Test aus Regel 5 wurde auf alle verbliebenen Kandidaten angewandt:
für jede UniProt-ID alle PDB-Einträge auflisten, dann das Rauschen *gleichen
Zustands* über möglichst verschiedene Kristalle messen.

**Ergebnis vorweg: der Zustand lässt sich bei keinem dieser Proteine von der
Kristallform trennen** — warum das bei einer Fliegenfalle trotzdem kein
gleichrangiger Alternativvorschlag ist, steht unter
„Die Raumgruppen-Flanke“ im XylF-Abschnitt. Bei allen fünf liegt apo in einer anderen Raumgruppe
als holo — was kein Zufall ist, sondern die Sache selbst: ein Protein, das
seine Form ändert, kristallisiert anders. Ein apo/holo-Paar in derselben
Kristallform gibt es in der PDB für keinen von ihnen.

Was stattdessen geht: die Packungswirkung **eingrenzen**, indem man sie
innerhalb *eines* Zustands über so viele verschiedene Kristalle, Zellen und
Gitterumgebungen wie möglich misst. Das ist keine Trennung, aber eine obere
Schranke, und die ist nachrechenbar.

| Kandidat | Schranke | woraus gewonnen | Signal | Faktor |
|---|---|---|---|---|
| **AlgQ1** | **≤ 0,26 Å** | 21 Paare, 6 Kristalle, 2 Zelltypen, 2 Gitterumgebungen | 2,12–2,20 Å | **≥ 8** |
| LAO | ≤ 0,53 Å | 3 Kristalle (Punktmutanten) | 1,85–2,26 Å | 4–9 |
| XylF | ≤ 0,19 Å | 2 Kristalle *derselben* Form + 2 Ketten | 1,69–1,78 Å | ~9, Packung ungetestet |
| BxlE | ≤ 0,11 Å | nur 2 Ketten eines Kristalls | 1,45–1,46 Å | Packung ungetestet |
| CBP | — | nichts verfügbar | 2,97 Å | kein Nenner |

Die Spalte „Faktor" ist nur so viel wert wie die Spalte daneben. AlgQ1s
Schranke ist die breitest geprüfte der Serie, BxlEs die schmalste.

### Wie viele Einträge es überhaupt gibt

| Protein | UniProt | Einträge | davon unabhängige Kristalle |
|---|---|---|---|
| LAO | P02911 | 23 | viele |
| AlgQ1 | Q9KWT6 | **7** | 7 (Messdaten 2001–2011) |
| CmpA | Q55460 | 4 | — (verworfen) |
| CBP | Q9KUA3 | 4 | **2** |
| XylF | P37387 | 3 | 3, aber nur 2 Kristall*formen* |
| BxlE | Q76BU9 | **2** | 2 |
| SpuD | Q9I6J1 | 2 | 2 |

**Falle bei der Abfrage:** die Suche über
`...reference_sequence_identifiers.database_accession` unterzählt. AlgQ1s
1Y3N und 1Y3P führen ihre Referenz nicht als `UNP`, tauchen also nicht auf —
die API meldete 5 statt 7. Wer die Einträge zählt, muss gegen die lokal
vorhandenen Dateien und gegen den Titel gegenprüfen.

### BxlE — Test nicht durchführbar

Die gesamte PDB enthält **zwei** Einträge, 3VXB und 3VXC. Es gibt keinen
zweiten Eintrag eines der beiden Zustände, also ist kein Paar gleichen
Zustands aus verschiedenen Kristallen bildbar. Beide Ketten von 3VXC tragen
Xylobiose (auth-Ketten C und D, je 19 Atome) — auch der Goldstandard aus
Regel 6 fällt damit aus.

Das einzige messbare Rauschen bleibt 3VXC A gegen B: **0,114 Å**, zwei Ketten
*eines* Kristalls. Das ist genau der DctB-Nenner. Der apo/holo-Vergleich
überquert P 1 2₁ 1 (eine Kette) gegen P 2₁ 2₁ 2 (zwei Ketten).

Zwei Dinge sprechen trotzdem für BxlE und gehören festgehalten:

1. **Das Paar ist deutlich besser gematcht als DctBs.** Gleiches
   Hinterlegungsdatum (beide 2012-09-11, also dieselbe Studie und sehr
   wahrscheinlich dieselbe Präparation), gleiches Konstrukt, gleicher Puffer
   (25 % PEG 3350, 0,1 M Citrat, pH 3,2), gleiche Temperatur 293 K, gleiche
   Auflösung 1,85 Å. DctBs holo war ein SeMet-Kristall, chemisch ein anderes
   Protein. Bei BxlE bleibt als Störgröße ausschließlich Packung.
2. **Die Packung pro Molekül ist eingegrenzt.** A und B sitzen in P 2₁ 2₁ 2
   in verschiedenen Gitterumgebungen und stimmen auf 0,114 Å überein, während
   beide von apo um 1,458 bzw. 1,446 Å abweichen. Damit Packung die 1,45 Å
   erklärt, müsste es ein Effekt sein, den *beide* Ketten gemeinsam tragen.
   Möglich, aber ein engeres Schlupfloch als bei DctB, wo die leere Kette im
   selben Kristall bereits die volle apo-Differenz zeigte.

**Nicht als Kontrolle verbuchen:** 3VXB trägt vier Glycerinmoleküle, zwei
davon am Rand der Zuckertasche (GOL A503 3,5 Å, A504 5,9 Å zum nächsten
Taschenrest). Das stammt aus dem Kryo-/Kristallisationspuffer und ist ein
Lösungsmittelmolekül, kein Ligand — es taugt *nicht* als
„bindet ohne zu schalten"-Kontrolle im Sinne von Regel 6. Dasselbe gilt für
das Mn²⁺ in 1ZU0 (MnSO₄ in der Bedingung) und das Sulfat in 4GF8
(Ammoniumsulfat). Festgehalten, damit es später niemand dafür hält.

### CBP — Test nicht durchführbar, und schlechter als bisher notiert

Vier Einträge, die **zwei Datensätze** sind. Der Beleg ist lückenlos:

| Paar | Raumgruppe | Zelle | Auflösung | Messdatum | DDM |
|---|---|---|---|---|---|
| 1ZU0 / 4GFR | beide P 2₁2₁2₁ | auf 0,02 Å gleich | beide 2,2 | **beide 2004-07-31** | 0,013 Å |
| 1ZTY / 4GF8 | beide P 3₂ 2 1 | auf 0,18 Å gleich | beide 2,3 | — | 0,042 Å |

Gleiche Kristallisationsbedingung, gleicher HET-Inhalt. Neuverfeinerungen,
keine unabhängigen Kristalle.

Gravierender: **jeder der vier Einträge hat genau eine Kette.** CBP hat damit
überhaupt keine Rauschschätzung — nicht einmal eine innerhalb eines
Kristalls. Das bisherige „Kontrolle fehlt" untertreibt: es gibt keinen Nenner
irgendeiner Art. Dazu überquert apo/holo P 3₂ 2 1 → P 2₁2₁2₁ **und** die
Fällungsmittel unterscheiden sich (Ammoniumsulfat/PEG400/HEPES gegen
PEG3500/Acetat/MnSO₄). Das Paar ist schlechter gematcht als BxlEs.

Immerhin ist eine Störgröße ausgeschlossen: das Mn²⁺ sitzt **32,8 Å** vom
Zucker entfernt an einer Oberflächenstelle (nächste Cα 337, 343, 341, 339),
außerhalb des Patches. Es erklärt die Scharnierbewegung nicht.

### AlgQ1 — besteht den Test, als einziger echter Kandidat

Sieben Einträge, **sieben verschiedene Messdaten** von 2001-04-21 bis
2011-07-18 — echte unabhängige Kristalle, keine Neuverfeinerungen. Die
paarweise Matrix über alle acht Ketten (489 gemeinsame Reste):

    Rauschen gleicher Zustand (21 Paare, alle ligandengebunden):
      3VLU gegen 3VLV (gesaettigt/ungesaettigt)   0,069 A   <-- kleinster
      1Y3N gegen 3A09                             0,097 A
      1Y3N gegen 1Y3P                             0,139 A
      3VLW-A gegen 3VLW-B (ein Kristall!)         0,199 A
      3VLV gegen 3VLW-B                           0,255 A   <-- groesster

    Signal (1Y3Q apo gegen jede holo-Kette):      2,115 - 2,201 A

**Der entscheidende Vergleich ist 3VLW A gegen B mit 0,199 Å.** Zwei Ketten
*eines* Kristalls — und dieser Wert liegt mitten im Bereich der
Zwischen-Kristall-Werte (0,069–0,255 Å). Bei DctB war das
Zwischen-Kristall-Rauschen (0,67 Å) dreimal so groß wie das innerhalb
(0,23–0,48 Å); genau diese Lücke war der Artefakt. Hier gibt es keine Lücke:
ob zwei Ketten im selben Kristall liegen oder in Kristallen zehn Jahre
auseinander, macht keinen Unterschied. Die Kristallidentität trägt bei diesem
Protein nichts bei.

Zusätzlich deckt die Schranke **unterschiedliche Packung** ab: 3VLW hat eine
deutlich andere Zelle (79,8 × 67,5 × 90,7 gegen 58,4 × 67,5 × 62,8 der
übrigen) und zwei Moleküle pro Asymmetrieeinheit. Das ist die einzige Stelle
der Serie, an der verschiedene Packung innerhalb eines Zustands gemessen
wurde — und sie bewegt das Protein um 0,20–0,26 Å, nicht um 2,2 Å.

**Konfundierung bleibt:** 1Y3Q (apo) ist als einziger Eintrag P 2₁2₁2₁, alle
sieben holo-Ketten sind P 1 2₁ 1. Zustand und Raumgruppe sind also auch hier
nicht getrennt. Die Schranke sagt nur, dass *dieses* Protein auf Packung
schwach reagiert; sie schließt nicht aus, dass die dritte Raumgruppe etwas
täte, was die anderen sechs Kristalle nicht tun. Das ist der ehrliche Rest.

**Nebenbefund für die Sensoridee:** 3VLU (gesättigtes Oligo) gegen 3VLV
(ungesättigtes) ergibt 0,069 Å — andere Ligandenchemie, praktisch identische
Konformation. Über Di-, Tetra-, gesättigte, ungesättigte und
Mannuronat-Oligos schließt das Protein in **denselben** Zustand. Ein Binder
gegen die geschlossene Form meldet damit die Substratklasse, nicht ein
einzelnes Molekül. Das ist dieselbe Eigenschaft, die LAOs
„multiple ligand specificity" ausmacht.

## Was bei jedem Kandidaten zu beachten ist

### LAO (2LAO apo / 1LAG Histidin) — Pipeline-Test, kein Zielkandidat

**Für LAO gibt es bereits einen Sensor.** Der Lauf war ein Test der
Pipeline, kein Kandidatenvorschlag — sein Wert ist rein methodisch: der
Beweis, dass diese Pipeline überhaupt eine belastbare S/N-Zahl liefern
kann, wenn die Datenlage es hergibt. Als Ziel fällt er raus; die Zahlen
bleiben als Maßstab für die anderen stehen.

Periplasmatisches Lysin-/Arginin-/Ornithin-Bindeprotein (ArgT) aus
*Salmonella typhimurium*, 238 Reste, UniProt P02911. Der 1LAG-Titel nennt
„multiple ligand specificity" — das Protein bindet mehrere basische
Aminosäuren, ein Binder dagegen meldet also die Klasse.

**Der erste Kandidat, dessen gemeldeter Patch alle Prüfungen ohne
Nachbesserung besteht:** 16 Reste, 703 Å² im Paratop-Fenster, **21,2 Å
Durchmesser** (nicht verkettet, Regel 8), **Eigenform-Änderung 16,6 Å**
(nicht formgleich, Regel 10), 6,3–12,7 Å vom Liganden, 24 % beweglicher
Footprint. Bei AlgQ1, CBP und XylF musste jedes Mal nachgeclustert werden,
hier nicht.

Die Zerlegung ist lehrbuchmäßig: zwei Starrkörper mit 99 und 80 Resten,
intern 0,14 und 0,23 Å, also unter dem Rauschband der Serie. Die ganze
Änderung sitzt dazwischen.

#### Warum das Signal den DctB-Einwand übersteht

Das ist der eigentliche Fortschritt. Für P02911 gibt es **23 PDB-Einträge**,
darunter mehrere ligandenfreie und mehrere histidingebundene aus
*verschiedenen* Kristallen. Damit lässt sich die Varianzquelle direkt messen,
die bei DctB im Nenner fehlte:

| Vergleich | Δ | was darin steckt |
|---|---|---|
| 6MLJ A gegen 6MLJ B (beide Arg, ein Kristall) | **0,10 Å** | Rauschen *innerhalb* eines Kristalls |
| 2LAO gegen 6MLV (beide ligandenfrei) | 0,25 Å | Kristall + Mutation |
| 1LAG gegen 6MLP (beide His-gebunden) | 0,23 Å | Kristall + Mutation |
| 6MKX gegen 6MLV (beide ligandenfrei) | 0,41 Å | Kristall + Mutation |
| 2LAO gegen 6MKX (beide ligandenfrei) | **0,53 Å** | Kristall + Mutation |
| | | |
| 2LAO → 1LAG | **2,15 Å** | das Signal |
| 2LAO → 6MLP | 2,26 Å | dasselbe, anderes holo |
| 6MKX → 1LAG | 1,85 Å | dasselbe, anderes apo |

Die obere Hälfte ist das Rauschen **zwischen** Kristallen bei gleichem
Zustand: 0,25–0,53 Å. Die untere ist das Signal, über zwei unabhängige apo-
und zwei unabhängige holo-Einträge reproduziert: 1,85–2,26 Å. Faktor 4 bis 9.

Genau diese Zeile fehlte DctB. Dort waren Rauschen zwischen Kristallen
(0,67 Å) und „Signal" (0,68 Å) gleich groß, und der Nenner kam aus *einem*
Kristall und kannte die Variationsquelle gar nicht. Hier ist der Nenner aus
derselben Quelle gebildet wie der Zähler.

`null` enthält deshalb bewusst **drei ligandenfreie Ketten aus drei
verschiedenen Kristallen**, nicht aus einem. Regel 4 ist damit erfüllt (drei
Ketten), Regel 5 dem Sinn nach ebenfalls — siehe die Präzisierung in
CLAUDE.md. Das ergibt **S/N 8,4**, und anders als XylFs 74,8 oder BxlEs 178,8
misst diese Zahl etwas.

`holo` enthält zwei Ketten, Wildtyp (1LAG) und Y14A-Mutante (6MLP). Der Kern
muss damit in beiden geschlossenen Formen zusammenkommen — ein schärferes
Kriterium. Der Patch bleibt unverändert bei 16 Resten und 703 Å².

**Vorbehalte.** Der Goldstandard fehlt auch hier: keine beladene und
unbeladene Kette in derselben Elementarzelle. 6MLJ hätte zwei Ketten, trägt
aber in beiden Arginin. Und die null-Ketten sind Punktmutanten (R77A, Y14A) —
im Nenner vergrößert das die Streuung, macht die S/N-Zahl also konservativ,
aber es ist nicht dasselbe wie Wildtyp gegen Wildtyp.

Nebenbei eine Falle: der **Ligandencode ist `HIS`**, derselbe wie die
Histidinreste des Proteins. Die freie Aminosäure steht als HETATM mit OXT;
die Pipeline filtert auf `group_PDB == HETATM` und erwischt die Proteinreste
darum nicht — nachgeprüft, es sind genau die 11 Atome. Die Ketten heißen
außerdem unterschiedlich: A in 2LAO/6MKX/6MLV, **E** in 1LAG/6MLP.

### BxlE (3VXB apo / 3VXC Xylobiose)
Sauberster Patch der Serie: 12 Reste, 814 Å², mitten im 700–900-Å²-Fenster
eines Scaffold-Paratops, über drei Scharnier-Segmente (46–48, 78–81,
201/202, 265/266, 293/294), 5,6–13,3 Å vom Zucker.

**Offene Flanke:** nur zwei Ketten im gleichen Zustand, also keine
belastbare Nullverteilung — die ausgewiesene S/N von 178,8 ist bedeutungslos,
weil 3VXC A und B zwei fast identische Ketten desselben Kristalls sind und
der Nenner dadurch künstlich winzig wird. Es fehlt außerdem eine
"bindet ohne zu schalten"-Kontrolle. Nach dem DctB-Befund ist das die
wichtigste offene Frage: **Kristallform ist hier nicht ausgeschlossen.**
Nächster Schritt wäre die Suche nach weiteren BxlE-Strukturen oder nahen
Homologen mit mehreren Ketten pro Asymmetrieeinheit.

In 3VXC heißen die Proteinketten A/B, die Xylobiose sitzt aber unter den
auth-Ketten C/D. `ligandenabstand` filtert nur über comp_id, nicht über die
Kette — die Abstandsangabe misst also zum nächstgelegenen von beiden
Zuckern. Untergrenze, kein Fehler.

### XylF (3M9W apo / 3M9X Xylose offen / 3MA0 Xylose geschlossen)

#### Die DctB-Kontrolle, nachgeholt (14.12.2026)

[`config_xylf_gegenprobe.json`](config_xylf_gegenprobe.json) — Referenz
3MA0 A, holo 3MA0 B und C: drei Ketten im **gleichen Zustand** und in
**derselben Elementarzelle** gegeneinander. Kein Ligandenunterschied, kein
Kristallunterschied, also darf nichts gefunden werden.

**Ergebnis: 0 Restpaare in `composite`, 0 Reste in `shift`.** Beide Modi
geprüft, weil DctB in `shift` entgleist ist und eine Kontrolle nur im
composite-Pfad den fehleranfälligen Pfad gar nicht testet.

Dazu ein Befund aus der Starrkörper-Zerlegung: die drei Ketten zerfallen in
**einen einzigen** Starrkörper — über alle 305 gemeinsamen Reste bleibt
jeder Paarabstand unter der 1,0-Å-Toleranz. Der echte XylF-Lauf ergibt
vier Starrkörper. Zwischen gleichartigen Ketten gibt es also nicht nur kein
Epitop, sondern überhaupt keine Binnenbewegung.

Die paarweise Streuung (305 gemeinsame Reste), und daneben DctB zum
Vergleich:

| | XylF | DctB |
|---|---|---|
| gleicher Zustand, **ein Kristall** | **0,110–0,193 Å** (3 Ketten) | 0,41 Å (2 apo-Ketten) |
| gleicher Zustand, verschiedene Kristalle | 0,156 Å | 0,67 Å |
| Signal | **1,688–1,779 Å** | 0,23 Å |
| Verhältnis | **9–16** | **0,6 — Signal unter dem Rauschen** |

Das ist der Kern: bei DctB hat die Streuung *innerhalb* eines Kristalls das
Signal erschlagen. Bei XylF ist diese Streuung mit 0,11–0,19 Å sogar kleiner
als DctBs 0,41 Å, und das Signal ist 7,5-mal größer. Dass die
Zwischen-Kristall-Zahl (3M9W gegen 3M9X, 0,156 Å) mit der
Inner-Kristall-Zahl übereinstimmt, sagt zusätzlich: innerhalb dieser
Kristallform trägt die Kristallidentität nichts bei.

**Was dieser Test nicht leistet:**

1. Er misst die **holo-seitige** Streuung. Alle drei Ketten von 3MA0 tragen
   Xylose (XYP, je 10 Atome, auth A/B/C unter label D/E/F; Titel „Closed
   liganded"). Apo-seitig geht dieselbe Kontrolle bei XylF nicht: 3M9W hat
   genau **eine** Kette.
2. Die S/N-Zahl im Report (1,7) ist nicht lesbar, weil `null` und `holo`
   dieselben Ketten sind. Maßgeblich ist allein die Zahl der gefundenen
   Reste, und die ist 0.

#### Die Raumgruppen-Flanke: nicht ausgeräumt, aber unwahrscheinlich

Offen ist immer P 1 2₁ 1, geschlossen immer P 3₂ 2 1. Experimentell ist damit
nicht ausgeschlossen, dass ein Teil der 1,74 Å vom Gitterwechsel kommt. Das
ist aber kein gleichrangiger Alternativvorschlag, sondern aus drei Gründen
unwahrscheinlich. Wer nur die Selbstkritik hinschreibt, lässt den Leser das
Ergebnis verfehlen.

**Erstens, teilweise vermessen.** 3M9W gegen 3M9X, gleicher Zustand in
verschiedenen Kristallen: **0,156 Å**. Bei DctB war genau diese Größe 0,67 Å
und machte damit das ganze „Signal" aus — bei XylF ist sie ein Elftel davon.
Einschränkung, die dazugehört: beide liegen in derselben Raumgruppe
(P 1 2₁ 1, Zelle auf 0,5 Å gleich), der Wert testet also Kristall-zu-Kristall-
Streuung und keinen Gitterwechsel. Er zeigt aber, dass dieses Protein auf
Kristallunterschiede schwach reagiert.

**Zweitens, die Kausalrichtung.** Die geschlossene Form kristallisiert in
einer anderen Raumgruppe, *weil* sie eine andere Form hat: Ligand →
Konformation → Packung. Die Konfundierung ist nicht zufällig, sie ist die
**Folge** des gemessenen Effekts und nicht seine Alternative. Bei DctB lief
es andersherum — dort kam das „Signal" aus einer Kette **ohne** Liganden, und
die Packung konnte die Konformation nicht verursacht haben, weil sich die
Konformation nicht geändert hatte.

**Drittens, die Starrkörper-Zerlegung.** Ein Gitterartefakt erzeugt keine
kohärente Vier-Körper-Struktur. Der Kontrolllauf findet **einen** Starrkörper,
der echte Lauf **vier**, mit intern 0,1–0,2 Å und der gesamten Änderung
dazwischen. Das ist schwer als Packungseffekt zu erklären und der stärkste
Einzelbefund dieses Abschnitts — stärker als das Verhältnis 9–16, weil er
nicht von einer Rauschschätzung abhängt.

**Und die Beweislast.** Der Flytrap-Schluss von Typ-I- und Typ-II-PBPs ist
für mehrere Familienmitglieder in Lösung belegt — SAXS, NMR (einschließlich
PRE), FRET und DEER/PELDOR. Dass Schließen in Lösung real ist, steht für
diese Proteinklasse nicht zur Debatte; die offene Frage der Literatur ist
eine andere, nämlich ob die geschlossene Form auch **ohne** Liganden schon
gering populiert ist (PRE-NMR findet an MBP und GlnBP eine Minderheitsspezies
um 5 %, SAXS- und RDC-Daten sehen sie nicht). Diese Frage betrifft das
apo-Ensemble, nicht die Frage, ob Schließen ein Kristalleigenschaft ist. Die
Beweislast liegt also nicht bei uns, zu zeigen, dass Schließen kein
Gitterartefakt ist — sondern nur, dass sich *dieses* Protein wie seine Klasse
verhält. Das tut es.

*Belegstand:* die Literaturaussage ist über Suchauszüge abgesichert, nicht
über gelesene Volltexte, und es sind keine Zitate im Repo hinterlegt. Wer
sie in einem Bericht verwendet, muss sie selbst belegen.

Die Inventurzeile des Reports meldet `HET: XYP*30` für jede Kette — das ist
`heteroatome()`, das über die ganze Datei zählt (3 × 10 Atome), nicht pro
Kette. Hier harmlos, weil alle drei Ketten beladen sind, aber es ist genau
die Zeile, die bei DctB den leeren Kettenzustand verdeckt hat. Steht als
Punkt 3 unter den offenen Baustellen.

#### Befund
Der einzige Kandidat mit funktionierender Gegenkontrolle: **3M9X ist
xylose-gebunden, bleibt aber offen** und liegt mit 0,16 Å praktisch auf
apo-Niveau, während die geschlossenen Ketten bei 1,74–1,78 Å stehen. Damit
ist belegt, dass das Signal vom Schließen kommt und nicht vom Liganden.
Das ist das Argument, das allen anderen Kandidaten fehlt.

Ligandencode ist **XYP**, nicht XYS (die ursprüngliche Config war falsch).
`null` ist mit `holo` identisch, weil apo-seitig nur zwei Ketten existieren
(3M9W A + 3M9X A) — drei Ketten gleichen Zustands gibt es nur geschlossen.

**Der Patch ist aber nicht das, was der Report sagt.** Beim Bau der
interaktiven Seite, die jeden Patch auf Durchmesser prüft, kam heraus: die
gemeldeten 14 Reste / 800 Å² haben **32,7 Å Durchmesser** — dasselbe
Verkettungsartefakt wie bei AlgQ1 und CBP, nur war es hier zwei Serien lang
unbemerkt, weil 800 Å² genau im Paratop-Fenster liegt und deshalb niemand
nachgesehen hat. Die Zerlegung:

| `max_dist` | Gruppen | Durchmesser |
|---|---|---|
| 12–9 Å | 14 Reste, 800 Å² | 32,7 Å |
| **8 Å** | **11 Reste, 504 Å²** + `[13,15]`, `[226]` | **25,1 Å** |
| 7 Å | 4 Reste / 146 Å², 3 Reste / 135 Å² + vier Reststücke | 10,7 / 7,9 Å |

Maßgeblich ist die 8-Å-Zeile: **11 Reste, 504 Å², 25,1 Å Durchmesser**, und
die Eigenform dieses Patches ändert sich um 11,35 Å — ein echter
Konformationspatch, nur unter dem 700–900-Fenster. XylF steht damit neben
SpuD und AlgQ1: Signal und Kontrolle sind da, der Patch ist zu klein.

**Korrektur einer eigenen Fehlmessung.** Zwischenzeitlich stand hier, XylFs
Patch zerfalle in 146 und 135 Å² und sei „formgleich", also als Sensorstelle
wertlos. Das war ein Artefakt der Prüfung selbst: `build_site.py` clusterte
bei einem Durchmesser von 25,1 Å gegen eine Grenze von 25,0 Å noch eine Stufe
enger und zerlegte dadurch eine brauchbare Gruppe. Die Regel heißt „~25 Å";
eine Gruppe bei 25,1 Å ist keine verkettete. Die Grenze hat jetzt 8 %
Toleranz. Lehre: **eine Prüfschwelle, die als „ungefähr" formuliert ist,
darf nicht als harte Kante implementiert werden** — sonst erzeugt die
Gegenprüfung neue Fehlbefunde.

Zweiter Fehler derselben Runde: exponierte Kernreste, deren Gruppe unter
`patch_min` bleibt, fielen auf der Seite stillschweigend weg. Bei XylF
betraf das Rest 42, der im Report steht und mit 25,3 Å² exponiert ist. Sie
werden jetzt als offene Ringe gezeichnet und namentlich aufgeführt.

Zwei Lehren, die bleiben:
1. Ein Patch im 700–900-Fenster ist kein Gütesiegel. Regel 8 gilt besonders
   dann, wenn die Zahl gut aussieht.
2. Der DDM-Wert eines Restes ist **nicht seine Eigenbewegung**. Er misst die
   Änderung der Abstände zu allen anderen Resten. Ein stillstehender Rest
   bekommt einen hohen Wert, sobald sich etwas anderes gegen ihn dreht. Für
   die Frage, ob ein Binder zwei Zustände unterscheiden kann, zählt die
   Änderung der Abstände **innerhalb des Patches** — siehe Regel 10.

### AlgQ1 (1Y3Q apo / sechs holo) — bestbelegter echter Kandidat

**Seit dem Kristallform-Test vom 14.12.2026 der am breitesten belegte
Kandidat der Serie** — siehe den Abschnitt oben: Rauschschranke ≤ 0,26 Å
aus 21 Paaren, sechs Kristallen, zwei Zelltypen und zwei
Gitterumgebungen, gegen 2,12–2,20 Å Signal. Als einziger der Serie wurde
die Packungswirkung innerhalb eines Zustands über *verschiedene* Packung
gemessen, nicht nur über verschiedene Kristalle derselben Form.

Stärkstes und reproduzierbarstes Signal: 2,11–2,20 Å über **alle sieben**
holo-Ketten bei nur 0,09 Å Streuung, und das über vier verschiedene
Oligosaccharide von Dimer bis Tetramer. Die geschlossene Form ist
ligandenunabhängig dieselbe.

**Aber der gemeldete Patch ist kaputt:** 15 Reste / 962 Å² mit **45,7 Å
Durchmesser** (369 ↔ 435). Die Single-Linkage in `patches()` ist mit
`max_dist=12.0` fest verdrahtet und kettet über ein 490-Reste-Protein zwei
getrennte Gruppen zusammen. Bei 10 Å fällt es in zwei Teile:

- **Kern 279, 280, 369, 370, 371, 372, 376** — 517 Å², hält bis 6 Å
  Verkettung, 7,8–15,3 Å vom Zucker, 23 % beweglich. Qualitativ der beste
  Scharnier-Kontakt der Serie, kompakt bei **15,7 Å** Durchmesser und mit
  **Eigenform-Änderung 10,4 Å** (Regel 10 klar bestanden).

  **„Zu klein“ war das falsche Fenster — entschieden am 14.12.2026.** Die
  700–900 Å² sind, was ein Scaffold-Paratop insgesamt *bedeckt*; daraus
  folgt keine Untergrenze für die Fläche, die ihre Form ändern muss.
  Maßgeblich ist die bewegliche Fläche, und **~500 Å² genügen** — sie
  passen mit Rand in ein Paratop. AlgQ1s 517 Å² erfüllen das Kriterium
  damit; der Patch ist kein Mangel mehr. Dasselbe gilt für XylF (504 Å²).
  Siehe die Größenordnungen-Tabelle in CLAUDE.md.
- Gruppe 20, 22, 75, 78, 208, 252, 435, 439 — 445 Å², 12 % beweglich, bis
  28 Å Ligandenabstand. Peripher, würde ich fallen lassen.

Ligandencodes sind gemischt (BEM/LGU/MAV/MAW). `ligand` ist auf BEM gesetzt,
weil es in fünf der sechs holo-Strukturen vorkommt; 3VLV hat es nicht.

### SpuD (3TTK apo / 3TTM Putrescin)
Der einzige Kandidat mit echter **apo-seitiger** Nullverteilung: 3TTK hat
drei Ketten, und deren interne Streuung (0,28–0,33 Å) ist die ehrlichste
Rauschzahl der Serie. Gegen 1,95–1,96 Å holo ergibt das S/N 11,0 — klein
aussehend, aber besser begründet als XylFs 74,8 oder BxlEs 178,8.

Patch mit 441 Å² unter dem Paratop-Fenster. Verworfen wurden Reste, die
geometrisch mitten im Patch liegen: 35 (18,1 Å²), 62 (13,7), 181 (10,9),
244 (10,7), 223 (7,7). `sasa_min` auf ~10 würde ihn vergrößern — nicht
getestet.

### CBP (1ZTY apo / 1ZU0 Chitobiose; 4GF8+4GFR sind Neuverfeinerungen)

Chitin-Oligosaccharid-Bindeprotein aus *Vibrio cholerae*, 528 Reste.
Stärkstes Signal der ganzen Serie: **2,97 Å** mittlere DDM-Änderung, einzelne
Restpaare kommen um bis zu **23,8 Å** zusammen. Das liegt deutlich über dem
1,4–2,2-Å-Fenster der anderen Treffer.

**Das Signal ist mechanistisch plausibel,** nicht bloß groß: die Struktur
zerfällt in drei intern starre Körper, und die ganze Änderung sitzt zwischen
ihnen.

| Körper | Reste | intern mittel | intern max |
|---|---|---|---|
| Lappen 1 (1–244) | 244 | **0,25 Å** | 2,34 |
| Lappen 2 (251–487) | 237 | **0,22 Å** | 5,73 |
| Scharnier (245–250) | 6 | 0,05 Å | 0,24 |
| C-Fortsatz (488–528) | 41 | 0,15 Å | 0,86 |
| beide Lappen zusammen | 481 | **3,13 Å** | 23,75 |

Jeder Starrkörper liegt intern bei 0,15–0,25 Å, also *unter* dem
0,2–0,5-Å-Rauschband der Serie, während zwischen den Lappen 3,13 Å liegen.

Die Lappengrenze ist dabei wichtig: mit dem groben Schnitt bei 250 kommen
0,49 und 1,23 Å heraus, und die internen Maxima springen auf 16,4 bzw.
15,0 Å. Das ist kein Beweis gegen die Starrheit, sondern eine falsch
gesetzte Grenze — die Ausreißer sitzen bei 153↔250 und 391↔527, also an den
Rändern. 245–250 ist das Scharnier selbst, 488–528 ein separater,
intern starrer C-Fortsatz. Beide herausgenommen, sind die Lappen sauber. Das ist das Profil einer echten
Venusfliegenfalle und nicht das eines Kristallunterschieds, der sich
gleichmäßig über das ganze Molekül legen würde.

**Der vorgeschlagene Aufbau trägt aber nicht.** Die Idee war, 1ZTY/1ZU0 und
4GF8/4GFR als zwei *unabhängige* apo/holo-Paare zu nehmen und damit endlich
`null` und `holo` zu trennen. 4GF8 und 4GFR sind jedoch keine zweiten
Kristalle, sondern **Neuverfeinerungen derselben beiden Datensätze**:

| | 1ZTY | 4GF8 | 1ZU0 | 4GFR |
|---|---|---|---|---|
| Raumgruppe | P 3₂ 2 1 | P 3₂ 2 1 | P 2₁2₁2₁ | P 2₁2₁2₁ |
| Zelle a | 92,813 | 92,791 | 60,484 | 60,469 |
| Messdatum | 2004-03-23 | ? | 2004-07-31 | **2004-07-31** |
| Deponiert | 2005 | 2012 | 2005 | 2012 |

Die DDM-Abstände bestätigen es: **1ZTY gegen 4GF8 sind 0,042 Å, 1ZU0 gegen
4GFR 0,013 Å** — eine Größenordnung unter jedem Kettenrauschen der Serie
(0,2–0,5 Å). Das sind dieselben Koordinaten, nur neu verfeinert.

Hätte man 4GF8 als `null` gegen 1ZU0 als `holo` gesetzt, wäre genau der
DctB-Fehler wieder passiert, sogar verschärft: der Nenner hätte das Rauschen
einer Neuverfeinerung gemessen (praktisch null), der Zähler den Unterschied
zwischen zwei Kristallen. Die S/N-Zahl wäre beliebig groß geworden und hätte
nichts bedeutet. Die Config führt die beiden deshalb nur als
Reproduzierbarkeitsprobe und **nicht** in `null`.

Damit bleibt: je ein Kristall pro Zustand, eine Proteinkette pro Datei, keine
unbeladene Kette daneben. Nach Regel 4 gibt es keine Nullverteilung, also
auch keine S/N-Zahl — das Skript gibt bewusst keine aus. `shift` ist hier
sinnlos, gerechnet wurde `composite`.

**Patch:** Das Skript meldet 34 Reste / 2089 Å² bei **42,2 Å Durchmesser** —
das AlgQ1-Artefakt, nur schlimmer. Erst bei `max_dist=7` fällt es in echte
Patches:

- **10, 11, 12, 201, 202, 204, 205, 360, 362, 363, 389, 390, 391, 394** —
  14 Reste, **860 Å²**, 22,2 Å Durchmesser, 25 % beweglicher Footprint,
  3,6–12,2 Å vom Zucker. Mitten im Paratop-Fenster und am Liganden. Der
  beste Patch der Serie, besser als BxlEs 814 Å².
- 96, 97, 98, 101, 102, 426–434 — 13 Reste, 805 Å², 17,1 Å, 27 % beweglich,
  aber 8,7–22,9 Å vom Zucker. Ebenfalls brauchbar, nur weiter weg.
- 22, 23, 24 — 209 Å², zu klein.

Dass **zwei** Patches unabhängig im Paratop-Fenster landen, hat kein anderer
Kandidat geschafft.

Nebenbei: die Chitobiose sitzt in 1ZU0 und 4GFR unter der auth-Kette B, die
keine Cα-Atome hat (verzweigte Entität). Dieselbe Konstellation wie bei
BxlE — `ligandenabstand` filtert nur über comp_id und findet sie trotzdem.

**Urteil:** das aussichtsreichste Signal der Serie, mit dem besten Patch und
einem mechanistisch stimmigen Profil — aber **strukturell dieselbe
unbewiesene Lage wie BxlE:** apo und holo aus verschiedenen Kristallen, keine
Kontrolle. Dass die Lappen intern starr bleiben, ist ein starkes Indiz gegen
ein Kristallartefakt, jedoch kein Beweis. Nötig wäre eine CBP-Struktur mit
beladener und unbeladener Kette in derselben Elementarzelle oder eine
ligandengebundene offene Form nach dem Muster von XylFs 3M9X.

### CmpA (2I49 apo / 2I48 Carbonat / 2I4B+2I4C Bicarbonat) — verworfen
Kein Signal: 0,11–0,24 Å, eine Größenordnung unter den anderen. Das
apo-interne Rauschen bei SpuD war mit 0,28–0,33 Å *größer* als das
angebliche Bicarbonat-Signal hier.

Die gehoffte Carbonat-Gegenkontrolle trägt nicht — nicht weil Carbonat
schaltet, sondern weil nichts schaltet (Carbonat 0,09 Å, nicht von
Bicarbonat unterscheidbar). Eine Kontrolle braucht ein Signal, gegen das
sie kontrolliert.

Jede der vier Strukturen hat genau eine Kette, also keine Nullverteilung
möglich; die ausgewiesene S/N von 1,9 ist nicht lesbar.

Kriterien lockern wäre hier falsch: bei 0,44 Å Maximalabweichung holt man
nur Kristallkontakt-Rauschen herein.

### DctB (3E4Q apo / 3E4O Succinat / 3E4P+2ZBB Malonat) — verworfen

**Der wichtigste methodische Befund der ganzen Serie.** Wer wissen will,
warum DctB gescheitert ist, findet hier die vollständige Antwort — der Fehler
ist nicht DctB-spezifisch, er lauert in jedem Lauf.

Auf den ersten Blick sah DctB nach einem guten Kandidaten aus: 0,68 Å
mittlere DDM-Änderung gegen apo, 16 Reste mit z-Werten bis 47,6, ein Patch
von 759 Å² mit 36 % beweglichem Footprint-Anteil. Alles davon ist Artefakt.

#### Die stille Annahme

Die Pipeline fragt nicht „ändert der Ligand die Form", sondern nur
„unterscheiden sich diese beiden Dateien". Dass der Ligand der Grund für den
Unterschied ist, ist eine Annahme des Studiendesigns, keine Erkenntnis des
Skripts. Zwei Kristalle unterscheiden sich aber auch durch Packung,
Auflösung, Temperatur und Puffer — und bei 3E4O zusätzlich dadurch, dass es
ein Selenomethionin-Kristall ist, also ein chemisch leicht anderes Protein.

Referenz war 3E4Q (apo), holo war 3E4O (Succinat). Zwei verschiedene
Kristalle. Die gemessenen 0,68 Å sind damit „Succinat **plus** alles, wodurch
sich 3E4O von 3E4Q unterscheidet", und die Pipeline kann beide Anteile nicht
trennen.

#### Warum klar ist, dass nur der zweite Anteil übrig bleibt

3E4O hat zwei Ketten in derselben Elementarzelle, und das Succinat sitzt
**nur in Kette A**. Kette B ist leer. Gleicher Kristall, gleicher Puffer,
gleiche Messung, gleiches SeMet-Protein — der einzige Unterschied zwischen A
und B ist der Ligand:

| Vergleich | Unterschied | was darin steckt |
|---|---|---|
| 3E4O **A** gegen 3E4O **B** | **0,23 Å** | nur Succinat |
| 3E4O A gegen 3E4Q A | 0,68 Å | Succinat + Kristall |
| 3E4O **B** gegen 3E4Q A | **0,67 Å** | **nur Kristall** (B hat kein Succinat) |

Die letzte Zeile ist der Beweis: die *unbeladene* Kette weicht von apo
genauso stark ab wie die beladene. 0,67 der 0,68 Å sind Kristall. Für den
Liganden bleiben 0,23 Å — weniger als die 0,41 Å, um die sich die zwei
apo-Ketten von 3E4Q voneinander unterscheiden. Also weniger als das Rauschen.

Zum Vergleich das Rauschen gleichartiger Ketten:

    2ZBB A–D untereinander (alle Malonat, ein Kristall):  0,34–0,48 Å
    3E4Q A gegen B (beide apo):                                0,41 Å
    3E4O A gegen B (mit/ohne Succinat):                        0,23 Å  <-- kleinster Wert der Tabelle

#### Warum die Statistik es nicht gefangen hat

Das ist der eigentliche Fehler. Die Nullverteilung kam aus 2ZBB, dessen vier
Ketten alle im *selben* Kristall liegen. Ihre Streuung misst also **Rauschen
innerhalb eines Kristalls**. Das Signal war aber ein Unterschied **zwischen
zwei Kristallen**. Der Zähler enthielt damit eine Variationsquelle, die im
Nenner überhaupt nicht vorkam.

Daher die absurden z-Werte bis 47,6. Die bedeuten nicht „starkes Signal",
sondern „diese Art von Unterschied kennt meine Rauschschätzung nicht".

#### Der Blindtest

Setzt man die **unbeladene** Kette 3E4O B als `holo` ein, findet derselbe
Test **19 Reste mit z bis 48,8** — also mehr als die beladene Kette A mit 16
Resten und z bis 47,6, und weitgehend an denselben Positionen (119, 141,
245–257).

Ein Test, der an einer Kette *ohne* Liganden ein stärkeres „Ligandensignal"
findet als an der Kette *mit* Liganden, misst den Liganden nicht.

Alle drei Läufe sind als Config abgelegt und nachrechenbar:

| Config | `holo` | Ergebnis |
|---|---|---|
| [`config_dctb.json`](config_dctb.json) | 3E4O A (Succinat) | 16 Reste, z bis 47,6 |
| [`config_dctb_blindtest.json`](config_dctb_blindtest.json) | 3E4O B (**leer**) | 19 Reste, z bis 48,8 |
| [`config_dctb_gegenprobe.json`](config_dctb_gegenprobe.json) | 3E4O A, Referenz 3E4O B | **0 Reste** |

Die dritte Zeile ist die saubere Messung: beladen gegen unbeladen im selben
Kristall, kein einziger Rest übersteht die Kriterien. Reports in
[`runs/miss/`](runs/miss/).

#### Die zwei Fehler, die sich gegenseitig verdeckt haben

1. Die ursprüngliche Config führte `3e4o B` in `holo` — eine Kette ohne
   Succinat. Das kam aus den AHoJ-Dateinamen
   (`cndt_3e4oB_aligned_to_3e4pA.cif.gz` sagt nichts über den
   Ligandeninhalt), und die Inventurzeile deckte es, weil `heteroatome()` die
   HETATM über die **ganze Datei** zählt statt pro Kette. Es stand `SIN*16`
   neben beiden Ketten, obwohl das Succinat nur in einer sitzt.
2. `null` kam aus einem anderen Kristall als `holo`.

Erst der zweite Fehler macht den ersten tödlich: bei einer Nullverteilung aus
demselben Kristall wäre die leere Kette aufgefallen.

Nebenbei: 3E4O ist ein SeMet-Kristall, die vier MSE pro Kette stehen als
HETATM und fallen aus der Cα-Liste (250 statt 254 Reste). Vier Positionen
sind für diesen Kandidaten blind.

#### Konsequenz für alle anderen Kandidaten

Eine Nullverteilung aus einem anderen Kristall misst den Kristallunterschied
mit. Belastbar ist nur eine Kontrolle innerhalb derselben Asymmetrieeinheit —
so wie 3E4O sie liefert, und so wie sie **BxlE und SpuD fehlt**.

Die Goldstandard-Kontrolle ist beladene und unbeladene Kette in derselben
Elementarzelle. Zweitbeste Variante ist XylFs 3M9X: Ligand gebunden, aber
Konformation offen — bleibt das ohne Signal, kommt das Signal der
geschlossenen Form vom Schließen.

**BxlE, der bisher beste Treffer, hat strukturell dieselbe Konstellation wie
DctB:** beide holo-Ketten aus einem Kristall, apo aus einem anderen, keine
unbeladene Kette daneben. Dass BxlE mit 1,45 Å sechsmal stärker ausschlägt
als DctBs 0,23 Å spricht dafür, dass dort echtes Signal ist. Bewiesen ist es
nicht.

## Selbsttest

`python selbsttest.py` prüft neun Configs gegen die Zahlen, die in diesem
Dokument stehen — drei davon Kontrollen, die 0 liefern müssen. Nach jeder
Änderung an der Pipeline laufen lassen. Schlägt etwas fehl, laufen Ergebnis
und NOTES.md auseinander; welches von beiden falsch ist, entscheidet der
Mensch.

Für `config_dctb.json` und `config_dctb_blindtest.json` steht dort **keine**
Erwartung. Ihre Ergebnisse (16 Reste mit z bis 47,6 bzw. 19 Reste mit z bis
48,8) sind die widerlegten Artefakte aus dem DctB-Abschnitt. Ein Test, der
sie erzwingt, würde die Pipeline auf einen Fehler festnageln, der im selben
Repo als Fehler dokumentiert ist. Getestet wird die Gegenprobe, die denselben
Kristall sauber vergleicht und 0 liefern muss.

## Sieblauf (14./15.12.2026) — 165 Kandidaten maschinell vorsortiert

Eine zweite Werkzeugkette, entstanden auf Claude Desktop:
`warteschlange.py` → `suche.py` → `triage.py` → `config_bauen.py` →
`durchlauf.py` → `pruefung.py` → `morgen.py`. Sie sammelt zu einer
UniProt-ID oder einer ganzen Faltungsfamilie alle PDB-Einträge, stuft die
verfügbaren Kontrollen ein, schreibt einen Config-**Vorschlag** und rechnet
ihn durch. Stand jetzt: 165 Kandidaten, 805 geladene Strukturen, Reports in
[`runs/sieb/`](runs/sieb/), Tabellen in `kandidaten/morgen.md` (alle) und
`kandidaten/geprueft.md` (die im Band, nach Regel 8 und 10 nachgerechnet).

**Ein Befund ist davon nichts.** Den Vorschlägen fehlt, was Regel 2 und
Regel 9 verlangen: niemand hat die Dateien inventarisiert, niemand hat den
Steckbrief belegt, und ob eine beladene Struktur geschlossen ist, rät das
Skript aus dem Eintragstitel. Wer einen Kandidaten behält, baut die Config
von Hand neu. Deshalb liegen die Reports nicht in `miss/`: dort steht, was
geprüft und verworfen wurde.

### Drei Fehlerklassen, die das Sieb erfunden hat

Geeicht wurde an der eigenen Serie — und genau daran sind sie aufgefallen.

**1. „Nicht der häufigste Ligandencode" galt als „unbeladen".**
`config_bauen.py` verglich den Kettenliganden mit *einem* Hauptcode; was
etwas anderes trug, landete als frei im Nenner. Zwei Spielarten, beide
tödlich:

- Die Oligolänge steckt im Code. AlgQ1s Hauptligand wurde `BEM*2`, also
  galten `BEM`, `BEM*3` und `LGU*25` als frei — das geschlossene 3A09 wurde
  Referenz, der echte apo-Eintrag 1Y3Q landete in `holo`.
- Mehrfachspezifität. LAO bindet Lysin, Arginin **und** Histidin; mit ARG
  als Hauptligand standen die LYS- und HIS-beladenen Ketten im Nenner, eine
  davon als Referenz.

Beide Kandidaten fielen damit durch ihr eigenes Sieb — AlgQ1 mit S/N 0,2 und
Patch 0, LAO mit S/N 0,2 und Patch 0. Nach der Reparatur (drei Töpfe:
beladen / anders beladen / frei; anders beladen geht nie nach `null`)
liefert AlgQ1 2,20 Å bei **S/N 67,4** gegen 68,2 der Handfassung, und LAO
16 Reste / 710 Å² gegen 703 der Handfassung. Das ist die Eichung.

**2. „Signal" war die größte Abweichung irgendeiner Kette.**
`durchlauf.report_lesen` nahm das Maximum über die ganze DDM-Rangfolge, auch
über Ketten in `null`. So kamen 7,10 Å bei LAO heraus (ein
144-Reste-Fragment), 12,90 Å bei Q63226 (ein Fusionskonstrukt) und 3,95 Å
bei H7BRJ8 (eine freie Kette in einem anderen Zustand), während die
beladenen Ketten bei 2,2 bzw. 1,15 Å standen. Nach der Korrektur ließen sich
alle 165 Signale aus den vorhandenen Reports neu lesen: **18 waren zu hoch**,
keines zu niedrig.

**3. Ketten, die untereinander nicht vergleichbar sind.**
Die Pipeline rechnet über die *gemeinsamen* Reste — eine Kette, die aus der
Reihe fällt, schneidet sie für alle anderen mit weg. Drei Formen:

- **Verkürzte Konstrukte.** LAOs 6XKS hat 145 von 238 Resten und drückte die
  gemeinsamen Reste von 236 auf 144.
- **Fusionen.** Q63226s 5L2E hat 688 statt 265 Resten. Bei MBP sind die
  Fusionen sogar in der Mehrheit — der Median der Konstruktlängen liegt bei
  464, und wer dagegen prüft, sortiert das Protein aus statt der Ausreißer.
  Maßgeblich ist die Länge, die sich **wiederholt**; die UniProt-Länge ist
  die **Obergrenze**, nicht der Anker. Als Anker wäre sie der größere
  Fehler: die Glutamatrezeptoren der Serie sind durchweg als isolierte
  Ligandenbindedomäne kristallisiert (P19493: 257 von 902 Resten), DctBs
  2ZBB ist die Sensordomäne (305 von 621) — gegen die volle Länge geprüft
  wären das lauter „Fragmente".
- **Nummerierungsversatz.** MBPs `1ez9 B` ist mit 1001–1370 durchnummeriert,
  Lactoferrins `1cb6 A` mit 1001–1691, und Q9CES5 hat zwei Konventionen
  nebeneinander (29–251 und 253–484). Der gemeinsame Restbereich ist dann
  leer, der Lauf bricht ab. **Noch nicht behoben.**

Was nach allen drei Korrekturen übrig blieb: von den zwölf Configs, die
vorher „Signale" zwischen 6 und 15 Å meldeten, liegen zehn jetzt unter 1 Å,
und Patchgrößen von 95 bis 116 Resten sind verschwunden — das war nie ein
Patch, sondern der halbe Kristall.

### Was das Sieb an Kandidaten ausgeworfen hat

Alles ungeprüft, alles mit demselben Vorbehalt. Nach Regel 8 und 10
nachgerechnet und über 500 Å²:

| UniProt | Analyt laut Config | Signal | S/N | Patch | Ligandabstand | Vorbehalt |
|---|---|---|---|---|---|---|
| D1AWE0 | GCD, Uronat-Oligos | 2,86 Å | 2,0 | 534 Å², 14,7 Å | — | `null` falsch bestückt, siehe unten |
| P02787 | **NAG** | 2,71 Å | 12,1 | 990 Å², 23,3 Å | **58–72 Å** | Ligand ist das N-Glykan, nicht der Analyt |
| Q63226 | DSN, D-Serin | 1,48 Å | 5,0 | 591 Å², 20,6 Å | 7,8–13,2 Å | Rezeptor-LBD, nur 2 Kontrollketten |
| A0ABM6N567 | PHE, Aminosäuren | 2,11 Å | 26,4 | 613 Å², 18,4 Å | **22–28 Å** | Patch liegt nicht an der Bindestelle |
| Q8TTZ5 | MOO, Molybdat/Wolframat | 2,00 Å | 36,7 | 650 Å², 26,5 Å | 4,4–15,6 Å | nur 2 Kontrollketten, S/N nach Regel 4 nicht lesbar |
| P0AEQ3 | GLN, Glutamin | 2,32 Å | 5,0 | 561 Å², 24,6 Å | 3,9–11,1 Å | GlnBP, Klassiker — Sensor prüfen |

**Der Ligandabstand ist die billigste Gegenprobe der Tabelle**, und zwei
Zeilen fallen durch. P02787 ist Serotransferrin, dessen Scharnier echt und
lehrbuchbekannt ist — nur hat `haupt_ligand` als Ligand **NAG** gezählt, das
angehängte N-Glykan, und der Patch liegt 58–72 Å davon entfernt. Die Zeile
belegt also keinen Eisensensor, sie belegt nur, dass sich zwei
Transferrin-Einträge unterscheiden. Bei A0ABM6N567 sitzt der Patch 22–28 Å
von der gebundenen Aminosäure — als Sensorstelle erst einmal wertlos, bis
jemand nachsieht, welche Ligandenkopie das Skript erwischt hat. Die Zahl
fehlt dagegen zu Recht, wo die Referenz echt apo ist (D1AWE0): dort gibt es
im Referenzeintrag keinen Liganden, zu dem sich ein Abstand messen ließe.

**D1AWE0 ist der interessanteste Fund der Serie** und besser bestückt als
AlgQ1: 6 Einträge, 4 Kristallformen, und als einziger ein **apo-Paar in
einer Elementarzelle** (5GX8 A↔B = 0,11 Å, der Goldstandard aus Regel 6).
Signal 2,45–2,86 Å, 37 schließende Restpaare, Patch 9 Reste / 534 Å² bei
14,7 Å Durchmesser — der erste Kandidat, dessen Fläche ohne Neuclustern
gilt. Sein `null` ist allerdings falsch bestückt: 5GX6 (ASG\*2) und 5XS8
(8EX\*2) tragen *andere* Oligos und sind geschlossen (DDM 2,73–2,79), die
gehören nach `holo`. Richtig gebaut hat er fünf geschlossene Datensätze in
zwei Raumgruppen — also die Spannweite, aus der bei AlgQ1 die 0,26-Å-Schranke
kam. **Das ist die nächste Handrechnung.**

### Nebenbefund: CBP hat doch einen Nenner, vielleicht

> **Erledigt am 15.12.2026** — siehe „Korrektur" weiter unten. Die
> Accession-Prüfung greift jetzt nur noch bei Einträgen mit mehreren
> Polymer-Einheiten; 8I5J und 8I5K sind zurück.

`suche.py` sucht zusätzlich über die Sequenz und findet zu Q9KUA3 **sechs**
Einträge statt der vier aus dem Kristallform-Test: **8I5J** (P2₁, 1,60 Å) und
**8I5K** (C2, 1,22 Å) sind nicht als `UNP` Q9KUA3 geführt. Genau das, was CBP
gefehlt hat — ein Nenner und eine zweite Gitterumgebung — könnte dort liegen.
Geladen sind sie nicht: die Accession-Prüfung in `triage.ketten_zustand`
wirft sie weg, in der Inventur stehen sie mit `Ketten: {}`.

### Korrektur 15.12.2026 — die Gold-Einstufungen waren großenteils falsch

`triage.ketten_zustand` hat **Ligandenketten als Proteinketten gezählt**.
In mmCIF bekommt ein Oligosaccharid fast immer eine eigene
`auth_asym_id`: 1ZU0 hat genau *eine* Polymerkette A, die NAG sitzt als
branched entity auf Kennung B. Die Triage las daraus „Kette B beladen,
Kette A leer" — also den Goldstandard aus Regel 6, beladen und unbeladen
in einer Elementarzelle. Den gab es dort nie.

Wirkung auf den Sieblauf: **Gold fällt von 66 auf 20 Kandidaten.**

| Kandidat | vorher | jetzt |
|---|---|---|
| AlgQ1 (Q9KWT6) | Gold | Mittel |
| CBP (Q9KUA3) | Gold | Mittel |
| D1AWE0 | Gold | Mittel |
| BxlE (Q76BU9) | Gold | **Schwach** |
| DctB (P13633) | Gold | **Gold** |

**Zwei Aussagen sind damit zurückgenommen:** dass AlgQ1 sechs
Gold-Kontrollen habe, und dass BxlE deswegen über XylF stehe. BxlE steht
jetzt darunter. XylF, LAO, SpuD, CmpA und Q5F9M1 sind unverändert Stark
— sie waren nie auf eine Ligandenkette gestützt.

**Dass DctB als einziger handgeprüfter Kandidat Gold behält, ist die
Gegenprobe:** 3E4O trägt die beladene Kette A und die leere Kette B
wirklich als Polymerketten. Der eine Fall, den jemand von Hand
nachgerechnet hat, bestätigt die reparierte Zählung.

Die Lehre ist dieselbe wie bei Regel 3, eine Ebene tiefer: **Beladung
pro Kette zu bestimmen genügt nicht, man muss auch wissen, was eine
Kette ist.** Eine Kennung in der Metadatenabfrage ist nicht automatisch
ein Protein.

**Begleitender Fund: CBP hat den Nenner jetzt wirklich.** Die
Accession-Prüfung, die gegen Komplexe eingebaut wurde (2I58: Kette A,B
das eine Protein, C,D das andere), hat zugleich die beiden Einträge
weggeworfen, die der Nebenbefund oben vermisst. 8I5J ist als UniProt
A0A085SLP2 geführt, nicht als Q9KUA3. Die Prüfung greift deshalb jetzt
nur noch, wenn der Eintrag **mehrere** Polymer-Einheiten hat; bei einem
einzigen Protein ist die Zuordnung ohnehin eindeutig. Damit kommen
zurück:

* **8I5J** (P2₁, 1,60 Å) — **zwei ligandenfreie Ketten in einem
  Kristall**
* **8I5K** (C2, 1,22 Å) — beladen

CBP hat damit drei ligandenfreie Datensätze in zwei Raumgruppen plus ein
apo-Paar in einer Zelle. Ob das trägt, ist nachzurechnen.

## Die zehn abgebrochenen Siebläufe (18.12.2026)

Zehn der 190 Configs haben nie eine Zahl geliefert, alle mit „kein
gemeinsamer Restbereich". Die Pipeline rechnet über die **gemeinsamen**
Reste; fällt eine einzige Kette aus der Nummerierung, ist der Schnitt leer
und der ganze Lauf weg. Dafür gibt es jetzt
[`nummerierung.py`](nummerierung.py), das jede Kette über die **Restnamen**
gegen die häufigste Nummerierung belegt und den Versatz als Feld
`"versatz"` in die Config schreibt; `r1_pipeline` und `build_site` wenden
ihn an und nennen ihn in der Inventur.

### Der gefährlichste Fall war nicht der, der abbricht

Beim Suchen fiel ein zweiter Versatz auf, der **nicht** abbricht: MBPs
`8c8f A` steht auf 2–371, sieben andere Ketten auf 1–370 — dieselbe
Sequenz, um einen Rest weitergezählt (370 von 370 Restnamen stimmen bei
−1, 19 von 369 bei 0). Diese Kette war die **Referenz** der Config. Die
Pipeline paart über die Restnummer, hätte also Rest *i* der einen gegen
Rest *i−1* der anderen gestellt. Benachbarte Cα liegen 3,8 Å auseinander:
das ergibt eine diffuse Erhöhung über die ganze Matrix — eine Zahl, die
nach Signal aussieht und keines ist. Ein leerer Schnitt fällt auf, ein um
eins verschobener nicht.

Gefunden wurden solche Versätze außer bei MBP auch bei Lactoferrin
(`2bjj X`, `7jrd B`, je −1) und P42264 (`4e0w A`, `8bsu A`, je −2).

Zwei Regeln dazu, beide aus Fehlversuchen dieses Tages:

* **Der Anker ist die häufigste Nummerierung, nicht die längste Kette.**
  Mit der längsten wäre es MBPs `1jvx A` gewesen — und die Prüfung hätte
  die 16 richtigen Ketten für verschoben erklärt und die eine falsche für
  richtig.
* **Ein Versatz ist nur ein Vielfaches von 1000 oder ein kleiner Wert.**
  Ohne diese Schranke fand die Suche für P42260 einen Versatz von −427,
  der die Ligandenbindedomäne (432–799) auf die N-terminale Domäne
  (4–253) schob und dabei 88 % Restnamen traf. Genug für jede Schwelle,
  und trotzdem Unsinn: getrennte Domänen unter einer Accession gehören
  nicht verschoben, sondern in zwei Configs.

### Was die zehn ergeben haben

| | Signal | S/N | Reste | Fläche | Ø | Ligandabstand | |
|---|---|---|---|---|---|---|---|
| **Q9CES5** | 1,86 Å | 25,2 | 11 | 491 Å² | 24,4 Å | 6,2–10,9 Å | **brauchbar, Gold** |
| **P19491** | 1,77 Å | 5,3 | 8 | 479 Å² | 16,2 Å | 5,4–11,5 Å | **brauchbar, Gold** |
| P02788 | 2,77 Å | 1,8 | 16 | 906 Å² | 26,0 Å | 25,8–39,3 Å | Patch nicht an der Bindestelle |
| P0AEX9 (MBP) | 2,08 Å | 14,7 | 0 | — | — | — | kein Patch |
| Q00959 | 1,09 Å | 2,2 | 0 | — | — | — | unter dem Band |
| P0ACQ4 | 0,81 Å | 1,4 | 8 | 535 Å² | 25,0 Å | — | unter dem Band |
| P42264 | 0,41 Å | 1,5 | 0 | — | — | — | Rauschen |
| P42260 | 0,29 Å | 2,9 | 0 | — | — | — | Rauschen |
| Q5SK82 | 0,15 Å | 2,2 | 0 | — | — | — | Rauschen |
| Q837S0 | — | — | — | — | — | — | nicht zu retten: 2 Ketten, eine unvereinbar |

**MBP ist das lehrreichste Ergebnis.** Das meistkristallisierte
Substratbindeprotein überhaupt (über 470 Ketten in der Accession, 19 nach
der Längen- und Nummerierungsprüfung), Lehrbuchbeispiel der
Venusfliegenfalle: 2,08 Å Signal bei S/N 14,7 — und **kein Patch**. Die
Bewegung ist da und sauber gemessen, aber keine zusammenhängende
exponierte Fläche ändert dabei ihre eigene Form. Ein großes Signal ist
eben keine Sensorstelle.

## Vier Fehler im Sieb, die am 18.12.2026 aufgefallen sind

Alle vier beim Nacharbeiten der zehn gefunden, alle vier mit Wirkung auf
schon gemeldete Zahlen.

**1. Ein Puffer als Analyt.** `triage.PUFFER` führte PEG, PGE, 1PE und
P6G — aber nicht `PG4` (Tetraethylenglykol), nicht `XPE`, `7PE`, `P33`,
`ETE`, `PE4`, `PE5`, `PG0`, und nicht `TLA` (die L-Weinsäure zum schon
gelisteten D-Isomer TAR). Acht Configs waren dadurch nach einem
Kryoschutzmittel sortiert. Die Codes sind **nicht geraten**, sondern über
`_chem_comp.name` aus den Dateien belegt (Regel 2). Folgen:

* **Q9CES5** war als Analyt „TETRAETHYLENE GLYCOL" geführt. Richtig ist
  Glutamin — und das Protein bindet Gln, Asn **und** Arg, also derselbe
  Mehrfachspezifitätsfall wie LAO. Nach dem Neubau: S/N 25,2 statt 16,6.
* **P0AEY0** fiel von 3,23 Å / S/N 25,0 / 536 Å² auf 1,74 Å / S/N 14,4 /
  170 Å². Die „stärkste Nennerzahl des Stapels" war nach einem Glykol
  sortiert.
* **O83923, Q2YP76, Q5SI12** haben gar keinen Nicht-Puffer-Liganden. Ihre
  Vorschläge sind zurückgezogen, die Zeilen in `ergebnisse.tsv` tragen den
  Grund.

**2. Der Prüf-Cache hing am falschen Zeitstempel.** `pruefung.py` schrieb
die Tabelle nach jedem Kandidaten neu und verglich *in derselben
Schleife* gegen deren Alter. Ab dem zweiten Kandidaten war damit alles
„aktuell": **pro Lauf wurde genau ein Kandidat neu geprüft**, der Rest
blieb auf dem Urteil stehen, das beim ersten Einfügen galt — auch nachdem
die Configs neu gebaut worden waren. Ein vollständiger Neulauf bewegt 15
Urteile, neun davon nach „KEIN PATCH" (P02787, P02789, P08397, P0AEY0,
P19493, Q63226, Q8NP91, O75787, Q9WXN8). Der Cache hängt jetzt auch am
Alter von `pruefung.py` und `build_site.py`: ändert sich eine Schwelle,
wird neu geurteilt.

**3. Der Ligandabstand verglich zwei Kristalle.** Die Ligandenatome kamen
aus der ersten holo-Kette, die Cα aber aus einer anderen Datei — ohne
Superposition. Bei Q9CES5 ergab das 80–91 Å, mehr als das Protein breit
ist, während das Glutamin tatsächlich 3,0 Å von einem Cα seiner eigenen
Kette sitzt. Jetzt kommen beide aus derselben Kette, und zwar aus einer,
die den Liganden auch **trägt** (bei Mehrfachspezifität ist das nicht die
erste). **D1AWE0** bekommt dadurch zum ersten Mal einen Abstand: 7,0–16,4 Å,
der Patch sitzt also an der Bindestelle.

**4. Die Flächenschwelle war eine harte Kante.** CLAUDE.md und
`pruefung.py` schreiben beide „~500 Å²", der Code prüfte gegen exakt
500,0 — und verwarf Q9CES5 mit 491 Å² und P19491 mit 479 Å². Das ist
Regel 11 wörtlich: derselbe Fehler wie XylFs Patch bei 25,1 statt 25,0 Å.
Jetzt dieselben 8 % Toleranz wie beim Durchmesser, und der knappe Fall
bleibt als „knapp unter 500" in der Begründung sichtbar.

## Die zwölf UNBRAUCHBAR mit zwei Einträgen (18.12.2026)

**Die Annahme war falsch.** Diese zwölf sind nicht wegen der Eintragszahl
verworfen — `triage.einstufung` setzt UNBRAUCHBAR bei `if not liganden`,
also wenn **gar kein** Nicht-Puffer-Ligand gefunden wurde. Dass daneben
„2 Einträge" steht, ist Zufall. Die Vermutung, hier schlage Regel 5s
erste Falle zu (die Search-API unterzählt), trifft auf keinen einzigen zu.

Was stattdessen dahinterstand, ist das **Spiegelbild des PG4-Fehlers**:
bei sechs der zwölf steht der *Analyt* in `PUFFER`.

| | gefiltert | was es wirklich ist |
|---|---|---|
| O77698, P19134 | FE, CO3 | Lactoferrin bzw. Transferrin — Eisen mit Carbonat als Synergist |
| Q0PBW4, Q55835 | FE | Eisenbindeproteine |
| A0A0H2YSI2, B4SL31 | PO4 | Phosphatbindeproteine |
| Q21XD7 | MLI | TRAP-SBP, Malonat wie bei DctB |

**`PUFFER` ist global, die Frage ist es nicht.** FE und CO3 sind Puffer
bei einem Zuckerbindeprotein und Analyt bei einem Transferrin; PO4 ist
Puffer überall außer bei einem Phosphatbindeprotein. Global streichen
wäre falsch — dann stehen Kristallisationsionen in jeder zweiten Config
als Analyt. Deshalb jetzt **eine Ausnahme je Kandidat, mit Beleg**, in
[`kandidaten/analyten.tsv`](kandidaten/analyten.tsv); `triage.ausnahmen()`
liest sie, und sie überlebt den nächsten Sieblauf. Und `einstufung`
schreibt den Verdacht in die Notizspalte, statt nur UNBRAUCHBAR zu sagen:
welche Codes gefiltert wurden, und welche sich **zwischen den Einträgen
unterscheiden** — denn das ist der Zustandskontrast.

### Von den zwölf bleibt genau einer übrig, und der trägt nicht

Fünf haben wirklich keinen Liganden (A9CKK7, C4YMW2, P71894, Q9JXG8,
Q9JXW7 — Puffer und Kryo). Bei sechs der sieben Verdachtsfälle sind
**alle** Einträge beladen, es gibt also keinen Kontrast: O77698 zwei mal
diferrisches Lactoferrin, P19134 drei mal Fe-Transferrin, Q0PBW4 zwei mal
Fe, A0A0H2YSI2 und B4SL31 zwei mal PO4, Q21XD7 zwei mal Malonat. Bleibt
**Q55835 (FutA2)**: 2VOZ heißt ausdrücklich „Apo FutA2", 2VP1 „Fe-FutA2".
Gerechnet: **0,97 Å**, kein Patch — unter dem Band, und mit zwei
Kontrollketten ist die S/N-Zahl ohnehin nicht lesbar (Regel 4).

### Drei weitere Eisenproteine, die die neuen Notizen sichtbar gemacht haben

Alle drei mit echtem apo/holo-Kontrast, alle drei gerechnet, alle drei
negativ:

| | Einträge | Signal | |
|---|---|---|---|
| P72827 (FutA1) | 2PT1 apo, 2PT2 Fe(II), 3F11 Fe(III) | **0,80 Å** | kein Patch |
| Q9Z4N6 (FbpA) | 1Q35 apo, 1SI0 closed, 1SI1 open | **0,32 Å** | kein Patch |
| Q9TUM0 (Kamel-Lactoferrin) | 1DTZ apo, 1I6Q Fe+CO3 | **0,29 Å** | kein Patch |

**Q9Z4N6 ist dabei der am besten gebaute Lauf der ganzen Serie** — die
Titel sagen selbst „in a closed conformation" und „in an open
conformation", beide eisenbeladen, die offene steht nach Regel 6 im
Nenner. Das Ergebnis dreht die Erwartung um: gegen das Apo gemessen liegt
die **geschlossene** Struktur bei 0,32 Å und die **offene** bei 0,98 Å.
Apo FbpA ist hier also schon geschlossen, und Eisenbindung schaltet
nichts. Genau dafür ist die Kontrolle da.

Damit ist die Transferrin-Faltung für diese Serie zweimal unabhängig
durchgefallen (FutA1/FutA2 und FbpA/Lactoferrin), und zwar nicht an
dünnen Kontrollen, sondern am Signal.

### Nebenbei behoben: der Gleichstand-Tiebreak

`_richtlaenge` nahm bei gleich häufigen Konstruktlängen die **kleinste**.
Bei Q9TUM0 (2 Ketten mit 689 Resten, 2 mit 45) waren das die beiden
45-Reste-Fragmente des Lactoferrins im OmpC-Komplex 2J4U — und die
vollständigen Lactoferrine 1DTZ und 1I6Q, also genau das gesuchte
apo/holo-Paar, flogen aus der Config. Jetzt die **größte**: die
Obergrenze hat die Fusionen schon aussortiert, und was danach gleich
häufig ist, unterscheidet sich nur darin, wie viel vom Protein es abdeckt.
A7XY94, wegen dem der Tiebreak am 14.12.2026 entstand, ist davon nicht
betroffen (825 Reste 16-mal, kein Gleichstand).

## Offene Baustellen an der Pipeline

1. `max_dist` in `patches()` ist mit 12,0 fest verdrahtet und nicht über die
   Config erreichbar. Das hat inzwischen **drei** Befunde verfälscht — AlgQ1
   (45,7 Å), CBP (42,2 Å) und XylF (32,7 Å) — und musste jedes Mal außerhalb
   des Skripts nachgerechnet werden. Das ist die dringendste Baustelle:
   `build_site.py` prüft den Durchmesser inzwischen von selbst, die Pipeline
   nicht. → in die Config heben und `patches()` selbst warnen lassen.
2. `ligandenabstand` nimmt nur einen comp_id und erfasst damit
   Oligosaccharide aus gemischten Resten (AlgQ1) nie vollständig.
   → Liste akzeptieren.
3. `heteroatome()` zählt über die ganze Datei statt pro Kette. Dadurch stand
   in der DctB-Inventur `SIN*16` auch bei der leeren Kette 3E4O B — die
   Fehlzuordnung, die den Kandidaten fast gerettet hätte. → pro Kette
   ausgeben.
4. Keine Prüfung, ob `referenz` in `null` steht. Bei SpuD ist das der Fall
   (nötig, um auf drei Ketten zu kommen) und drückt S/N konservativ nach
   unten — harmlos, aber es sollte zumindest gemeldet werden.
5. `config_xylf.json` fährt `null` identisch zu `holo`. Das Skript nimmt es
   ohne Warnung an; in `composite` ist es folgenlos, in `shift` liefert es
   garantiert 0 Treffer (mu wird das holo-Profil selbst, z ≈ 0).

6. Keine Prüfung, ob zwei Strukturen aus **demselben Kristall** stammen. Bei
   CBP wären 4GF8/4GFR beinahe als unabhängiges Paar in `null` gelandet,
   obwohl es Neuverfeinerungen derselben Datensätze sind. Raumgruppe, Zelle
   und Messdatum stehen in der mmCIF und wären in der Inventur billig
   mitzunehmen. → in die Inventurzeile.

## Nächste Schritte

- **AlgQ1 ist der Kandidat, an dem weitergearbeitet wird — alle Kriterien
  erfüllt.** Signal 2,12–2,20 Å, Rauschschranke ≤ 0,26 Å aus sechs Kristallen,
  Patch 517 Å² bei 15,7 Å Durchmesser und 10,4 Å Eigenform-Änderung. Mit der
  Flächen-Entscheidung vom 14.12.2026 (bewegliche Fläche ≥ ~500 Å²) steht
  dem nichts mehr entgegen. Nächster Schritt ist nicht mehr Absicherung,
  sondern Konstruktion: welcher Scaffold, welche Epitopdefinition.
- `sasa_min` von 20 auf ~10 senken und sehen, welche Reste in AlgQ1s Kern
  (279/280, 369–376) dazukommen — nicht mehr nötig, aber es würde den Patch
  vergrößern. Derselbe Schritt steht bei SpuD offen, der mit 441 Å² als
  einziger knapp unter der 500er-Grenze liegt.
- **XylF ist damit ebenfalls ein Treffer** (504 Å²) und hat als einziger
  Kandidat eine funktionierende „bindet ohne zu schalten"-Kontrolle. Sein
  Kristallform-Test ist schwächer als AlgQ1s (zwei Kristalle derselben Form),
  aber die Kontrolle wiegt das teilweise auf. Zweite Wahl nach AlgQ1.
- **BxlE und CBP sind rechnerisch am Ende.** Der Kristallform-Test ist für
  beide nicht durchführbar: BxlE hat zwei PDB-Einträge, CBP vier, die zwei
  Datensätze sind, und jeder CBP-Eintrag hat nur eine Kette. Weiter kommt man
  dort nur mit neuen Daten — eine zweite Kristallform, oder ein
  Soaking-Experiment mit beladener und unbeladener Kette in einer
  Elementarzelle. Das ist Laborarbeit, keine Rechnung. Bis dahin bleibt CBPs
  2,97 Å ein Signal ohne Nenner (Regel 7).
- Neue Kandidaten **vor** der Config auf Datenlage prüfen, nicht danach: wie
  viele PDB-Einträge für die UniProt-ID, wie viele davon unabhängige
  Kristalle (Messdatum vergleichen!), wie viele Ketten pro Eintrag. Unter drei
  unabhängigen Kristallen desselben Zustands lässt sich das Ergebnis
  hinterher nicht absichern — dann lieber gar nicht anfangen. Dabei die
  Unterzählung der Search-API beachten (siehe oben, AlgQ1 5 statt 7).
- SpuD mit `sasa_min` 10 nachrechnen.
- Punkte 1 und 3 oben einbauen, dann AlgQ1, XylF und DctB neu laufen lassen.
- Nach dem XylF-Befund: **jeden** bestehenden Patch auf Durchmesser *und*
  Eigenform prüfen, bevor eine Zahl weiterverwendet wird. Das ist von der
  Flächenfrage unberührt. Stand nach der 500-Å²-Entscheidung:

  | Kandidat | Fläche | Durchmesser | Eigenform | Fläche reicht |
  |---|---|---|---|---|
  | CBP | 860 Å² | 22,2 Å | 21,9 Å | ja |
  | BxlE | 814 Å² | 22,4 Å | 9,9 Å | ja |
  | LAO | 703 Å² | 21,2 Å | 16,6 Å | ja |
  | AlgQ1 | 517 Å² | 15,7 Å | 10,4 Å | ja |
  | XylF | 504 Å² | 25,1 Å | 11,4 Å | ja |
  | SpuD | 441 Å² | — | — | knapp darunter |

  Die Flächenspalte entscheidet damit bei keinem Kandidaten mehr etwas außer
  bei SpuD. Was die Serie trennt, ist die Belegqualität, nicht die Fläche.

## Interaktive Übersicht

[`site/index.html`](site/index.html) zeigt alle Kandidaten als Cα-Spur: Färbung
nach Verschiebung je Rest, Starrkörper-Zerlegung, Patch und Ligandenlage, mit
Regler zwischen apo und holo. Gebaut aus den Configs mit

    python build_site.py

Das schreibt `site/daten.json` (rund 200 KB, im Repo, weil `ApoHolo/` es nicht
ist). Neue Kandidaten erscheinen automatisch, sobald ihre Config existiert.
Die Seite rechnet nichts eigenes: Kern und Patches kommen aus denselben
Funktionen wie die Reports — mit dem einen Unterschied, dass sie den
Patchdurchmesser prüft und beide Fassungen nebeneinander zeigt. Genau daran
ist der XylF-Befund aufgefallen.
