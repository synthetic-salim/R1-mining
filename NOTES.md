# R1-Mining: Stand der Kandidatenbewertung

Arbeitsnotizen zur apo/holo-Konformationsanalyse mit [`r1_pipeline.py`](r1_pipeline.py).
Die Zahlen stehen in [`runs/hits/`](runs/hits/) und
[`runs/miss/`](runs/miss/); hier steht, was sie bedeuten, und in
[`runs/README.md`](runs/README.md), warum welcher Report wo liegt.

Stand: 11.12.2026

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
| AlgQ1 | Alginat-Oligos | 2,11–2,20 | 7 | 7 Reste¹ | 517 Å² | 23 % | Signal top, Patch zu klein |
| BxlE | Xylobiose | 1,45–1,46 | 2 | 12 Reste | 814 Å² | 20 % | **bester Gesamttreffer** |
| XylF | Xylose | 1,74–1,78 | 3 | 11 Reste⁴ | 504 Å² | 17 % | Kontrolle top, Patch zu klein |
| SpuD | Putrescin | 1,95–1,96 | 2 | 8 Reste | 441 Å² | 18 % | Patch zu klein |
| CBP | Chitobiose | 2,97 | 1 | 14 Reste³ | 860 Å² | 25 % | stärkstes Signal, Kontrolle fehlt |
| CmpA | Bicarbonat | 0,11–0,24 | 2 | 0 | — | — | verworfen: kein Signal |
| DctB | Succinat | 0,23² | 1 | 0 | — | — | verworfen: Kristallartefakt |

¹ Das Skript meldet 15 Reste / 962 Å² — das ist ein Verkettungsartefakt, siehe unten.
² Gegen die leere Kette desselben Kristalls. Gegen apo aus einem anderen
  Kristall scheinbar 0,68 Å — das ist der Artefakt.
³ Das Skript meldet 34 Reste / 2089 Å² bei 42,2 Å Durchmesser — dasselbe
  Verkettungsartefakt wie bei AlgQ1, siehe unten.
⁴ Das Skript meldet 14 Reste / 800 Å², die haben aber 32,7 Å Durchmesser.
  Bei 8 Å bleiben 11 Reste / 504 Å² bei 25,1 Å. Siehe unten.

## Was bei jedem Kandidaten zu beachten ist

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

### AlgQ1 (1Y3Q apo / sechs holo)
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
  Scharnier-Kontakt der Serie, nur zu klein.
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

- CBP härten: Struktur mit beladener und unbeladener Kette in derselben
  Elementarzelle suchen, oder eine ligandengebundene offene Form. Das Signal
  ist das stärkste der Serie, die Kontrolle fehlt komplett.
- BxlE härten: weitere Strukturen oder Homologe mit mehreren Ketten pro
  Asymmetrieeinheit suchen, um Kristallform auszuschließen.
- SpuD mit `sasa_min` 10 nachrechnen.
- Punkte 1 und 3 oben einbauen, dann AlgQ1, XylF und DctB neu laufen lassen.
- Nach dem XylF-Befund: **jeden** bestehenden Patch auf Durchmesser *und*
  Eigenform prüfen, bevor eine Zahl weiterverwendet wird. Im Paratop-Fenster
  bleiben damit CBP (860 Å², 22,2 Å, Eigenform 21,9 Å) und BxlE (814 Å²,
  22,4 Å, Eigenform 9,9 Å); XylF (504 Å²), AlgQ1 (517 Å²) und SpuD (441 Å²)
  liegen darunter, sind aber echte Konformationspatches.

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
