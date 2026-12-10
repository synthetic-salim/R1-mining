# R1-Mining: Stand der Kandidatenbewertung

Arbeitsnotizen zur apo/holo-Konformationsanalyse mit [`r1_pipeline.py`](r1_pipeline.py).
Die Zahlen stehen in [`runs/`](runs/); hier steht, was sie bedeuten.

Stand: 10.12.2026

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
| XylF | Xylose | 1,74–1,78 | 3 | 14 Reste | 800 Å² | 17 % | **gut, mit echter Kontrolle** |
| SpuD | Putrescin | 1,95–1,96 | 2 | 8 Reste | 441 Å² | 18 % | Patch zu klein |
| CmpA | Bicarbonat | 0,11–0,24 | 2 | 0 | — | — | verworfen: kein Signal |
| DctB | Succinat | 0,23² | 1 | 0 | — | — | verworfen: Kristallartefakt |

¹ Das Skript meldet 15 Reste / 962 Å² — das ist ein Verkettungsartefakt, siehe unten.
² Gegen die leere Kette desselben Kristalls. Gegen apo aus einem anderen
  Kristall scheinbar 0,68 Å — das ist der Artefakt.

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
**Der wichtigste methodische Befund der ganzen Serie.** Gegen apo aus einem
anderen Kristall sieht DctB nach Signal aus: 0,68 Å und 16 Reste mit
z-Werten bis 47,6. Das ist vollständig Artefakt.

In 3E4O sitzt das Succinat **nur in Kette A**; Kette B ist leer. Und:

    3E4O A vs 3E4O B (gleicher Kristall, mit/ohne Succinat):  0,23 Å
    2ZBB-Ketten untereinander (alle Malonat):            0,34–0,48 Å
    3E4Q A vs B (beide apo):                                  0,41 Å

Die beladene und die leere Kette desselben Kristalls sind sich **ähnlicher**
als zwei Ketten gleichen Zustands in jedem anderen Kristall. Mit 3E4O B als
Referenz landet die Succinat-Kette bei 0,23 Å — dem niedrigsten Wert
überhaupt — und `shift` findet 0 Reste. Siehe
[`config_dctb_gegenprobe.json`](config_dctb_gegenprobe.json) und
[`runs/dctb_gegenprobe.txt`](runs/dctb_gegenprobe.txt).

Die 0,68 Å sind Kristallform plus SeMet (3E4O ist ein SeMet-Kristall, die
vier MSE pro Kette stehen als HETATM und fallen aus der Cα-Liste, 250 statt
254 Reste). Der frühere AHoJ-basierte Lauf hatte zusätzlich die unbeladene
Kette 3E4O B fälschlich in `holo`.

**Konsequenz für alle anderen Kandidaten:** eine Nullverteilung aus einem
anderen Kristall misst den Kristallunterschied mit. Belastbar ist nur eine
Kontrolle innerhalb derselben Asymmetrieeinheit — so wie 3E4O sie hier
liefert und so wie sie BxlE und SpuD fehlt.

## Offene Baustellen an der Pipeline

1. `max_dist` in `patches()` ist mit 12,0 fest verdrahtet und nicht über die
   Config erreichbar. Bei AlgQ1 hat genau das den Befund verfälscht und
   musste außerhalb des Skripts nachgerechnet werden. → in die Config heben.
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

## Nächste Schritte

- BxlE härten: weitere Strukturen oder Homologe mit mehreren Ketten pro
  Asymmetrieeinheit suchen, um Kristallform auszuschließen.
- SpuD mit `sasa_min` 10 nachrechnen.
- Punkte 1 und 3 oben einbauen, dann AlgQ1 und DctB neu laufen lassen.
