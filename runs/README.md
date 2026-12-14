# Reports

Geschrieben vom `"ausgabe"`-Feld der jeweiligen `config_*.json`. Die Deutung
der Zahlen steht in [`NOTES.md`](../NOTES.md), hier steht nur, warum ein
Report in welchem Ordner liegt.

Jeder Report endet mit einem **Steckbrief**: Protein, Organismus, Analyt,
Sensorfunktion, Domänentyp, Mechanismus, Mehrwert und Vorbehalt. Damit ist
eine einzelne Datei aus diesem Ordner für sich lesbar, ohne NOTES.md daneben.
Der Text kommt aus dem `"steckbrief"`-Block der Config, nicht aus der
Rechnung — Regel 9 in [`CLAUDE.md`](../CLAUDE.md).

## Das Kriterium

Einsortiert wird nach **Signal**, nicht nach Vollständigkeit.

- [`hits/`](hits/) — es gibt eine Formänderung, die deutlich über dem
  Rauschband der Serie (0,2–0,5 Å) liegt. Diese Kandidaten werden
  weiterverfolgt. Dass an jedem noch etwas offen ist — zu kleiner Patch,
  fehlende Kontrolle — steht in NOTES.md und ändert die Einordnung nicht.
- [`miss/`](miss/) — es gibt keine Formänderung, die der Ligand erklärt.

Der Unterschied ist bewusst hart gezogen: ein zu kleiner Patch ist eine
offene Baustelle, ein fehlendes Signal ist das Ende.

## Was wo liegt

| Report | Kandidat | warum hier |
|---|---|---|
| `hits/cbp_composite.txt` | CBP | 2,97 Å, Patch 860 Å². Kontrolle fehlt ganz. |
| `hits/bxle_composite.txt` | BxlE | 1,45 Å, Patch 814 Å². Kristallform nicht ausgeschlossen. |
| `hits/xylf_composite.txt` | XylF | 1,74 Å, Patch 800 Å². Einziger mit echter Gegenkontrolle. |
| `hits/algq1_composite.txt` | AlgQ1 | 2,11–2,20 Å über 7 Ketten. Patch-Kern nur 517 Å². |
| `hits/spud_composite.txt` | SpuD | 1,95 Å, ehrlichste Rauschzahl der Serie. Patch nur 441 Å². |
| `miss/cmpa_composite.txt` | CmpA | 0,11–0,24 Å — kein Signal, nichts schaltet. |
| `miss/dctb_shift.txt` | DctB | scheinbar 0,68 Å, davon 0,67 Å Kristallunterschied. |
| `miss/dctb_blindtest.txt` | DctB | die **unbeladene** Kette liefert ein stärkeres „Signal" als die beladene. |
| `miss/dctb_gegenprobe.txt` | DctB | beladen gegen unbeladen im selben Kristall: 0 Reste. |
| `miss/xylf_gegenprobe.txt` | XylF | **Kontrolle, kein Fehlschlag:** drei holo-Ketten desselben Kristalls gegeneinander, 0 Reste in beiden Modi. |

Zwei Einträge in `miss/` sind **Kontrollen, keine Fehlschläge**:
`dctb_gegenprobe.txt` und `xylf_gegenprobe.txt`. Sie stehen hier, weil sie
kein Signal zeigen — und genau das ist bei einer Kontrolle das gewollte
Ergebnis. Wer `miss/` überfliegt, darf daraus nicht schließen, XylF sei
verworfen; XylF ist ein Treffer und liegt in `hits/`.

Die drei DctB-Reports bleiben liegen, obwohl der Kandidat verworfen ist. Sie
sind zusammen der Beweis, wie die Pipeline in die Irre führt, wenn `null` aus
einem anderen Kristall kommt als `holo` — nachzulesen im DctB-Abschnitt von
[`NOTES.md`](../NOTES.md). `miss/` ist deshalb kein Papierkorb.
