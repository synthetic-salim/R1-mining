"""Kettennummerierung einer Config geradeziehen.

Zehn Siebläufe sind am 18.12.2026 mit "kein gemeinsamer Restbereich"
abgebrochen, ohne je eine Zahl zu liefern. r1_pipeline rechnet ueber die
GEMEINSAMEN Reste; faellt eine einzige Kette aus der Nummerierung, ist der
Schnitt leer und der ganze Lauf weg. Drei Ursachen, alle hier behandelt:

  * Versatz um ein Vielfaches von 1000. MBPs "1ez9 B" ist mit 1001-1370
    durchnummeriert, waehrend 16 andere Ketten bei 1-370 stehen; bei
    Q5SK82 traegt jede Kette eines Tetramers ihren eigenen Tausender
    (A 0k, B 1k, C 2k, D 3k). Das ist eine Konvention, kein anderes
    Molekuel -- solche Ketten werden VERSCHOBEN, nicht verworfen, sonst
    wirft man brauchbare Apo-Ketten weg. Verschoben wird nur, wenn die
    Restnamen an den gemeinsamen Positionen es belegen (Regel 2: nicht
    raten, nachsehen).

  * Getrennte Domaenen unter einer Accession. Bei den Kainatrezeptoren
    P42260/P42264 deckt ein Teil der Eintraege Reste bis ~253 ab, ein
    anderer ab ~432 -- die Bereiche ueberlappen gar nicht. Da hilft kein
    Verschieben: man muss sich fuer eine Gruppe entscheiden. Das Skript
    behaelt die groessere und nennt die andere; wer die kleinere rechnen
    will, baut dafuer eine zweite Config.

  * Einzelne Ausreisser, die den Schnitt zusammenschneiden, ohne ihn
    ganz zu leeren -- dieselbe Klasse wie LAOs 6XKS (Regel 13), nur
    ueber die Nummerierung statt ueber die Konstruktlaenge.

  * Versatz um EINS, und das ist der gefaehrlichste Fall, weil er nicht
    abbricht. Bei MBP stehen sieben Ketten auf 1-370, "8c8f A" aber auf
    2-371 -- dieselbe Sequenz, um einen Rest weitergezaehlt (370 von 370
    Restnamen stimmen bei Versatz -1, 19 von 369 bei 0). Diese Kette war
    die REFERENZ der Config. Die Pipeline paart ueber die Restnummer,
    haette also Rest i der einen gegen Rest i-1 der anderen gestellt:
    benachbarte CA liegen 3,8 A auseinander, das ergibt eine diffuse
    Erhoehung ueber die ganze Matrix und damit eine Zahl, die nach
    Signal aussieht und keines ist. Ein leerer Schnitt faellt auf, ein
    um eins verschobener nicht -- deshalb wird JEDE Kette gegen die
    haeufigste Nummerierung belegt, nicht nur die mit Tausenderversatz.

Was das Skript NICHT entscheidet: ob die uebrig bleibende Gruppe die
interessante ist. Es schreibt jede Verschiebung und jeden Ausschluss in
"notiz", damit im Report nachlesbar bleibt, worueber gerechnet wurde
(Regel 11: was eine Pruefung aussortiert, muss sichtbar bleiben).

    python nummerierung.py vorschlaege/config_p0aex9.json
    python nummerierung.py --pruefen vorschlaege/*.json   # nur berichten
"""

import glob
import json
import os
import statistics
import sys

import r1_pipeline as r1

# Anteil der Kettenlaenge, der als gemeinsamer Bereich uebrig bleiben
# muss. Darunter wird weiter ausgeschlossen. 0,6 ist bewusst grosszuegig:
# die Pipeline rechnet auch ueber einen Ausschnitt richtig, sie misst dann
# nur etwas anderes -- und das steht hinterher in der notiz.
MINDESTANTEIL = 0.6

# So viele uebereinstimmende Positionen muessen eine Verschiebung belegen.
BELEG_POSITIONEN = 20
BELEG_ANTEIL = 0.9

# Der Versatz ist KEIN glattes Vielfaches von 1000. MBPs "1ez9 B" laeuft von
# 1001 bis 1370, die Vergleichskette von 2 bis 371 -- der richtige Wert ist
# -999, und bei -1000 stimmen nur 303 von 370 Restnamen (82 %), was unter
# jeder vernuenftigen Schwelle liegt. Wer glatt rundet, verwirft also genau
# die Kette, die er retten wollte. Darum wird das Fenster um das Vielfache
# herum abgesucht und der beste Wert genommen; bei -999 sind es 370/370.
FENSTER = 50

# Ab welcher Uebereinstimmung der Restnamen eine Kette als dieselbe
# Sequenz gilt. Darunter, aber noch deutlich vor dem naechstbesten
# Versatz: ein Homolog oder eine stark mutierte Variante. MBPs "1jvx A"
# stimmt mit der Leitnummerierung in 303 von 370 Restnamen ueberein (82 %)
# -- das ist kein Versatz, sondern ein anderes Molekuel unter derselben
# Accession. Es wird gemeldet, aber nicht verworfen: ueber dieselbe
# Nummerierung rechnet die Pipeline damit sauber, und ob ein Homolog in
# die Config gehoert, entscheidet der Mensch.
HOMOLOG_ANTEIL = 0.5
VORSPRUNG = 2.0

# Ab wann eine Abweichung gemeldet wird. 98-99 % sind ein Punktmutant und
# kein Befund; die 82 % von MBPs 1jvx sind einer.
MELDE_UNTER = 0.95


def ca_reste(pfad, kette):
    """{resnum: comp_id} der CA-Atome -- Nummer UND Restname.

    ca_koordinaten() liefert nur die Koordinaten; fuer den Beleg einer
    Verschiebung braucht es die Namen.
    """
    cols, rows = r1.lese_cif(pfad)
    iG, iA = cols["group_PDB"], cols["label_atom_id"]
    iN = r1._spalte(cols, "auth_asym_id", "label_asym_id")
    iS = r1._spalte(cols, "auth_seq_id", "label_seq_id")
    iC = r1._spalte(cols, "auth_comp_id", "label_comp_id")
    iE = cols.get("type_symbol")
    out = {}
    for r in rows:
        if r[iG] != "ATOM" or r[iA] != "CA" or r[iN] != kette:
            continue
        if iE is not None and r[iE] != "C":
            continue
        try:
            num = int(r[iS])
        except ValueError:
            continue
        out.setdefault(num, r[iC])
    return out


def _vergleich(reste_a, reste_b, versatz):
    """(anteil, geprueft, gleich) der Restnamen bei diesem Versatz."""
    gemeinsam = [n for n in reste_b if n + versatz in reste_a]
    if len(gemeinsam) < BELEG_POSITIONEN:
        return 0.0, len(gemeinsam), 0
    gleich = sum(1 for n in gemeinsam if reste_b[n] == reste_a[n + versatz])
    return gleich / len(gemeinsam), len(gemeinsam), gleich


def _bester_versatz(anker, probe):
    """Der Versatz, bei dem die Restnamen am besten passen.

    Gesucht wird um (Anker-Anfang - Proben-Anfang) herum: dieser Wert
    trifft den Tausenderversatz und den Versatz um eins gleichermassen,
    ohne dass man wissen muss, welcher von beiden vorliegt.
    """
    grund = min(anker) - min(probe)
    ergebnisse = []
    for versatz in range(grund - FENSTER, grund + FENSTER + 1):
        # Nur Werte nahe einem Vielfachen von 1000 (die 0 eingeschlossen)
        # sind ueberhaupt eine Nummerierungskonvention. Ein Versatz wie
        # -427 schiebt eine Domaene auf eine andere: bei P42260 passte die
        # Ligandenbindedomaene (432-799) so auf die N-terminale Domaene
        # (4-253) und erreichte 88 % Restnamen -- genug, um die Schwellen
        # zu bestehen, und trotzdem Unsinn. Die Kette gehoert nicht
        # verschoben, sondern in eine eigene Config.
        nahe = abs(versatz) % 1000
        if FENSTER < nahe < 1000 - FENSTER:
            continue
        anteil, geprueft, gleich = _vergleich(anker, probe, versatz)
        if geprueft >= BELEG_POSITIONEN:
            ergebnisse.append((anteil, geprueft, versatz, gleich))
    if not ergebnisse:
        return None
    ergebnisse.sort(reverse=True)
    bester = ergebnisse[0]
    zweiter = ergebnisse[1][0] if len(ergebnisse) > 1 else 0.0
    return {"versatz": bester[2], "anteil": bester[0],
            "geprueft": bester[1], "gleich": bester[3],
            "vorsprung": bester[0] / zweiter if zweiter else float("inf")}


def _schnitt(mengen):
    return set.intersection(*mengen) if mengen else set()


def _leitkette(reste):
    """Die Kette in der HAEUFIGSTEN Nummerierung, nicht die laengste.

    Als Anker taugt nur eine Kette aus der Mehrheit. Nimmt man die
    laengste, kann das ausgerechnet ein Homolog oder der Ausreisser
    sein -- bei MBP waere es "1jvx A" mit 371 Resten gewesen, und dann
    haette die Pruefung die 16 korrekten Ketten fuer verschoben erklaert
    und die eine falsche fuer richtig.
    """
    signaturen = {}
    for schluessel, r in reste.items():
        signaturen.setdefault((min(r), max(r)), []).append(schluessel)
    gruppe = max(signaturen.values(), key=len)
    return max(gruppe, key=lambda s: len(reste[s]))


def planen(reste):
    """(versaetze, ausschluesse, bericht) -- ohne die Config anzufassen."""
    bericht = []
    if len(reste) < 2:
        return {}, [], bericht

    anker_name = _leitkette(reste)
    anker = reste[anker_name]
    versaetze, ausschluesse, homologe = {}, [], []

    for schluessel in sorted(reste):
        if schluessel == anker_name:
            continue
        befund = _bester_versatz(anker, reste[schluessel])
        if befund is None:
            ausschluesse.append(schluessel)
            bericht.append("  %-10s kein Versatz mit %d gemeinsamen "
                           "Positionen -- raus"
                           % (schluessel, BELEG_POSITIONEN))
            continue
        versatz, anteil = befund["versatz"], befund["anteil"]
        if anteil < HOMOLOG_ANTEIL or befund["vorsprung"] < VORSPRUNG:
            ausschluesse.append(schluessel)
            bericht.append(
                "  %-10s bester Versatz %+d belegt nur %d/%d Restnamen "
                "(%.0f %%) -- raus"
                % (schluessel, versatz, befund["gleich"], befund["geprueft"],
                   100 * anteil))
            continue
        if versatz:
            versaetze[schluessel] = versatz
            bericht.append("  %-10s %+d  belegt: %d/%d Restnamen gleich"
                           % (schluessel, versatz, befund["gleich"],
                              befund["geprueft"]))
        if anteil < MELDE_UNTER:
            homologe.append((schluessel, anteil))

    for schluessel, anteil in homologe:
        bericht.append("  %-10s nur %.1f %% der Restnamen identisch -- "
                       "Homolog oder Variante, bleibt drin (Regel 13 "
                       "von Hand pruefen)" % (schluessel, 100 * anteil))

    # Die Mehrheit soll ihre eigenen Restnummern behalten: wenn der Anker
    # selbst aus der Reihe faellt, wuerde sonst die ganze Config auf eine
    # Nummerierung umgerechnet, die in keinem Paper steht.
    if versaetze:
        haeufig = statistics.multimode(
            [versaetze.get(s, 0) for s in reste if s not in ausschluesse])
        grund = haeufig[0] if len(haeufig) == 1 else 0
        if grund:
            bericht.append("  (Anker selbst verschoben: alles um %+d "
                           "zurueckgerechnet)" % -grund)
            for schluessel in list(versaetze):
                versaetze[schluessel] -= grund
            for schluessel in reste:
                if schluessel not in ausschluesse and schluessel not in versaetze:
                    versaetze[schluessel] = -grund
            versaetze = {s: v for s, v in versaetze.items() if v}

    # --- was den Schnitt noch leer haelt ----------------------------------
    uebrig = {s: {n + versaetze.get(s, 0) for n in r}
              for s, r in reste.items() if s not in ausschluesse}
    if not uebrig:
        return versaetze, ausschluesse, bericht
    ziel = MINDESTANTEIL * statistics.median([len(m) for m in uebrig.values()])
    while len(uebrig) > 2:
        jetzt = len(_schnitt(list(uebrig.values())))
        if jetzt >= ziel:
            break
        bester, beste_zahl = None, jetzt
        for schluessel in uebrig:
            ohne = [m for s, m in uebrig.items() if s != schluessel]
            zahl = len(_schnitt(ohne))
            if zahl > beste_zahl:
                bester, beste_zahl = schluessel, zahl
        if bester is None:
            break
        bereich = sorted(uebrig.pop(bester))
        ausschluesse.append(bester)
        versaetze.pop(bester, None)
        bericht.append("  %-10s raus: %d-%d  -> Schnitt %d statt %d Reste"
                       % (bester, bereich[0], bereich[-1], beste_zahl, jetzt))
    return versaetze, ausschluesse, bericht


def pruefen(pfad_config):
    """Liest die Config und die Restnummern jeder Kette. Aendert nichts."""
    with open(pfad_config, encoding="utf-8") as datei:
        cfg = json.load(datei)
    ordner = cfg.get("ordner", ".")
    reste, fehlt = {}, []
    for schluessel, eintrag in cfg["strukturen"].items():
        pfad = os.path.join(ordner, eintrag["datei"])
        if not os.path.exists(pfad):
            fehlt.append(schluessel)
            continue
        gefunden = ca_reste(pfad, eintrag["kette"])
        if gefunden:
            reste[schluessel] = gefunden
        else:
            fehlt.append(schluessel)
    return cfg, reste, fehlt


def anwenden(pfad_config, cfg, versaetze, ausschluesse, fehlt):
    """Schreibt Versaetze und Ausschluesse in die Config zurueck."""
    for schluessel, versatz in versaetze.items():
        cfg["strukturen"][schluessel]["versatz"] = versatz
    for schluessel in ausschluesse:
        cfg["strukturen"].pop(schluessel, None)
    weg = set(ausschluesse)
    for feld in ("holo", "null"):
        if feld in cfg:
            cfg[feld] = [s for s in cfg[feld] if s not in weg]
    if cfg.get("referenz") in weg:
        ersatz = cfg.get("holo") or list(cfg["strukturen"])
        cfg["referenz"] = ersatz[0] if ersatz else None
    teile = []
    if versaetze:
        teile.append("Nummerierung geradegezogen: %s. Vielfache von 1000 "
                     "sind eine Konvention, kein anderes Molekuel; belegt "
                     "ueber die Restnamen an den gemeinsamen Positionen."
                     % ", ".join("%s %+d" % (s, v)
                                 for s, v in sorted(versaetze.items())))
    if ausschluesse:
        teile.append("Wegen unvereinbarer Restbereiche NICHT in der Config: "
                     "%s. Der gemeinsame Bereich war sonst leer oder zu "
                     "klein -- bei getrennten Domaenen unter einer "
                     "Accession bleibt die groessere Gruppe stehen, die "
                     "andere braucht eine eigene Config."
                     % ", ".join(sorted(ausschluesse)))
    if teile:
        cfg["notiz"] = " | ".join([cfg.get("notiz", "")] + teile).strip(" |")
    with open(pfad_config, "w", encoding="utf-8") as datei:
        json.dump(cfg, datei, indent=2, ensure_ascii=True)
    return cfg


def main():
    nur_pruefen = "--pruefen" in sys.argv
    pfade = []
    for arg in sys.argv[1:]:
        if arg.startswith("--"):
            continue
        pfade.extend(sorted(glob.glob(arg)) or [arg])
    if not pfade:
        print(__doc__)
        return 1

    for pfad_config in pfade:
        cfg, reste, fehlt = pruefen(pfad_config)
        versaetze, ausschluesse, bericht = planen(reste)
        uebrig = {s: {n + versaetze.get(s, 0) for n in r}
                  for s, r in reste.items() if s not in ausschluesse}
        schnitt = sorted(_schnitt(list(uebrig.values())))
        print("=== %s ===" % os.path.basename(pfad_config))
        if fehlt:
            print("  Dateien fehlen fuer: %s" % ", ".join(sorted(fehlt)))
        for zeile in bericht:
            print(zeile)
        if not bericht:
            print("  nichts zu tun")
        print("  %d Ketten, gemeinsam %d Reste%s"
              % (len(uebrig), len(schnitt),
                 " (%d-%d)" % (schnitt[0], schnitt[-1]) if schnitt else ""))
        if len(uebrig) < 2:
            # Unter zwei Ketten gibt es nichts zu vergleichen. Dann lieber
            # die kaputte Config stehen lassen als eine schreiben, die
            # anders kaputt ist: so bleibt im Protokoll, woran es lag.
            print("  NICHT zu retten: %d Kette(n) uebrig -- unveraendert "
                  "gelassen" % len(uebrig))
            continue
        if not nur_pruefen and (versaetze or ausschluesse):
            anwenden(pfad_config, cfg, versaetze, ausschluesse, fehlt)
            print("  -> geschrieben")
    return 0


if __name__ == "__main__":
    sys.exit(main())
