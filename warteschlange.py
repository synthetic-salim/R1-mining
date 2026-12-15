"""Warteschlange: eine Liste von Proteinen unbeaufsichtigt durcharbeiten.

Liest warteschlange.txt, holt fuer jeden Eintrag die PDB-Metadaten, stuft
die verfuegbaren Kontrollen ein und legt einen Config-Vorschlag an.
Schreibt eine sortierte Uebersicht, die man morgens liest.

Was es NICHT tut: rechnen. Die Configs sind Vorschlaege, denen nach
CLAUDE.md Regel 2 und 9 noch Handarbeit fehlt -- Dateien inventarisieren,
Steckbrief belegen, bei beladen-offenen Strukturen den Titel pruefen. Wer
r1_pipeline.py ungeprueft darauf loslaesst, bekommt Zahlen ohne Deckung.
Die Maschine siebt, der Mensch entscheidet.

BRAUCHT NETZ -- also natives Python, nicht die Sandbox.

    python warteschlange.py              # offene Eintraege abarbeiten
    python warteschlange.py --neu        # auch schon erledigte nochmal
    python warteschlange.py --nur-bericht  # nichts holen, nur Uebersicht

Format von warteschlange.txt, eine Zeile je Protein:

    P37387  XylF        # UniProt-Accession, Kurzname, Kommentar
    3MA0                # PDB-ID geht auch, wird aufgeloest
"""

import datetime
import json
import os
import sys
import traceback

import config_bauen
import suche
import triage

LISTE = "warteschlange.txt"
ORDNER = "kandidaten"
UEBERSICHT = os.path.join(ORDNER, "uebersicht.tsv")
PROTOKOLL = os.path.join(ORDNER, "protokoll.txt")

RANG = {"Gold": 0, "Stark": 1, "Mittel": 2, "Schwach": 3, "-": 4}


def jetzt():
    return datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def notieren(zeile):
    print(zeile)
    os.makedirs(ORDNER, exist_ok=True)
    with open(PROTOKOLL, "a", encoding="utf-8") as datei:
        datei.write("%s  %s\n" % (jetzt(), zeile))


def liste_lesen():
    if not os.path.exists(LISTE):
        with open(LISTE, "w", encoding="utf-8") as datei:
            datei.write("# Eine Zeile je Protein: Accession [Kurzname]\n")
            datei.write("# Alles ab # ist Kommentar.\n\n")
            datei.write("P37387\tXylF\n")
        print("%s angelegt -- fuellen und nochmal starten." % LISTE)
        return []
    eintraege = []
    for roh in open(LISTE, encoding="utf-8"):
        zeile = roh.split("#")[0].strip()
        if not zeile:
            continue
        teile = zeile.split()
        eintraege.append((teile[0], teile[1] if len(teile) > 1 else teile[0]))
    return eintraege


def einen_abarbeiten(kennung, name, erneut):
    """True, wenn danach eine kandidaten/<acc>.json dasteht."""
    acc = kennung.upper()
    if len(acc) == 4 and acc[0].isdigit():
        acc_neu = suche.uniprot_von_pdb(acc)
        if not acc_neu:
            notieren("  %s: keine UniProt-Referenz, uebersprungen" % kennung)
            return None
        notieren("  %s -> %s" % (kennung, acc_neu))
        acc = acc_neu

    pfad = os.path.join(ORDNER, "%s.json" % acc)
    if os.path.exists(pfad) and not erneut:
        notieren("  %s (%s): schon geholt, uebersprungen" % (acc, name))
        return acc

    suche.sammle(acc)
    return acc if os.path.exists(pfad) else None


def uebersicht_schreiben():
    zeilen = []
    for datei in sorted(os.listdir(ORDNER)):
        if not datei.endswith(".json"):
            continue
        pfad = os.path.join(ORDNER, datei)
        try:
            zeilen.append(triage.einstufung(pfad))
        except Exception as fehler:          # eine kaputte Datei kippt
            notieren("  Einstufung fehlgeschlagen fuer %s: %s"
                     % (datei, fehler))      # nicht den ganzen Lauf
    zeilen.sort(key=lambda z: (RANG.get(z["kontrolle"], 9),
                               -z["datensaetze"], z["acc"]))
    with open(UEBERSICHT, "w", encoding="utf-8") as ziel:
        ziel.write("UniProt\tEintraege\tLigand\tKontrolle\tDatensaetze\t"
                   "Urteil\tNotiz\n")
        for z in zeilen:
            ziel.write("%s\t%d\t%s\t%s\t%d\t%s\t%s\n"
                       % (z["acc"], z["eintraege"], z["ligand"],
                          z["kontrolle"], z["datensaetze"], z["urteil"],
                          z["notiz"]))
    return zeilen


def main():
    erneut = "--neu" in sys.argv
    nur_bericht = "--nur-bericht" in sys.argv

    if not nur_bericht:
        eintraege = liste_lesen()
        if not eintraege:
            return 1
        notieren("=== Lauf gestartet, %d Eintraege ===" % len(eintraege))
        for nummer, (kennung, name) in enumerate(eintraege, 1):
            notieren("[%d/%d] %s (%s)"
                     % (nummer, len(eintraege), kennung, name))
            try:
                acc = einen_abarbeiten(kennung, name, erneut)
            except Exception:
                notieren("  FEHLER beim Holen:\n%s" % traceback.format_exc())
                continue                     # ein Ausfall stoppt nichts
            if not acc:
                continue
            try:
                config_bauen.bauen(acc, name)
            except Exception:
                notieren("  FEHLER beim Config-Bauen:\n%s"
                         % traceback.format_exc())

    zeilen = uebersicht_schreiben()
    notieren("=== Uebersicht: %d Kandidaten -> %s ==="
             % (len(zeilen), UEBERSICHT))

    print()
    print("%-9s %-5s %-6s %-9s %-4s %s"
          % ("UniProt", "Eintr", "Ligand", "Entscheidb", "DS", "Urteil"))
    for z in zeilen:
        print("%-9s %-5d %-6s %-9s %-4d %s"
              % (z["acc"], z["eintraege"], z["ligand"], z["kontrolle"],
                 z["datensaetze"], z["urteil"]))
    gut = [z for z in zeilen if z["urteil"] == "BRAUCHBAR"]
    print("\n%d von %d brauchbar. Oben stehen die mit der staerksten "
          "Kontrolle." % (len(gut), len(zeilen)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
