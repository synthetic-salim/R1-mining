"""Morgenbericht: eine Tabelle, nach der sich entscheiden laesst.

Fuehrt zusammen, was warteschlange.py und durchlauf.py getrennt
erzeugen, und ergaenzt den Analytnamen im Klartext -- weil die
Handarbeit danach darin besteht, Analyten zu streichen, fuer die es
schon Sensoren gibt, und ein Ligandencode wie BEM dafuer nichts taugt.

Sortiert nach Signal, denn Entscheidbarkeit ohne Signal ist wertlos
und Signal ohne Entscheidbarkeit nicht pruefbar. Beides steht daneben.

Braucht kein Netz.

    python morgen.py
    python morgen.py --ab 1.4      # nur ab Scharniersignal-Band
"""

import csv
import glob
import json
import os
import sys

ORDNER = "kandidaten"
AUSGABE = os.path.join(ORDNER, "morgen.md")


def ligandnamen():
    """{code: Klartextname} aus allen geholten Metadaten."""
    namen = {}
    for pfad in glob.glob(os.path.join(ORDNER, "*.json")):
        try:
            daten = json.load(open(pfad, encoding="utf-8"))
        except Exception:
            continue
        for eintrag in daten.get("eintraege") or []:
            for ne in eintrag.get("nonpolymer_entities") or []:
                comp = (ne.get("nonpolymer_comp") or {}).get("chem_comp") or {}
                if comp.get("id") and comp.get("name"):
                    namen.setdefault(comp["id"], comp["name"])
            for be in eintrag.get("branched_entities") or []:
                text = (be.get("rcsb_branched_entity") or {}).get(
                    "pdbx_description")
                kennung = be.get(
                    "rcsb_branched_entity_container_identifiers") or {}
                bausteine = [b for b in (kennung.get("chem_comp_monomers")
                                         or []) if b]
                if text and bausteine:
                    code = ("%s*%d" % (sorted(set(bausteine))[0],
                                       len(bausteine))
                            if len(bausteine) > 1 else bausteine[0])
                    namen.setdefault(code, text)
    return namen


def organismen():
    orgs = {}
    for pfad in glob.glob(os.path.join(ORDNER, "*.json")):
        try:
            daten = json.load(open(pfad, encoding="utf-8"))
        except Exception:
            continue
        for eintrag in daten.get("eintraege") or []:
            for pe in eintrag.get("polymer_entities") or []:
                pass
        orgs.setdefault(daten.get("uniprot"), "")
    return orgs


def tsv_lesen(pfad):
    if not os.path.exists(pfad):
        return []
    with open(pfad, encoding="utf-8") as datei:
        return list(csv.DictReader(datei, delimiter="\t"))


GEPRUEFT_MD = os.path.join(ORDNER, "geprueft.md")


def geprueft_md(nach_acc):
    """kandidaten/geprueft.md aus geprueft.tsv schreiben.

    Die Datei stand bis zum 15.12.2026 von Hand da und lief damit
    auseinander, sobald pruefung.py neu rechnete -- sie zeigte noch die
    Urteile vom Vortag, waehrend die .tsv daneben die neuen hatte. Was
    aus einer Tabelle folgt, wird erzeugt, nicht gepflegt.
    """
    zeilen = tsv_lesen(os.path.join(ORDNER, "geprueft.tsv"))
    if not zeilen:
        return None
    rang = {"Gold": 0, "Stark": 1, "Mittel": 2, "Schwach": 3}

    def schluessel(z):
        acc = (z["Config"].replace("config_", "").replace(".json", "")
               .upper())
        d = nach_acc.get(acc, {})
        try:
            s = float(z.get("Signal") or 0)
        except ValueError:
            s = 0.0
        return acc, d, s

    brauchbar = [z for z in zeilen if z.get("Urteil") == "BRAUCHBAR"]
    verworfen = [z for z in zeilen if z.get("Urteil") not in ("BRAUCHBAR",)]
    brauchbar.sort(key=lambda z: (rang.get(schluessel(z)[1].get(
        "entscheidbar", "?"), 9), -schluessel(z)[2]))
    verworfen.sort(key=lambda z: -schluessel(z)[2])

    text = ["# Geprüfte R1-Kandidaten\n",
            "Nach Regel 8 neu geclustert, Regel 10 geprüft, Fläche gegen die",
            "500-Å²-Marke gehalten. Sortiert nach Entscheidbarkeit, dann",
            "Signal.\n",
            "Weiterhin ungeprüft: Steckbrief (Regel 9) und ob für den",
            "Analyten schon ein Sensor existiert.\n",
            "| UniProt | Analyt | Signal | Entsch. | Reste | Fläche | Ø |"
            " Ligandabstand |",
            "|---|---|---|---|---|---|---|---|"]
    for z in brauchbar:
        acc, d, s = schluessel(z)
        text.append("| %s | %s | %.2f Å | %s | %s | %s Å² | %s Å | %s Å |"
                    % (acc, (d.get("analyt") or d.get("ligand") or "?")[:38],
                       s, d.get("entscheidbar", "?"), z.get("Reste", "?"),
                       z.get("Flaeche", "?"), z.get("Durchm", "?"),
                       z.get("Ligandabstand", "")))
    text += ["\n## Verworfen\n",
             "| UniProt | Analyt | Signal | Grund |", "|---|---|---|---|"]
    for z in verworfen:
        acc, d, s = schluessel(z)
        text.append("| %s | %s | %.2f Å | %s |"
                    % (acc, (d.get("analyt") or d.get("ligand") or "?")[:38],
                       s, z.get("Gruende") or z.get("Urteil", "")))
    with open(GEPRUEFT_MD, "w", encoding="utf-8") as ziel:
        ziel.write("\n".join(text) + "\n")
    print("%d brauchbar, %d verworfen -> %s"
          % (len(brauchbar), len(verworfen), GEPRUEFT_MD))
    return GEPRUEFT_MD


def main():
    schwelle = 0.0
    if "--ab" in sys.argv:
        schwelle = float(sys.argv[sys.argv.index("--ab") + 1])

    uebersicht = {z["UniProt"]: z
                  for z in tsv_lesen(os.path.join(ORDNER, "uebersicht.tsv"))}
    ergebnisse = tsv_lesen(os.path.join(ORDNER, "ergebnisse.tsv"))
    namen = ligandnamen()

    # Config-Dateiname -> UniProt. config_bauen nennt sie nach dem
    # Kurznamen aus der Warteschlange, der fuer familie.py-Eintraege die
    # Accession ist.
    zeilen = []
    for e in ergebnisse:
        stamm = (os.path.basename(e["Config"])
                 .replace("config_", "").replace("_vorschlag", "")
                 .replace(".json", "").upper())
        u = uebersicht.get(stamm, {})
        try:
            signal = float(e["Signal_A"])
        except ValueError:
            signal = 0.0
        if signal < schwelle:
            continue
        # Der Ligand steht in zwei Dateien: in uebersicht.tsv, die
        # warteschlange.py einmal geschrieben hat, und in der Config, die
        # seither neu gebaut worden sein kann. Die Config gewinnt -- sonst
        # stand Q9CES5 am 18.12.2026 noch mit "TETRAETHYLENE GLYCOL" in der
        # Tabelle, nachdem PG4 als Puffer erkannt und der Kandidat auf
        # Glutamin umgestellt worden war.
        code = u.get("Ligand", "?")
        pfad_cfg = os.path.join("vorschlaege", e["Config"])
        if os.path.exists(pfad_cfg):
            try:
                with open(pfad_cfg, encoding="utf-8") as datei:
                    aus_config = (json.load(datei).get("ligand") or "")
            except (ValueError, OSError):
                aus_config = ""
            if aus_config:
                code = aus_config
        zeilen.append({
            "acc": stamm, "signal": signal,
            # Die Uebersicht hiess frueher "Kontrolle"; beide lesen,
            # damit alte Tabellen weiter funktionieren.
            "entscheidbar": (u.get("Entscheidbarkeit")
                             or u.get("Kontrolle") or "?"),
            "ligand": code,
            "analyt": namen.get(code, ""),
            "patch": e.get("Patchreste", "0"),
            "flaeche": e.get("Patchflaeche", "0"),
            "hinweis": e.get("Hinweis", ""),
            "datensaetze": u.get("Datensaetze", "?"),
        })
    # Ueber ~3 A ist es kein Scharnier mehr. Solche Werte entstehen,
    # wenn unterschiedlich lange Konstrukte oder nicht vergleichbare
    # Eintraege gegeneinander gerechnet werden -- 11,9 A mit 76 A
    # Patchdurchmesser ist kein Signal, sondern ein Vergleichsfehler.
    # Sie stehen weiter in der Tabelle, aber unten und markiert.
    OBERGRENZE = 3.0
    for z in zeilen:
        if z["signal"] > OBERGRENZE:
            z["hinweis"] = ("ueber %.0f A -- vermutlich kein Scharnier,"
                            " sondern unvergleichbare Eintraege. %s"
                            % (OBERGRENZE, z["hinweis"])).strip()
    zeilen.sort(key=lambda z: (z["signal"] > OBERGRENZE, -z["signal"]))

    rang = {"Gold": 0, "Stark": 1, "Mittel": 2, "Schwach": 3}
    kopf = ("| Rang | UniProt | Signal | Entscheidbar | Patch | Flaeche |"
            " Ligand | Analyt | Hinweis |\n"
            "|---|---|---|---|---|---|---|---|---|\n")
    text = ["# Morgenbericht\n",
            "Sortiert nach Signal. **Entscheidbar** sagt, ob sich ein",
            "Befund absichern laesst, nicht wie gut der Kandidat ist.",
            "Das Band echter Scharniersignale liegt bei 1,4-2,2 A;",
            "alles unter ~0,5 A ist Rauschen.\n",
            "Streichen: Analyten, fuer die es schon Sensoren gibt.",
            "Danach von Hand pruefen: Regel 2, 8, 9, 10.\n", kopf]
    for n, z in enumerate(zeilen, 1):
        text.append("| %d | %s | %.2f | %s (%s DS) | %s | %s | %s | %s | %s |"
                    % (n, z["acc"], z["signal"], z["entscheidbar"],
                       z["datensaetze"], z["patch"], z["flaeche"],
                       z["ligand"], z["analyt"][:40], z["hinweis"]))
    with open(AUSGABE, "w", encoding="utf-8") as ziel:
        ziel.write("\n".join(text) + "\n")

    print("%-4s %-9s %7s %-9s %-6s %-9s %s"
          % ("#", "UniProt", "Signal", "Entsch.", "Patch", "Ligand",
             "Analyt"))
    for n, z in enumerate(zeilen, 1):
        print("%-4d %-9s %7.2f %-9s %-6s %-9s %s"
              % (n, z["acc"], z["signal"], z["entscheidbar"], z["patch"],
                 z["ligand"], z["analyt"][:40]))
    gut = [z for z in zeilen if z["signal"] >= 1.4
           and rang.get(z["entscheidbar"], 9) <= 1]
    print("\n%d Kandidaten, davon %d mit Signal >= 1,4 A UND starker"
          " Kontrolle." % (len(zeilen), len(gut)))
    print("-> %s" % AUSGABE)
    geprueft_md({z["acc"]: z for z in zeilen})
    return 0


if __name__ == "__main__":
    sys.exit(main())
