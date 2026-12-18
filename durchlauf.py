"""Alle Config-Vorschlaege aus vorschlaege/ rechnen und die Zahlen sammeln.

Siebdurchlauf, kein Befund. Die Configs aus config_bauen.py sind
ungeprueft; was hier herauskommt, ist eine Vorsortierung und gehoert
NICHT nach NOTES.md. Was man den Zahlen trauen darf:

  * Ein grosses Signal ist ein Hinweis, der von Hand nachzupruefen ist
    (CLAUDE.md Regel 2, 8, 9, 10).
  * Ein kleines Signal kann ein Heuristikfehler sein. Steht eine offene
    Struktur faelschlich in holo, faellt das Signal zu klein aus. Der
    Fehler geht also nach unten, nicht nach oben -- fuer ein Sieb die
    harmlose Richtung, aber ein Ausschluss ist es nicht.

BRAUCHT NETZ fuer den Download. Danach rechnet es offline.

    python durchlauf.py                  # alles in vorschlaege/
    python durchlauf.py config_x.json    # bestimmte
    python durchlauf.py --ohne-download  # Strukturen liegen schon da
"""

import csv
import glob
import json
import os
import re
import subprocess
import sys
import time

ERGEBNISSE = os.path.join("kandidaten", "ergebnisse.tsv")


def rangfolge_lesen(pfad):
    """{"3ma0 A": 1.78, ...} aus der DDM-Rangfolge des Reports."""
    if not os.path.exists(pfad):
        return {}
    text = open(pfad, encoding="utf-8", errors="replace").read()
    block = re.search(r"DDM-Rangfolge.*?\n(.*?)\n\s*\n", text, re.S)
    if not block:
        return {}
    werte = {}
    for zeile in block.group(1).splitlines():
        treffer = re.match(r"\s*(\S+)\s+(\S+)\s+(\S+)\s+([\d.]+)\s+"
                           r"([\d.]+)", zeile)
        if treffer:
            werte["%s %s" % (treffer.group(1), treffer.group(2))] = float(
                treffer.group(4))
    return werte


def report_lesen(pfad, holo=None):
    """Die paar Zahlen, auf die es beim Sieben ankommt.

    Ohne `holo` ist "Signal" die groesste Abweichung IRGENDEINER Kette --
    und damit keine Signalzahl. Am 14.12.2026 kam so bei LAO 7,10 A
    heraus (ein 144-Reste-Fragment in null), bei Q63226 12,90 A (ein
    Fusionskonstrukt in null) und bei H7BRJ8 3,95 A (eine ligandenfreie
    Kette in einem anderen Zustand), waehrend die beladenen Ketten bei
    2,2, bzw. 1,15 A standen. Das Signal ist, was die beladenen Ketten
    gegen die Referenz zeigen; alles andere gehoert in den Nenner oder
    gar nicht in die Config.
    """
    if not os.path.exists(pfad):
        return None
    text = open(pfad, encoding="utf-8", errors="replace").read()
    werte = {"signal": 0.0, "sn": "", "patch_reste": 0, "patch_flaeche": 0,
             "durchmesser": "", "verkettet": False}

    # Groesstes "mittel" der holo-Ketten aus der DDM-Rangfolge
    tabelle = re.search(r"DDM-Rangfolge.*?\n(.*?)\n\s*\n", text, re.S)
    if tabelle:
        for zeile in tabelle.group(1).splitlines():
            treffer = re.match(r"\s*(\S+)\s+(\S+)\s+(\S+)\s+([\d.]+)\s+"
                               r"([\d.]+)", zeile)
            if not treffer:
                continue
            kette = "%s %s" % (treffer.group(1), treffer.group(2))
            if holo and kette not in holo:
                continue
            werte["signal"] = max(werte["signal"], float(treffer.group(4)))

    treffer = re.search(r"Signal/Rauschen:\s*([\d.]+)", text)
    if treffer:
        werte["sn"] = treffer.group(1)

    treffer = re.search(r"Patch 1:\s*(\d+) Reste", text)
    if treffer:
        werte["patch_reste"] = int(treffer.group(1))
    treffer = re.search(r"Patchflaeche:\s*(\d+)", text)
    if treffer:
        werte["patch_flaeche"] = int(treffer.group(1))
    treffer = re.search(r"Durchmesser ([\d.]+) A", text)
    if treffer:
        werte["durchmesser"] = treffer.group(1)
        werte["verkettet"] = "verkettet" in text
    return werte


def einen_rechnen(config_pfad, ohne_download):
    name = os.path.basename(config_pfad)
    print("=" * 60)
    print(name)
    try:
        cfg = json.load(open(config_pfad, encoding="utf-8"))
    except Exception as fehler:
        print("  Config unlesbar: %s" % fehler)
        return None
    if not cfg.get("holo"):
        print("  holo ist leer -- nichts zu rechnen."
              " (Konformation von Hand zuordnen.)")
        return {"name": name, "hinweis": "holo leer"}

    if not ohne_download:
        ergebnis = subprocess.run(
            [sys.executable, "fetch_structures.py", config_pfad],
            capture_output=True, text=True)
        if ergebnis.returncode != 0:
            # Die Fehlerzeilen von fetch_structures beginnen mit "!" und
            # stehen mitten in der Ausgabe -- das Ende zu zeigen hilft
            # nicht, da steht nur die Zusammenfassung.
            text = (ergebnis.stdout or "") + (ergebnis.stderr or "")
            zeilen = [z.strip() for z in text.splitlines()
                      if z.strip().startswith("!")]
            print("  Download fehlgeschlagen:")
            for z in (zeilen[:3] or text.strip().splitlines()[-3:]):
                print("    %s" % z[:200])
            return {"name": name, "hinweis": "Download fehlgeschlagen"}

    ergebnis = subprocess.run(
        [sys.executable, "r1_pipeline.py", config_pfad],
        capture_output=True, text=True)
    if ergebnis.returncode != 0:
        kurz = (ergebnis.stderr or ergebnis.stdout).strip().splitlines()
        print("  Lauf fehlgeschlagen: %s" % (kurz[-1] if kurz else "?"))
        return {"name": name, "hinweis": "Lauf fehlgeschlagen"}

    # Zweiter Durchgang: holo aus der gemessenen Rangfolge neu setzen,
    # falls der erste alle beladenen Ketten hineingeworfen hat. Eine
    # beladene, aber offene Kette verwaessert sonst das composite-
    # Kriterium und drueckt das Signal nach unten.
    if "vorlaeufig alle beladenen" in str(cfg.get("notiz", "")):
        rang = rangfolge_lesen(cfg.get("ausgabe", ""))
        kandidaten = {k: v for k, v in rang.items() if k in cfg["holo"]}
        if kandidaten:
            groesste = max(kandidaten.values())
            neu_holo = [k for k, v in kandidaten.items()
                        if v >= 0.6 * groesste and v >= 0.5]
            if neu_holo and sorted(neu_holo) != sorted(cfg["holo"]):
                print("  holo neu gesetzt: %d von %d Ketten bewegen sich"
                      " (max %.2f A)"
                      % (len(neu_holo), len(cfg["holo"]), groesste))
                cfg["holo"] = neu_holo
                json.dump(cfg, open(config_pfad, "w", encoding="utf-8"),
                          indent=2, ensure_ascii=True)
                ergebnis = subprocess.run(
                    [sys.executable, "r1_pipeline.py", config_pfad],
                    capture_output=True, text=True)

    werte = report_lesen(cfg.get("ausgabe", ""), cfg.get("holo"))
    if not werte:
        print("  Kein Report unter %s" % cfg.get("ausgabe"))
        return {"name": name, "hinweis": "kein Report"}

    werte["name"] = name
    werte["hinweis"] = ("Patch verkettet, Flaeche ungueltig"
                        if werte["verkettet"] else "")
    print("  Signal %.2f A | Patch %d Reste, %d A^2 | Durchm. %s"
          % (werte["signal"], werte["patch_reste"], werte["patch_flaeche"],
             werte["durchmesser"] or "?"))
    if werte["verkettet"]:
        print("  [!] Durchmesser ueber ~25 A -- Flaeche erst nach"
              " Neuclustern gueltig (Regel 8).")
    return werte


SPALTEN = ["Config", "Signal_A", "S/N", "Patchreste", "Patchflaeche",
           "Durchmesser", "Hinweis"]


def _tabelle_lesen():
    """Die Tabelle, wie sie auf der Platte steht: {Config: Zeile}."""
    if not os.path.exists(ERGEBNISSE):
        return {}
    with open(ERGEBNISSE, encoding="utf-8") as quelle:
        return {z["Config"]: z
                for z in csv.DictReader(quelle, delimiter="\t")
                if z.get("Config")}


def tabelle_schreiben(zeilen):
    """Nach JEDEM Kandidaten schreiben, nicht erst am Ende.

    Ein Stapellauf ueber 165 Kandidaten wird unterbrochen -- durch
    Strg+C, ein zugeklapptes Notebook, ein weggebrochenes WLAN. Wer erst
    zum Schluss schreibt, verliert dann alles und kann waehrenddessen
    auch nicht nachsehen, wie weit es ist.

    Und zusammengefuehrt, nicht ueberschrieben: ein Lauf kennt nur seine
    eigenen Configs. Mit "w" und nur diesen Zeilen schneidet ein Teillauf
    die Tabelle auf seine Laenge zusammen -- nach dem Einzellauf fuer
    config_q07820.json stand genau eine Zeile von 165 drin, und die
    anderen 164 mussten aus den Reports zurueckgelesen werden
    (14.12.2026). Der frische Wert gewinnt, alles andere bleibt stehen.
    """
    os.makedirs("kandidaten", exist_ok=True)
    alle = _tabelle_lesen()
    for z in zeilen:
        alle[z["name"]] = {
            "Config": z["name"],
            "Signal_A": "%.2f" % z.get("signal", 0),
            "S/N": z.get("sn", "") or "",
            "Patchreste": "%d" % z.get("patch_reste", 0),
            "Patchflaeche": "%d" % z.get("patch_flaeche", 0),
            "Durchmesser": z.get("durchmesser", "") or "",
            "Hinweis": z.get("hinweis", "") or "",
        }

    def nach_signal(zeile):
        try:
            return -float(zeile.get("Signal_A") or 0)
        except ValueError:
            return 0.0

    with open(ERGEBNISSE, "w", encoding="utf-8", newline="") as ziel:
        ziel.write("\t".join(SPALTEN) + "\n")
        for zeile in sorted(alle.values(), key=nach_signal):
            ziel.write("\t".join(str(zeile.get(s) or "")
                                  for s in SPALTEN) + "\n")


def main():
    ohne_download = "--ohne-download" in sys.argv
    configs = [a for a in sys.argv[1:] if a.endswith(".json")]
    if not configs:
        configs = sorted(glob.glob(os.path.join("vorschlaege",
                                        "config_*.json")))
    if not configs:
        print("Nichts in vorschlaege/ -- erst warteschlange.py laufen lassen.")
        return 1

    print("%d Configs\n" % len(configs))
    zeilen = []
    for nummer, pfad in enumerate(configs, 1):
        print("[%d/%d]" % (nummer, len(configs)), end=" ")
        werte = einen_rechnen(pfad, ohne_download)
        if not ohne_download:
            time.sleep(1.0)      # Stapellauf nicht in die Drosselung treiben
        if werte:
            zeilen.append(werte)
            tabelle_schreiben(zeilen)

    tabelle_schreiben(zeilen)
    zeilen.sort(key=lambda z: -z.get("signal", 0))

    print("\n%-34s %7s %8s %6s %7s"
          % ("Config", "Signal", "Patch", "Reste", "Flaeche"))
    for z in zeilen:
        print("%-34s %7.2f %8s %6d %7d"
              % (z["name"][:34], z.get("signal", 0), z.get("sn", "-"),
                 z.get("patch_reste", 0), z.get("patch_flaeche", 0)))
    print("\n-> %s" % ERGEBNISSE)
    print("Ueber ~1.4 A liegt das Band echter Scharniersignale. Alles"
          " darueber von Hand nachpruefen,\nbevor es irgendwo als Befund"
          " auftaucht.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
