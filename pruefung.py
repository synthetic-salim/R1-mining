"""Die Spitzenkandidaten gegen Regel 8 und 10 pruefen.

Der Siebdurchlauf meldet den Patch, wie r1_pipeline ihn mit fest
verdrahteten 12 A clustert. CLAUDE.md Regel 8 sagt, dass das ueber
grosse Proteine getrennte Gruppen zusammenkettet, und Regel 10, dass
ein Patch wertlos ist, der seine eigene Form nicht aendert.

Beides rechnet build_site.ein_kandidat() bereits. Dieses Skript holt
die Zahlen heraus und faellt das Urteil, das daraus folgt:

    verkettet   roher Patch ueber ~25 A Durchmesser -> Flaeche ungueltig
    formgleich  eigen_max unter 0,5 A -> Binder sieht zweimal dasselbe
    zu klein    geprueft unter ~500 A^2 -> passt nicht ins Paratop

Schreibt kandidaten/geprueft.tsv, fortlaufend. Braucht kein Netz,
aber die Strukturen muessen geladen sein.

    python pruefung.py                 # alle aus ergebnisse.tsv
    python pruefung.py --max 20
"""

import csv
import json
import os
import sys
import traceback

import build_site

ZIEL = os.path.join("kandidaten", "geprueft.tsv")
# Frueher 3,0: alles darueber galt als unvergleichbare Eintraege und wurde
# gar nicht geprueft. Die Neuclusterung entscheidet das aber besser als
# eine Zahl -- ein Signal von 5,8 A mit 24 A Patchdurchmesser ist etwas
# anderes als eines mit 70 A. Ueber 3,0 bekommt die Zeile einen Vermerk.
OBERGRENZE = 8.0
VERDACHT_AB = 3.0
MIN_FLAECHE = 500.0
# Regel 11: eine Schwelle, die als "ungefaehr" formuliert ist, darf nicht
# binaer entscheiden. Die Flaeche stand hier als harte 500,0 -- und warf am
# 18.12.2026 Q9CES5 mit 491 A^2 und P19491 mit 479 A^2 raus, also 2 % und
# 4 % darunter. Derselbe Fehler wie XylFs Patch bei 25,1 statt 25,0 A.
# Dieselben 8 % wie beim Durchmesser (27 statt 25), und der knappe Fall
# bleibt in der Begruendung sichtbar statt stillschweigend durchzugehen.
FLAECHE_TOLERANZ = 0.08
EIGEN_MIN = 0.5

# Gruende, die eine Zeile nicht verwerfen, sondern nur markieren.
UNSCHAEDLICH = ("roh", "knapp")


def kandidatenliste():
    pfad = os.path.join("kandidaten", "ergebnisse.tsv")
    if not os.path.exists(pfad):
        sys.exit("kandidaten/ergebnisse.tsv fehlt -- erst durchlauf.py")
    with open(pfad, encoding="utf-8") as datei:
        zeilen = list(csv.DictReader(datei, delimiter="\t"))
    raus = []
    for z in zeilen:
        try:
            signal = float(z["Signal_A"])
        except ValueError:
            continue
        if signal < 1.4 or signal > OBERGRENZE:
            continue          # unter dem Band oder jenseits jeder Deutung
        if int(z.get("Patchreste") or 0) < 1:
            continue          # ohne Patch kein Epitop
        raus.append((z["Config"], signal))
    return raus


def urteil(patch, verkettet):
    gruende = []
    if verkettet:
        gruende.append("roh verkettet")
    if patch is None:
        return "KEIN PATCH", gruende
    if patch["eigen_max"] < EIGEN_MIN:
        gruende.append("formgleich (eigen_max %.2f)" % patch["eigen_max"])
    if patch["flaeche"] < MIN_FLAECHE * (1 - FLAECHE_TOLERANZ):
        gruende.append("zu klein (%.0f A^2)" % patch["flaeche"])
    elif patch["flaeche"] < MIN_FLAECHE:
        gruende.append("knapp unter 500 (%.0f A^2, in der Toleranz)"
                       % patch["flaeche"])
    if patch["durchmesser"] > 27.0:
        gruende.append("noch %.0f A Durchmesser" % patch["durchmesser"])
    return ("BRAUCHBAR" if not [g for g in gruende
                                if not g.startswith(UNSCHAEDLICH)]
            else "VERWORFEN"), gruende


def _verdacht(signal):
    return ("ueber %.0f A -- Vergleichbarkeit der Eintraege pruefen"
            % VERDACHT_AB) if signal > VERDACHT_AB else ""


def main():
    grenze = None
    if "--max" in sys.argv:
        grenze = int(sys.argv[sys.argv.index("--max") + 1])
    liste = kandidatenliste()
    if grenze:
        liste = liste[:grenze]

    # Das Urteil haengt nicht nur an der Config, sondern auch an den
    # Regeln, die es faellen. Haengte der Cache allein am Alter der
    # Config, bliebe nach einer geaenderten Schwelle alles stehen: am
    # 18.12.2026 bekam die Flaeche 8 % Toleranz, und Q9CES5 stand
    # danach immer noch mit "zu klein (491 A^2)" in der Tabelle.
    regeln = max(os.path.getmtime(d) for d in ("pruefung.py",
                                               "build_site.py")
                 if os.path.exists(d))

    # EINMAL vor der Schleife merken: die Tabelle wird nach jedem
    # Kandidaten neu geschrieben, ihr Zeitstempel ist waehrend des Laufs
    # also immer "gerade eben". Wer in der Schleife dagegen vergleicht,
    # prueft genau einen Kandidaten und erklaert den Rest fuer aktuell.
    stand = os.path.getmtime(ZIEL) if os.path.exists(ZIEL) else 0

    schon = {}
    if os.path.exists(ZIEL):
        with open(ZIEL, encoding="utf-8") as datei:
            for z in csv.DictReader(datei, delimiter="\t"):
                schon[z["Config"]] = z

    print("%d Kandidaten im Band, %d schon geprueft\n"
          % (len(liste), len(schon)))

    for nummer, (name, signal) in enumerate(liste, 1):
        pfad_c = os.path.join("vorschlaege", name)
        aktuell = (name in schon
                   and os.path.exists(ZIEL)
                   and os.path.exists(pfad_c)
                   and max(os.path.getmtime(pfad_c), regeln) <= stand)
        if aktuell:
            continue          # unveraendert seit der letzten Pruefung
        pfad = os.path.join("vorschlaege", name)
        if not os.path.exists(pfad):
            pfad = name
        print("[%d/%d] %s" % (nummer, len(liste), name), flush=True)
        try:
            k = build_site.ein_kandidat(pfad)
        except Exception:
            print("    Fehler:\n%s" % traceback.format_exc(limit=1))
            schon[name] = {"Config": name, "Signal": "%.2f" % signal,
                           "Urteil": "FEHLER", "Gruende": "", "Reste": "0",
                           "Flaeche": "0", "Durchm": "", "eigen_max": "",
                           "Ligandabstand": "", "beweglich": ""}
            continue
        if not k:
            continue
        patch = (k.get("patches") or [None])[0]
        u, gruende = urteil(patch, k.get("verkettet"))
        hinweis = _verdacht(signal)
        if hinweis:
            gruende = [hinweis] + gruende
        schon[name] = {
            "Config": name, "Signal": "%.2f" % signal, "Urteil": u,
            "Gruende": "; ".join(gruende),
            "Reste": str(len(patch["reste"])) if patch else "0",
            "Flaeche": "%.0f" % patch["flaeche"] if patch else "0",
            "Durchm": "%.1f" % patch["durchmesser"] if patch else "",
            "eigen_max": "%.2f" % patch["eigen_max"] if patch else "",
            "Ligandabstand": ("%s-%s" % (patch["lig_min"], patch["lig_max"])
                              if patch and patch["lig_min"] is not None
                              else ""),
            "beweglich": ("%s" % patch["beweglich"]
                          if patch and patch["beweglich"] is not None
                          else ""),
        }
        print("    %s  %s Reste, %s A^2, %s A, eigen_max %s  %s"
              % (u, schon[name]["Reste"], schon[name]["Flaeche"],
                 schon[name]["Durchm"], schon[name]["eigen_max"],
                 schon[name]["Gruende"]), flush=True)

        felder = ["Config", "Signal", "Urteil", "Reste", "Flaeche",
                  "Durchm", "eigen_max", "Ligandabstand", "beweglich",
                  "Gruende"]
        with open(ZIEL, "w", encoding="utf-8", newline="") as ziel:
            schreiber = csv.DictWriter(ziel, felder, delimiter="\t")
            schreiber.writeheader()
            for z in schon.values():
                schreiber.writerow({f: z.get(f, "") for f in felder})
    print("\n-> %s" % ZIEL)
    return 0


if __name__ == "__main__":
    sys.exit(main())
