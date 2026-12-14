#!/usr/bin/env python
"""Selbsttest: laeuft jede Config, gegen die es eine dokumentierte Erwartung gibt.

Zweck ist nicht Code-Abdeckung, sondern dass eine Aenderung an der Pipeline
nicht unbemerkt ein Ergebnis verschiebt, das in NOTES.md als Befund steht.

Die Erwartungen unten sind bewusst zweierlei:

  - Treffer, deren Zahlen in NOTES.md stehen. Aendern die sich, ist entweder
    die Pipeline kaputt oder NOTES.md veraltet -- beides muss auffallen.
  - **Kontrollen, die 0 liefern muessen.** Das sind die wichtigeren. Eine
    Pipeline, die zwischen gleichartigen Ketten etwas findet, ist kaputt,
    egal wie gut ihre Treffer aussehen.

Ausdruecklich NICHT getestet wird config_dctb.json und config_dctb_blindtest.
Deren Ergebnisse (16 Reste z bis 47,6 bzw. 19 Reste z bis 48,8) sind
widerlegte Artefakte; ein Test, der sie erzwingt, wuerde die Pipeline auf
einen Fehler festnageln. Sie bleiben als Lehrstueck im Repo, aber als
Erwartung taugen sie nicht -- getestet wird stattdessen die Gegenprobe, die
denselben Kristall sauber vergleicht und 0 liefern muss.
"""

import re
import subprocess
import sys
from pathlib import Path

WURZEL = Path(__file__).resolve().parent

# config -> (reste, flaeche) des groessten Patches, oder 0 fuer "kein Kern"
SOLL = {
    # --- Kontrollen: muessen 0 liefern ---------------------------------
    "config_dctb_gegenprobe.json": 0,   # beladen gegen unbeladen, ein Kristall
    "config_xylf_gegenprobe.json": 0,   # drei holo-Ketten, ein Kristall
    "config_cmpa.json": 0,              # kein Signal, 0,11-0,24 A
    # --- Treffer: Zahlen stehen so in NOTES.md -------------------------
    "config_bxle.json": (12, 814),      # die Gegenprobe aus CLAUDE.md
    "config_lao.json": (16, 703),
    "config_spud.json": (8, 441),
    # AlgQ1, XylF und CBP melden verkettete Gruppen (45,7 / 32,7 / 42,2 A).
    # Die rohe Zahl ist dokumentiert, die gueltige entsteht erst in
    # build_site.py -- hier wird deshalb die rohe festgehalten, damit eine
    # Verschiebung auffaellt, nicht weil sie ein Epitop waere.
    "config_algq1.json": (15, 962),
    "config_xylf.json": (14, 800),
    "config_cbp.json": (34, 2089),
}

ZEILE = re.compile(r"^Patch 1: .*\((\d+) Reste, (\d+) A\^2\)\s*$", re.M)


def lauf(cfg):
    r = subprocess.run(
        [sys.executable, str(WURZEL / "r1_pipeline.py"), str(WURZEL / cfg)],
        capture_output=True, text=True, errors="replace", cwd=str(WURZEL),
    )
    if r.returncode != 0:
        return None, "Abbruch (exit %d): %s" % (r.returncode, r.stderr.strip()[-200:])
    m = ZEILE.search(r.stdout)
    if m:
        return (int(m.group(1)), int(m.group(2))), None
    if "Kein Kern gefunden" in r.stdout:
        return 0, None
    return None, "weder 'Patch 1:' noch 'Kein Kern gefunden' in der Ausgabe"


def main():
    breit = max(len(c) for c in SOLL)
    fehler = []
    for cfg in sorted(SOLL):
        soll = SOLL[cfg]
        if not (WURZEL / cfg).exists():
            print("%-*s  FEHLT" % (breit, cfg))
            fehler.append("%s fehlt" % cfg)
            continue
        ist, grund = lauf(cfg)
        if grund:
            print("%-*s  FEHLER   %s" % (breit, cfg, grund))
            fehler.append("%s: %s" % (cfg, grund))
            continue
        wie = (lambda v: "kein Kern" if v == 0 else "%d Reste, %d A^2" % v)
        if ist == soll:
            print("%-*s  ok       %s" % (breit, cfg, wie(ist)))
        else:
            print("%-*s  ABWEICHUNG  soll %s, ist %s" % (breit, cfg, wie(soll), wie(ist)))
            fehler.append("%s: soll %s, ist %s" % (cfg, wie(soll), wie(ist)))

    print()
    if fehler:
        print("%d von %d fehlgeschlagen:" % (len(fehler), len(SOLL)))
        for f in fehler:
            print("  -", f)
        print("\nEine Abweichung heisst nicht automatisch 'Pipeline kaputt' --")
        print("sie heisst, dass Ergebnis und NOTES.md auseinanderlaufen. Was von")
        print("beiden falsch ist, entscheidet der Mensch.")
        return 1
    print("Alle %d Erwartungen erfuellt." % len(SOLL))
    return 0


if __name__ == "__main__":
    sys.exit(main())
