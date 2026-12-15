#!/usr/bin/env python3
"""Laedt die Strukturdateien nach, die die Configs brauchen.

Die .cif-Dateien liegen nicht im Repo (siehe .gitignore) -- sie sind
oeffentliche PDB-Eintraege und damit reproduzierbar. Dieses Skript liest die
config_*.json, sammelt daraus alle Dateinamen, die wie eine PDB-ID aussehen,
und holt sie von der RCSB in den jeweiligen "ordner".

    python fetch_structures.py          # alle Configs
    python fetch_structures.py config_xylf.json config_spud.json
    python fetch_structures.py --force  # auch schon vorhandene neu laden

Was NICHT geholt werden kann: Dateien, die nicht nach einer PDB-ID benannt
sind -- etwa superponierte AHoJ-Ableitungen (cndt_*_aligned_to_*.cif.gz,
query_*.cif.gz), die von AHoJ neu erzeugt werden muessen. Das Skript sagt es,
statt es zu verschweigen. Aktuell ist keine Config davon betroffen: alle
config_*.json nennen reine PDB-IDs und sind vollstaendig holbar.

Nur Standardbibliothek.
"""

import glob
import json
import os
import re
import sys
import time
import urllib.error
import urllib.request

URL = "https://files.rcsb.org/download/{}.cif"

# 4 Zeichen, erstes eine Ziffer -- die PDB-ID-Form. Bewusst streng, damit
# nichts anderes versehentlich als ID durchgeht.
IST_PDB_ID = re.compile(r"^([0-9][0-9a-zA-Z]{3})\.cif$")


def sammle(configs):
    """{(ordner, dateiname): pdb_id} plus Liste der nicht holbaren Dateien."""
    holbar, fremd = {}, []
    for pfad in configs:
        with open(pfad) as f:
            cfg = json.load(f)
        ordner = cfg.get("ordner", ".")
        for s in cfg.get("strukturen", {}).values():
            datei = s["datei"]
            m = IST_PDB_ID.match(datei)
            if m:
                holbar[(ordner, datei)] = m.group(1).lower()
            else:
                fremd.append((os.path.basename(pfad), ordner, datei))
    return holbar, fremd


def lade(pdb_id, ziel, versuche=3):
    """Mit Wiederholung: files.rcsb.org drosselt bei Stapellaeufen.

    Am 14.12.2026 scheiterten 165 Configs hintereinander restlos, einzeln
    lief derselbe Download sofort. Nicht das Netz, sondern die Frequenz.
    """
    req = urllib.request.Request(
        URL.format(pdb_id), headers={"User-Agent": "r1-pipeline-fetch/1.0"}
    )
    for versuch in range(versuche):
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                daten = r.read()
            break
        except (urllib.error.URLError, OSError):
            if versuch == versuche - 1:
                raise
            time.sleep(3 * (versuch + 1))
    # Erst vollstaendig lesen, dann schreiben -- so bleibt bei einem Abbruch
    # keine halbe Datei liegen, die das naechste Mal als "vorhanden" gilt.
    with open(ziel, "wb") as f:
        f.write(daten)
    return len(daten)


def main(argv):
    force = "--force" in argv
    configs = [a for a in argv if a.endswith(".json")]
    if not configs:
        configs = sorted(glob.glob("config_*.json"))
    if not configs:
        sys.exit("keine config_*.json gefunden")

    holbar, fremd = sammle(configs)
    if not holbar and not fremd:
        sys.exit("keine Strukturen in den Configs")

    fehler = 0
    for (ordner, datei), pdb_id in sorted(holbar.items()):
        ziel = os.path.join(ordner, datei)
        if os.path.exists(ziel) and not force:
            print(f"  = {ziel}")
            continue
        os.makedirs(ordner, exist_ok=True)
        try:
            n = lade(pdb_id, ziel)
        except (urllib.error.URLError, OSError) as e:
            print(f"  ! {ziel}: {e}")
            fehler += 1
        else:
            print(f"  + {ziel}  ({n} bytes)")
            time.sleep(0.4)      # hoeflich bleiben, siehe lade()

    if fremd:
        print("\nNicht von der PDB holbar -- muessen aus einem AHoJ-Lauf kommen:")
        for cfg, ordner, datei in fremd:
            print(f"  {cfg}: {os.path.join(ordner, datei)}")

    if fehler:
        sys.exit(f"\n{fehler} Datei(en) fehlgeschlagen")


if __name__ == "__main__":
    main(sys.argv[1:])
