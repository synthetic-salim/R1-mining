"""Warteschlange aus einer Faltungsfamilie fuellen.

Sucht alle Polymer-Einheiten zu einem CATH- oder Pfam-Bezeichner, loest
sie auf UniProt-Ebene auf, zaehlt die Eintraege je Protein und haengt die
aussichtsreichen an warteschlange.txt an.

Gefiltert wird nur nach dem, was spaeter unmoeglich zu heilen ist:

  * Roentgen. NMR und Kryo-EM haben keine Raumgruppe, die Kontrollen in
    triage.py greifen dort nicht.
  * Mindestens zwei Eintraege je Protein. Mit einem einzigen gibt es
    keinen Vergleich.

NICHT gefiltert wird nach Aufloesung -- CLAUDE.md warnt ausdruecklich
davor, weil SpuDs 3TTK mit 2,97 A sonst herausgefallen waere.

BRAUCHT NETZ -- natives Python, nicht die Sandbox.

    python familie.py --cath 3.40.190.10
    python familie.py --pfam PF13407 --max 400
    python familie.py --cath 3.40.190.10 --trocken    # nur zeigen
"""

import json
import os
import sys
import time

import suche

LISTE = "warteschlange.txt"
ORDNER = "kandidaten"


def einheiten_suchen(art, wert, grenze):
    attribut = {
        "cath": "rcsb_polymer_instance_annotation.annotation_lineage.id",
        "pfam": "rcsb_polymer_entity_annotation.annotation_id",
    }[art]
    abfrage = {
        "type": "group", "logical_operator": "and", "nodes": [
            {"type": "terminal", "service": "text",
             "parameters": {"attribute": attribut,
                            "operator": "exact_match", "value": wert}},
            {"type": "terminal", "service": "text",
             "parameters": {"attribute": "exptl.method",
                            "operator": "exact_match",
                            "value": "X-RAY DIFFRACTION"}},
        ]}
    return suche._suche(abfrage, rueckgabe="polymer_entity", grenze=grenze)


FELDER = """
rcsb_id
rcsb_polymer_entity_container_identifiers {
  entry_id
  reference_sequence_identifiers { database_accession database_name } }
rcsb_entity_source_organism { ncbi_scientific_name }
"""


def auf_uniprot(ids, haeppchen=50):
    """{uniprot: {"eintraege": set, "organismus": str}}"""
    proteine = {}
    ohne = 0
    for i in range(0, len(ids), haeppchen):
        teil = ids[i:i + haeppchen]
        frage = ('{ polymer_entities(entity_ids: %s) { %s } }'
                 % (json.dumps(teil), FELDER))
        antwort = suche._post(suche.GRAPHQL, {"query": frage})
        for einheit in (antwort.get("data") or {}).get(
                "polymer_entities") or []:
            if not einheit:
                continue
            kennung = einheit.get(
                "rcsb_polymer_entity_container_identifiers") or {}
            eintrag = kennung.get("entry_id")
            acc = None
            for verweis in kennung.get(
                    "reference_sequence_identifiers") or []:
                if verweis.get("database_name") == "UniProt":
                    acc = verweis.get("database_accession")
                    break
            if not acc:
                ohne += 1
                continue
            quelle = einheit.get("rcsb_entity_source_organism") or [{}]
            eintrag_satz = proteine.setdefault(
                acc, {"eintraege": set(), "organismus": ""})
            eintrag_satz["eintraege"].add(eintrag)
            if not eintrag_satz["organismus"]:
                eintrag_satz["organismus"] = (
                    quelle[0].get("ncbi_scientific_name") or "")
        print("    %d/%d aufgeloest" % (min(i + haeppchen, len(ids)),
                                        len(ids)))
        time.sleep(suche.PAUSE)
    if ohne:
        print("    [i] %d Einheiten ohne UniProt-Verweis uebersprungen"
              % ohne)
    return proteine


def schon_da():
    bekannt = set()
    if os.path.exists(LISTE):
        for roh in open(LISTE, encoding="utf-8"):
            zeile = roh.split("#")[0].strip()
            if zeile:
                bekannt.add(zeile.split()[0].upper())
    if os.path.isdir(ORDNER):
        for datei in os.listdir(ORDNER):
            if datei.endswith(".json") and datei != "uebersicht.json":
                bekannt.add(datei[:-5].upper())
    return bekannt


def main():
    art = wert = None
    for name in ("cath", "pfam"):
        if "--%s" % name in sys.argv:
            art = name
            wert = sys.argv[sys.argv.index("--%s" % name) + 1]
    if not art:
        print(__doc__)
        return 1
    grenze = 2000
    if "--max" in sys.argv:
        grenze = int(sys.argv[sys.argv.index("--max") + 1])
    trocken = "--trocken" in sys.argv

    print("[1] Suche Polymer-Einheiten: %s = %s (Roentgen, max %d) ..."
          % (art.upper(), wert, grenze))
    ids = einheiten_suchen(art, wert, grenze)
    print("    %d Einheiten" % len(ids))
    if not ids:
        print("    nichts gefunden -- Bezeichner pruefen.")
        return 1

    print("[2] Auf UniProt aufloesen ...")
    proteine = auf_uniprot(ids)
    print("    %d verschiedene Proteine" % len(proteine))

    bekannt = schon_da()
    neu = [(acc, satz) for acc, satz in proteine.items()
           if len(satz["eintraege"]) >= 2 and acc.upper() not in bekannt]
    neu.sort(key=lambda x: (-len(x[1]["eintraege"]), x[0]))

    einzeln = sum(1 for s in proteine.values() if len(s["eintraege"]) < 2)
    print("\n%d Proteine mit nur einem Eintrag -- kein Vergleich moeglich,"
          " uebersprungen" % einzeln)
    print("%d schon in Warteschlange oder kandidaten/"
          % sum(1 for a in proteine if a.upper() in bekannt))
    print("%d neu fuer die Warteschlange\n" % len(neu))

    for acc, satz in neu[:25]:
        print("  %-10s %2d Eintraege  %s"
              % (acc, len(satz["eintraege"]), satz["organismus"][:40]))
    if len(neu) > 25:
        print("  ... und %d weitere" % (len(neu) - 25))

    if trocken:
        print("\n--trocken: nichts geschrieben.")
        return 0
    if not neu:
        print("\nNichts anzuhaengen.")
        return 0

    with open(LISTE, "a", encoding="utf-8") as datei:
        datei.write("\n# --- %s %s, %s ---\n"
                    % (art.upper(), wert,
                       time.strftime("%Y-%m-%d")))
        for acc, satz in neu:
            datei.write("%-10s %-8s # %d Eintraege, %s\n"
                        % (acc, acc, len(satz["eintraege"]),
                           satz["organismus"][:40]))
    print("\n%d Zeilen an %s angehaengt." % (len(neu), LISTE))
    print("Weiter mit: python warteschlange.py")
    return 0


if __name__ == "__main__":
    sys.exit(main())
