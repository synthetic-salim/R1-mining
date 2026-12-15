"""Kandidatensuche: alle PDB-Eintraege zu einer UniProt-ID sammeln.

Schritt 1 der Vorpruefung aus CLAUDE.md Regel 5. Beantwortet die Frage,
die vor jeder Strukturarbeit steht: Gibt es genug unabhaengige Kristalle
desselben Zustands, um spaeter eine Nullverteilung zu bilden?

Schreibt kandidaten/<acc>.json. Wertet nicht, das macht triage.py.

BRAUCHT NETZ -- laeuft nicht in der Sandbox, sondern im nativen Python.
Nur Standardbibliothek.

    python suche.py P37387
    python suche.py 3MA0          # PDB-ID wird zur UniProt aufgeloest
"""

import glob
import json
import os
import sys
import time
import urllib.error
import urllib.request

SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
UNIPROT = "https://rest.uniprot.org/uniprotkb/%s.json?fields=sequence"
UNISAVE = "https://rest.uniprot.org/unisave/%s?format=fasta"
GRAPHQL = "https://data.rcsb.org/graphql"
ORDNER = "kandidaten"
PAUSE = 0.2


def _post(url, nutzlast):
    daten = json.dumps(nutzlast).encode()
    anfrage = urllib.request.Request(
        url, data=daten, headers={"Content-Type": "application/json"})
    for versuch in range(3):
        try:
            with urllib.request.urlopen(anfrage, timeout=60) as antwort:
                return json.load(antwort)
        except urllib.error.HTTPError as fehler:
            if fehler.code == 204:          # Search API: keine Treffer
                return {}
            if versuch == 2:
                raise
        except urllib.error.URLError:
            if versuch == 2:
                raise
        time.sleep(2 * (versuch + 1))
    return {}


def _hole(url):
    """GET als JSON. Gibt None zurueck, statt den Lauf abzubrechen."""
    anfrage = urllib.request.Request(
        url, headers={"User-Agent": "R1-Mining (Strukturscreening, "
                                    "Standardbibliothek)"})
    for versuch in range(3):
        try:
            with urllib.request.urlopen(anfrage, timeout=60) as antwort:
                return json.load(antwort)
        except (urllib.error.HTTPError, urllib.error.URLError, ValueError):
            if versuch == 2:
                return None
            time.sleep(2 * (versuch + 1))
    return None


def _hole_text(url):
    """GET als Text. Wie _hole, nur ohne JSON."""
    anfrage = urllib.request.Request(
        url, headers={"User-Agent": "R1-Mining (Strukturscreening, "
                                    "Standardbibliothek)"})
    for versuch in range(3):
        try:
            with urllib.request.urlopen(anfrage, timeout=60) as antwort:
                return antwort.read().decode("utf-8", "replace")
        except (urllib.error.HTTPError, urllib.error.URLError):
            if versuch == 2:
                return ""
            time.sleep(2 * (versuch + 1))
    return ""


def uniprot_laenge(acc):
    """Laenge der hinterlegten UniProt-Sequenz, oder 0.

    Der einzige Laengenmassstab, der nicht davon abhaengt, was gerade in
    der PDB liegt. Konstruktlaengen tun das: bei MBP sind die meisten der
    362 Datensaetze Fusionen, bei anderen Proteinen liegen vor allem
    kurze Fragmente oder Peptidkomplexe. Wer gegen den haeufigsten Wert
    prueft, sortiert dann das Protein aus statt der Ausreisser -- am
    14.12.2026 bei O60895 (haeufigste Laenge 91, UniProt 175) und Q07820
    (157 gegen 350) aufgelaufen.

    Die Zahl ist die Vorstufe MIT Signalpeptid; ein Konstrukt ist also
    regelmaessig etwas kuerzer (LAO 238 gegen 260). Wer damit prueft,
    braucht entsprechend Spielraum.
    """
    daten = _hole(UNIPROT % acc.upper())
    laenge = int((daten.get("sequence") or {}).get("length") or 0) \
        if daten else 0
    if laenge:
        return laenge

    # Geloeschte TrEMBL-Eintraege. Der Eintrag existiert noch, traegt aber
    # keine Sequenz mehr -- das Archiv hat sie. Betraf am 14.12.2026 fuenf
    # von 186 Accessions, darunter AlgQ1 (Q9KWT6, 526 Reste) und Q9KWT5,
    # also ausgerechnet die bestbelegten Kandidaten der Serie.
    text = _hole_text(UNISAVE % acc.upper())
    if not text:
        return 0
    satz = [s for s in text.split(">") if s.strip()]
    if not satz:
        return 0
    return len("".join(satz[0].splitlines()[1:]).strip())


def _suche(abfrage, rueckgabe="entry", grenze=2000):
    nutzlast = {
        "query": abfrage,
        "return_type": rueckgabe,
        "request_options": {"paginate": {"start": 0, "rows": grenze},
                            "results_content_type": ["experimental"]},
    }
    antwort = _post(SEARCH, nutzlast)
    return [t["identifier"] for t in antwort.get("result_set", [])]


def ueber_uniprot(acc):
    """Eintraege, die ihre Referenz als UNP fuehren.

    Untersaehlt bekanntermassen -- bei AlgQ1 fehlten 1Y3N und 1Y3P.
    Deshalb unten die Sequenzsuche als zweites Netz.
    """
    return _suche({
        "type": "terminal", "service": "text",
        "parameters": {
            "attribute": "rcsb_polymer_entity_container_identifiers."
                         "reference_sequence_identifiers.database_accession",
            "operator": "exact_match", "value": acc},
    })


def ueber_sequenz(sequenz, identitaet=0.95):
    """Zweites Netz: Sequenzaehnlichkeit statt Datenbankverweis."""
    if not sequenz:
        return []
    return _suche({
        "type": "terminal", "service": "sequence",
        "parameters": {"evalue_cutoff": 0.1,
                       "identity_cutoff": identitaet,
                       "sequence_type": "protein",
                       "value": sequenz},
    })


FELDER = """
rcsb_id
struct { title }
exptl { method }
rcsb_entry_info { resolution_combined }
symmetry { space_group_name_H_M }
cell { length_a length_b length_c angle_alpha angle_beta angle_gamma }
diffrn_detector { pdbx_collection_date }
polymer_entities {
  rcsb_id
  entity_poly { pdbx_seq_one_letter_code_can }
  rcsb_polymer_entity_container_identifiers {
    auth_asym_ids
    reference_sequence_identifiers { database_accession database_name } } }
nonpolymer_entities {
  rcsb_id
  nonpolymer_comp { chem_comp { id name formula_weight } }
  rcsb_nonpolymer_entity_container_identifiers { auth_asym_ids } }
branched_entities {
  rcsb_id
  rcsb_branched_entity { pdbx_description }
  rcsb_branched_entity_container_identifiers {
    auth_asym_ids chem_comp_monomers } }
"""

# Ohne branched_entities, falls das Schema die Felder anders nennt.
FELDER_SCHMAL = FELDER[:FELDER.index("branched_entities")]


def einzelheiten(ids, haeppchen=40):
    """Alles, was die Triage braucht, in wenigen Abfragen."""
    raus = []
    for i in range(0, len(ids), haeppchen):
        teil = ids[i:i + haeppchen]
        frage = ('{ entries(entry_ids: %s) { %s } }'
                 % (json.dumps(teil), FELDER))
        antwort = _post(GRAPHQL, {"query": frage})
        if antwort.get("errors") and not _post.__dict__.get("schmal"):
            print("    [!] GraphQL meckert, versuche ohne branched_entities:")
            for fehler in antwort["errors"][:2]:
                print("        %s" % str(fehler.get("message"))[:120])
            _post.__dict__["schmal"] = True
            frage = ('{ entries(entry_ids: %s) { %s } }'
                     % (json.dumps(teil), FELDER_SCHMAL))
            antwort = _post(GRAPHQL, {"query": frage})
        eintraege = (antwort.get("data") or {}).get("entries") or []
        raus.extend(e for e in eintraege if e)
        print("    %d/%d Eintraege geholt" % (len(raus), len(ids)))
        time.sleep(PAUSE)
    return raus


def uniprot_von_pdb(pdb_id):
    frage = ('{ entries(entry_ids: ["%s"]) { polymer_entities { '
             'rcsb_polymer_entity_container_identifiers { '
             'reference_sequence_identifiers { database_accession '
             'database_name } } } } }' % pdb_id.upper())
    antwort = _post(GRAPHQL, {"query": frage})
    eintraege = (antwort.get("data") or {}).get("entries") or []
    for eintrag in eintraege:
        for einheit in eintrag.get("polymer_entities") or []:
            kennung = einheit.get(
                "rcsb_polymer_entity_container_identifiers") or {}
            for verweis in kennung.get(
                    "reference_sequence_identifiers") or []:
                if verweis.get("database_name") == "UniProt":
                    return verweis.get("database_accession")
    return None


def sequenz_von(eintraege, acc):
    """Eine Sequenz als Saatgut fuer die Sequenzsuche."""
    for eintrag in eintraege:
        for einheit in eintrag.get("polymer_entities") or []:
            kennung = einheit.get(
                "rcsb_polymer_entity_container_identifiers") or {}
            treffer = any(
                v.get("database_accession") == acc
                for v in kennung.get("reference_sequence_identifiers") or [])
            if treffer:
                poly = einheit.get("entity_poly") or {}
                seq = poly.get("pdbx_seq_one_letter_code_can")
                if seq and len(seq) > 50:
                    return seq.replace("\n", "")
    return None


def sammle(acc):
    print("[1] Suche ueber UniProt-Verweis ...")
    ids = ueber_uniprot(acc)
    print("    %d Eintraege" % len(ids))

    if not ids:
        print("    nichts gefunden -- stimmt die Accession?")
        return None

    print("[2] Einzelheiten holen ...")
    eintraege = einzelheiten(ids)

    saat = sequenz_von(eintraege, acc)
    print("[3] Zweites Netz: Sequenzsuche (gegen die Untersaehlung) ...")
    weitere = [i for i in ueber_sequenz(saat) if i not in set(ids)]

    # Das Netz soll einzelne fehlende Eintraege fangen, nicht eine ganze
    # Faltungsfamilie. Bei DctB kamen am 14.12.2026 fuenf UniProt-Treffer
    # und 1417 Sequenztreffer zurueck -- das war keine Untersaehlung mehr,
    # das war ein anderes Problem. Lieber nichts dazunehmen als Muell.
    GRENZE = max(25, 3 * len(ids))
    if len(weitere) > GRENZE:
        print("    [!] %d zusaetzliche Treffer bei nur %d ueber UniProt --"
              " das ist keine Untersaehlung, sondern eine unselektive"
              " Suche." % (len(weitere), len(ids)))
        print("        Zweitnetz verworfen. Falls dir ein Eintrag fehlt,"
              " von Hand nachtragen.")
        weitere = []

    if weitere:
        print("    %d Eintraege, die der UniProt-Verweis nicht hatte: %s"
              % (len(weitere), ", ".join(sorted(weitere))))
        eintraege.extend(einzelheiten(weitere))
    else:
        print("    keine zusaetzlichen")

    print("[4] UniProt-Sequenzlaenge ...")
    laenge = uniprot_laenge(acc)
    print("    %s" % ("%d Reste" % laenge if laenge else
                      "nicht zu holen -- Laengenpruefung faellt auf die "
                      "haeufigste Konstruktlaenge zurueck"))

    os.makedirs(ORDNER, exist_ok=True)
    ziel = os.path.join(ORDNER, "%s.json" % acc)
    with open(ziel, "w", encoding="utf-8") as datei:
        json.dump({"uniprot": acc,
                   "uniprot_laenge": laenge,
                   "ueber_uniprot": sorted(ids),
                   "ueber_sequenz": sorted(weitere),
                   "eintraege": eintraege}, datei, indent=1)
    print("\n%d Eintraege -> %s" % (len(eintraege), ziel))
    return ziel


def laengen_nachtragen():
    """uniprot_laenge in vorhandene kandidaten/*.json eintragen.

    Fuer die Dateien aus der Zeit, als die Laenge noch nicht mitgeholt
    wurde. Aendert sonst nichts an ihnen.
    """
    pfade = sorted(glob.glob(os.path.join(ORDNER, "*.json")))
    offen = []
    for pfad in pfade:
        try:
            daten = json.load(open(pfad, encoding="utf-8"))
        except ValueError:
            continue
        if not daten.get("uniprot") or daten.get("uniprot_laenge"):
            continue
        offen.append((pfad, daten))
    print("%d Dateien, %d ohne Laenge" % (len(pfade), len(offen)))
    fehlt = []
    for nummer, (pfad, daten) in enumerate(offen, 1):
        acc = daten["uniprot"]
        laenge = uniprot_laenge(acc)
        if not laenge:
            fehlt.append(acc)
        daten["uniprot_laenge"] = laenge
        with open(pfad, "w", encoding="utf-8") as datei:
            json.dump(daten, datei, indent=1)
        print("  [%d/%d] %-12s %s" % (nummer, len(offen), acc,
                                      "%d Reste" % laenge if laenge
                                      else "NICHT GEFUNDEN"))
        time.sleep(PAUSE)
    if fehlt:
        print("\nOhne Laenge geblieben: %s" % ", ".join(fehlt))
    return 0


def main():
    if len(sys.argv) != 2:
        print(__doc__)
        return 1
    if sys.argv[1] == "--laengen":
        return laengen_nachtragen()
    kennung = sys.argv[1].strip()
    if len(kennung) == 4 and kennung[0].isdigit():
        print("[0] PDB-ID %s -> UniProt ..." % kennung.upper())
        acc = uniprot_von_pdb(kennung)
        if not acc:
            print("    keine UniProt-Referenz gefunden")
            return 1
        print("    %s" % acc)
    else:
        acc = kennung.upper()
    return 0 if sammle(acc) else 1


if __name__ == "__main__":
    sys.exit(main())
