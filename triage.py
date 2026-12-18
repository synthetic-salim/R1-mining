"""Triage: aus kandidaten/<acc>.json ablesen, ob sich Strukturarbeit lohnt.

Setzt CLAUDE.md Regel 3, 4 und 5 um, bevor eine Config geschrieben wird:

  Regel 3  Beladung pro KETTE bestimmen, nicht pro Datei.
  Regel 4  null braucht mindestens 3 Ketten im gleichen Zustand.
  Regel 5  Der Nenner muss dieselbe Variationsquelle enthalten wie der
           Zaehler. KEIN Tor mehr -- die meisten Proteine haben nur zwei
           oder drei Strukturen, daran wuerde fast alles scheitern. Statt
           ja/nein stuft die Triage ein, WIE STARK die verfuegbare
           Kontrolle ist, und benennt, was ihr fehlt. Entscheiden tut
           der Mensch.

Zwei Fallen aus der Serie sind eingebaut:
  - Mehrere Eintraege sind nicht mehrere Kristalle. Zusammengefasst wird
    ueber Messdatum + Raumgruppe + Zelle (CBP: 1ZU0 und 4GFR sind einer).
  - Puffer- und Kryobestandteile sind keine Liganden (PUFFER unten).

Braucht kein Netz, nur die JSON aus suche.py. Nur Standardbibliothek.

    python triage.py P37387
    python triage.py                 # alle kandidaten/*.json
"""

import glob
import json
import os
import sys

ORDNER = "kandidaten"

# Was in Kristallen herumliegt, ohne der Ligand zu sein. Nicht vollstaendig
# und auch nicht vollstaendig richtig: ein Phosphat KANN der Analyt sein.
# Deshalb druckt der Bericht sie weiter mit, nur unter "ignoriert".
# Zwei Nachtraege vom 18.12.2026, beide dieselbe Luecke: der Stoff stand
# drin, einer seiner Codes nicht (Regel 2 -- Codes aus dem Gedaechtnis sind
# falsch). PG4 ist Tetraethylenglykol, also dieselbe Reihe wie PEG, PGE,
# 1PE und P6G; es war in zwei Configs der HAUPT-Ligand und sortierte damit
# Q9CES5 nach einem Kryoschutzmittel statt nach Asparagin. TLA ist die
# L-Weinsaeure zum schon gelisteten D-Isomer TAR, Haupt-Ligand in drei
# weiteren. Ein Puffer als Analyt heisst: die Toepfe sind nach etwas
# sortiert, das mit dem Protein nichts zu tun hat.
PUFFER = {
    "HOH", "DOD", "PO4", "SO4", "GOL", "EDO", "PEG", "PGE", "1PE", "P6G",
    "PG4", "7PE", "P33", "XPE", "ETE", "PE4", "PE5", "PG0",
    "MPD", "DMS", "ACT", "ACY", "FMT", "TRS", "MES", "EPE", "BTB", "CIT",
    "TAR", "TLA", "MLI", "IMD", "BME", "DTT", "AZI", "NO3", "CO3", "SCN",
    "CL", "BR", "IOD", "F", "NA", "K", "LI", "CS", "RB", "MG", "CA", "ZN",
    "MN", "FE", "FE2", "NI", "CU", "CD", "HG", "PT", "AU", "SR", "BA",
    "UNX", "UNL",
}


ANALYTEN = os.path.join("kandidaten", "analyten.tsv")
_ausnahme_cache = {}


def ausnahmen(acc):
    """Codes, die fuer DIESEN Kandidaten Analyt sind statt Puffer.

    Die PUFFER-Liste ist global, die Frage ist es nicht: FE und CO3 sind
    Puffer bei einem Zuckerbindeprotein und der Analyt bei einem
    Transferrin, PO4 ist Puffer ueberall ausser bei einem
    Phosphatbindeprotein. Am 18.12.2026 hat die Liste deshalb sechs
    Kandidaten der Serie stillschweigend als "kein Ligand" verworfen --
    darunter FutA2 (Q55835), wo 2VOZ ausdruecklich "Apo FutA2" heisst und
    2VP1 "Fe-FutA2", also ein sauberes apo/holo-Paar.

    Global aus PUFFER streichen waere falsch: dann stehen in jeder zweiten
    Config Eisen- und Phosphationen aus der Kristallisation als Analyt.
    Darum eine Ausnahme je Kandidat, mit Begruendung, in
    kandidaten/analyten.tsv -- die ueberlebt auch den naechsten Sieblauf.
    """
    if not acc:
        return frozenset()
    acc = acc.upper()
    if acc in _ausnahme_cache:
        return _ausnahme_cache[acc]
    codes = set()
    if os.path.exists(ANALYTEN):
        with open(ANALYTEN, encoding="utf-8") as datei:
            for zeile in datei:
                if zeile.startswith("#") or not zeile.strip():
                    continue
                teile = zeile.rstrip("\n").split("\t")
                if len(teile) >= 2 and teile[0].strip().upper() == acc:
                    codes.update(c.strip().upper()
                                 for c in teile[1].split(",") if c.strip())
    _ausnahme_cache[acc] = frozenset(codes)
    return _ausnahme_cache[acc]


def _zelle(eintrag):
    c = eintrag.get("cell") or {}
    werte = [c.get(k) for k in ("length_a", "length_b", "length_c",
                                "angle_alpha", "angle_beta", "angle_gamma")]
    return tuple(round(w, 1) if isinstance(w, (int, float)) else None
                 for w in werte)


def _datum(eintrag):
    for d in eintrag.get("diffrn_detector") or []:
        wert = d.get("pdbx_collection_date")
        if wert:
            return wert[:10]
    return None


def _aufloesung(eintrag):
    werte = (eintrag.get("rcsb_entry_info") or {}).get("resolution_combined")
    return werte[0] if werte else None


def ketten_zustand(eintrag, acc=None):
    """{kette: {ligandcodes}} -- nur Nicht-Puffer, Regel 3.

    Mit acc nur die Ketten DIESES Proteins. Ohne diese Einschraenkung
    sammelt man bei einem Komplex die Ketten der Partner mit ein: 2I58
    hat A,B fuer das eine und C,D fuer das andere Protein, und eine
    Config daraus analysiert das falsche Molekuel oder bricht ab
    (14.12.2026).
    """
    # Welche Codes bei DIESEM Kandidaten als Analyt gelten, obwohl sie in
    # PUFFER stehen -- siehe ausnahmen().
    puffer = PUFFER - ausnahmen(acc)
    # Nur Polymerketten. Liganden und besonders Glykane bekommen in
    # mmCIF haeufig eine EIGENE auth_asym_id -- die Datei hat dann A und
    # B, die API meldet zusaetzlich C. Wer das als Proteinkette fuehrt,
    # baut eine Config, die beim Lauf mit "keine CA-Atome fuer Kette C"
    # abbricht (14.12.2026, reihenweise).
    #
    # Dass Liganden auf fremden Ketten dadurch unbeachtet bleiben, ist
    # hier erwuenscht: angehaengte N-Glykane sind keine Analyten.
    einheiten = eintrag.get("polymer_entities") or []

    def _passt(pe):
        kennung = pe.get("rcsb_polymer_entity_container_identifiers") or {}
        return any(
            (v.get("database_accession") or "").upper() == acc.upper()
            for v in kennung.get("reference_sequence_identifiers") or [])

    gewaehlt = einheiten
    if acc:
        gewaehlt = [pe for pe in einheiten if _passt(pe)]
        if not gewaehlt and len(einheiten) == 1:
            # Kein UNP-Verweis, aber nur EIN Protein im Eintrag: dann ist
            # die Zuordnung eindeutig. Genau diese Faelle findet die
            # Sequenzsuche, und genau sie hatte die Accession-Pruefung
            # weggeworfen -- bei CBP die beiden Eintraege 8I5J und 8I5K,
            # die den fehlenden Nenner liefern koennten (15.12.2026).
            # Bei mehreren Einheiten bleibt es beim Verwerfen: dort waere
            # nicht zu entscheiden, welches Molekuel gemeint ist (2I58).
            gewaehlt = einheiten

    ketten = {}
    for pe in gewaehlt:
        kennung = pe.get("rcsb_polymer_entity_container_identifiers") or {}
        for kette in kennung.get("auth_asym_ids") or []:
            ketten.setdefault(kette, set())
    polymer_ketten = set(ketten)
    ignoriert = set()

    # Mehrfachzucker (Xylobiose, Chitin- und Alginat-Oligos) stehen als
    # branched entity, nicht als nonpolymer. Ohne diesen Block fallen
    # genau die Zuckerbindeproteine als "kein Ligand" durch -- am
    # 14.12.2026 traf das BxlE, AlgQ1 und CBP auf einen Schlag.
    # Liganden auf eigener Kettenkennung. Oligosaccharide bekommen in
    # mmCIF fast immer eine: 2I58 hat das Protein auf A,B und die
    # Raffinose auf C,D. Solche Ketten duerfen keine Proteinketten
    # werden (die Datei kennt sie nicht), ihr Ligand darf aber nicht
    # verlorengehen -- sonst fallen genau die Zuckerbindeproteine durch.
    #
    # Zuordnung: ebenso viele Ligandenketten wie Proteinketten heisst,
    # jede Proteinkette traegt einen. Sonst gilt der Eintrag als
    # vollstaendig beladen; das kostet im Zweifel eine Gold-Kontrolle,
    # erfindet aber keine.
    fremd = {}

    for be in eintrag.get("branched_entities") or []:
        kennung = be.get("rcsb_branched_entity_container_identifiers") or {}
        bausteine = [b for b in (kennung.get("chem_comp_monomers") or [])
                     if b and b.upper() not in puffer]
        if not bausteine:
            continue
        # Ein Oligosaccharid ist EIN Ligand, nicht n Zucker: als
        # "NAG*3" fuehren, damit die Zaehlung nicht die Bausteine zaehlt.
        code = "%s*%d" % (sorted(set(bausteine))[0], len(bausteine)) \
            if len(bausteine) > 1 else bausteine[0]
        for kette in kennung.get("auth_asym_ids") or []:
            if kette in polymer_ketten:
                ketten[kette].add(code)
            else:
                fremd.setdefault(code, set()).add(kette)

    for ne in eintrag.get("nonpolymer_entities") or []:
        comp = (ne.get("nonpolymer_comp") or {}).get("chem_comp") or {}
        code = comp.get("id")
        kennung = ne.get(
            "rcsb_nonpolymer_entity_container_identifiers") or {}
        if not code:
            continue
        if code.upper() in puffer:
            ignoriert.add(code)
            continue
        for kette in kennung.get("auth_asym_ids") or []:
            if kette in polymer_ketten:
                ketten[kette].add(code)
            else:
                fremd.setdefault(code, set()).add(kette)
    for code, ketten_fremd in fremd.items():
        if len(ketten_fremd) == len(polymer_ketten):
            for kette in ketten:          # eins zu eins
                ketten[kette].add(code)
        else:
            for kette in ketten:          # nicht aufloesbar: alle
                ketten[kette].add(code)
    return ketten, ignoriert


def kristall_schluessel(eintrag):
    """Was einen Datensatz von einem anderen unterscheidet."""
    return (_datum(eintrag),
            (eintrag.get("symmetry") or {}).get("space_group_name_H_M"),
            _zelle(eintrag))


def bericht(pfad):
    daten = json.load(open(pfad, encoding="utf-8"))
    acc = daten["uniprot"]
    eintraege = [e for e in daten["eintraege"]
                 if "X-RAY" in str(e.get("exptl"))]
    uebersprungen = len(daten["eintraege"]) - len(eintraege)

    print("=" * 72)
    print("%s  --  %d Roentgenstrukturen%s"
          % (acc, len(eintraege),
             " (%d andere Methode, ignoriert)" % uebersprungen
             if uebersprungen else ""))
    print("=" * 72)

    # Ketten einsammeln, nach Beladung getrennt
    beladen, leer = [], []
    alle_liganden, alle_ignoriert = {}, set()
    kristalle = {}

    for eintrag in sorted(eintraege, key=lambda e: e["rcsb_id"]):
        ketten, ignoriert = ketten_zustand(eintrag, acc)
        alle_ignoriert |= ignoriert
        schluessel = kristall_schluessel(eintrag)
        kristalle.setdefault(schluessel, []).append(eintrag["rcsb_id"])
        for kette, codes in sorted(ketten.items()):
            satz = (eintrag["rcsb_id"], kette, schluessel)
            if codes:
                beladen.append((satz, codes))
                for code in codes:
                    alle_liganden[code] = alle_liganden.get(code, 0) + 1
            else:
                leer.append(satz)

    # Tabelle
    print("\n%-6s %-5s %-10s %-12s %-5s %s"
          % ("PDB", "Kette", "Ligand", "Raumgruppe", "Aufl.", "Messdatum"))
    for eintrag in sorted(eintraege, key=lambda e: e["rcsb_id"]):
        ketten, _ = ketten_zustand(eintrag, acc)
        raum = (eintrag.get("symmetry") or {}).get("space_group_name_H_M")
        aufl = _aufloesung(eintrag)
        for kette, codes in sorted(ketten.items()):
            print("%-6s %-5s %-10s %-12s %-5s %s"
                  % (eintrag["rcsb_id"], kette,
                     ",".join(sorted(codes)) or "-",
                     raum or "?",
                     ("%.2f" % aufl) if aufl else "?",
                     _datum(eintrag) or "?"))

    if alle_ignoriert:
        print("\nAls Puffer ignoriert: %s"
              % ", ".join(sorted(alle_ignoriert)))
        print("  -> Falls einer davon der Analyt ist, PUFFER in triage.py"
              " anpassen.")

    # Kristalle zaehlen
    print("\nUnabhaengige Datensaetze (Messdatum + Raumgruppe + Zelle):")
    for schluessel, ids in sorted(kristalle.items(),
                                  key=lambda x: sorted(x[1])):
        marke = "  (ein Datensatz!)" if len(ids) > 1 else ""
        print("  %-28s %s%s"
              % ("%s / %s" % (schluessel[0] or "?", schluessel[1] or "?"),
                 ", ".join(sorted(ids)), marke))

    k_beladen = {s[2] for s, _ in beladen}
    k_leer = {s[2] for s in leer}

    print("\nKetten mit Ligand : %d  aus %d Datensaetzen"
          % (len(beladen), len(k_beladen)))
    print("Ketten ohne Ligand: %d  aus %d Datensaetzen"
          % (len(leer), len(k_leer)))
    if alle_liganden:
        print("Ligandencodes     : %s"
              % ", ".join("%s x%d" % (c, n)
                          for c, n in sorted(alle_liganden.items())))

    bester = max(len(k_beladen), len(k_leer))

    # Welche Kontrolle ist ueberhaupt moeglich?
    #
    # Nicht die Zahl der Kristalle entscheidet, sondern ob sich Ligand und
    # Kristall trennen lassen. Reihenfolge nach Aussagekraft.
    gold, stark = [], []
    for eintrag in eintraege:
        ketten, _ = ketten_zustand(eintrag, acc)
        mit = [k for k, c in ketten.items() if c]
        ohne = [k for k, c in ketten.items() if not c]
        if mit and ohne:
            gold.append("%s: Kette %s beladen, %s leer -- gleiche "
                        "Elementarzelle"
                        % (eintrag["rcsb_id"], ",".join(sorted(mit)),
                           ",".join(sorted(ohne))))

    # Gitterkontrolle: beladen und unbeladen in derselben Raumgruppe,
    # aber verschiedenen Kristallen. Trennt den Liganden von der Packung.
    nach_raum = {}
    for eintrag in eintraege:
        raum = (eintrag.get("symmetry") or {}).get("space_group_name_H_M")
        ketten, _ = ketten_zustand(eintrag, acc)
        beladen_hier = any(ketten.values())
        nach_raum.setdefault(raum, {"mit": [], "ohne": []})
        nach_raum[raum]["mit" if beladen_hier else "ohne"].append(
            eintrag["rcsb_id"])
    for raum, seiten in nach_raum.items():
        if seiten["mit"] and seiten["ohne"]:
            stark.append("%s in %s: beladen %s / unbeladen %s"
                         % ("gleiche Raumgruppe", raum,
                            ",".join(sorted(seiten["mit"])),
                            ",".join(sorted(seiten["ohne"]))))

    print("\nENTSCHEIDBARKEIT -- wie gut laesst sich das"
          " pruefen, NICHT wie gut der Kandidat ist")
    if gold:
        print("  [Gold]  beladene und unbeladene Kette im selben Kristall")
        for zeile in gold:
            print("          %s" % zeile)
    if stark:
        print("  [Stark] gitterkontrolliert: Ligand getauscht, Packung"
              " gleich")
        for zeile in stark:
            print("          %s" % zeile)
    if bester >= 3:
        print("  [Mittel] Nullverteilung aus %d unabhaengigen Datensaetzen"
              % bester)
    elif bester == 2:
        print("  [Schwach] nur %d unabhaengige Datensaetze desselben"
              " Zustands" % bester)
    else:
        groesste = max([len(ids) for ids in kristalle.values()] or [0])
        if groesste or leer or beladen:
            print("  [Schwach] Streuung nur innerhalb eines Kristalls"
                  " schaetzbar")

    if not (gold or stark or bester >= 3):
        print("  [!] Keine Kontrolle trennt Ligand von Kristall. Ein Signal"
              " waere\n      nicht von einem Packungsunterschied zu"
              " unterscheiden -- das ist\n      der DctB-Fehler. Siehe"
              " NOTES.md.")

    print("\nURTEIL")
    hinweise = []
    if not beladen:
        hinweise.append("keine beladene Kette -- kein holo-Zustand")
    if len(alle_liganden) > 1:
        hinweise.append(
            "mehrere Ligandencodes (%s) -- vor der Config entscheiden, "
            "welcher der Analyt ist" % ", ".join(sorted(alle_liganden)))
    if bester < 3 and not (gold or stark):
        hinweise.append(
            "Nullverteilung duenn (%d Datensatz/Datensaetze) und keine"
            " Ligandenkontrolle" % bester)

    if not beladen:
        print("  UNBRAUCHBAR -- ohne holo gibt es nichts zu vergleichen.")
    elif gold or stark or bester >= 3:
        print("  BRAUCHBAR. Staerkste Kontrolle: %s"
              % ("Gold" if gold else "Stark" if stark else "Mittel"))
    else:
        print("  SCHWACH -- rechnen kann man, absichern spaeter nicht."
              "\n  Lohnt nur, wenn das Signal gross ist und du den"
              " Vorbehalt mitschreibst.")
    for hinweis in hinweise:
        print("  [!] %s" % hinweis)
    print()
    return bester


def main():
    if len(sys.argv) > 1:
        pfade = [os.path.join(ORDNER, "%s.json" % a.upper())
                 for a in sys.argv[1:]]
    else:
        pfade = sorted(glob.glob(os.path.join(ORDNER, "*.json")))
    if not pfade:
        print("Nichts in %s/ -- erst suche.py laufen lassen." % ORDNER)
        return 1
    for pfad in pfade:
        if not os.path.exists(pfad):
            print("fehlt: %s" % pfad)
            continue
        bericht(pfad)
    return 0


if __name__ == "__main__":
    sys.exit(main())


# ---------------------------------------------------------------------
# Maschinenlesbare Fassung fuer warteschlange.py. Bewusst eine eigene
# Funktion statt eines Umbaus von bericht() -- der Bericht ist das, was
# ein Mensch liest, und soll sich nicht aendern, weil ein Skript etwas
# anderes braucht.

def einstufung(pfad):
    """{acc, eintraege, ligand, kontrolle, datensaetze, urteil, notiz}"""
    daten = json.load(open(pfad, encoding="utf-8"))
    acc = daten["uniprot"]
    eintraege = [e for e in daten["eintraege"]
                 if "X-RAY" in str(e.get("exptl"))]

    beladen_ds, leer_ds, liganden = set(), set(), {}
    gold, stark = False, False
    nach_raum = {}

    for eintrag in eintraege:
        ketten, _ = ketten_zustand(eintrag, acc)
        schluessel = kristall_schluessel(eintrag)
        mit = [k for k, c in ketten.items() if c]
        ohne = [k for k, c in ketten.items() if not c]
        if mit and ohne:
            gold = True
        if mit:
            beladen_ds.add(schluessel)
        if ohne:
            leer_ds.add(schluessel)
        for codes in ketten.values():
            for code in codes:
                liganden[code] = liganden.get(code, 0) + 1
        raum = (eintrag.get("symmetry") or {}).get("space_group_name_H_M")
        eintrag_beladen = bool(mit)
        nach_raum.setdefault(raum, {"mit": False, "ohne": False})
        nach_raum[raum]["mit" if eintrag_beladen else "ohne"] = True
    for seiten in nach_raum.values():
        if seiten["mit"] and seiten["ohne"]:
            stark = True

    datensaetze = max(len(beladen_ds), len(leer_ds))
    if not liganden:
        kontrolle, urteil = "-", "UNBRAUCHBAR"
    elif gold:
        kontrolle, urteil = "Gold", "BRAUCHBAR"
    elif stark:
        kontrolle, urteil = "Stark", "BRAUCHBAR"
    elif datensaetze >= 3:
        kontrolle, urteil = "Mittel", "BRAUCHBAR"
    else:
        kontrolle, urteil = "Schwach", "SCHWACH"

    ligand = (max(liganden, key=liganden.get) if liganden else "-")
    notiz = ""
    if len(liganden) > 1:
        notiz = "mehrere Liganden: %s" % ",".join(sorted(liganden))
    if not liganden:
        # "Kein Ligand" kann zweierlei heissen: wirklich keiner, oder
        # einer, der in PUFFER steht. Das zweite ist am 18.12.2026 sechs
        # Kandidaten passiert -- FE und CO3 bei den Transferrinen, PO4 bei
        # zwei Phosphatbindeproteinen -- und die Tabelle sagte beide Male
        # nur UNBRAUCHBAR. Unterscheiden sich die gefilterten Codes
        # zwischen den Eintraegen, ist das ein Zustandskontrast und damit
        # genau der Fall, der von Hand anzusehen ist.
        je_eintrag = {}
        for eintrag in eintraege:
            je_eintrag[eintrag["rcsb_id"]] = {
                ((ne.get("nonpolymer_comp") or {}).get("chem_comp")
                 or {}).get("id")
                for ne in eintrag.get("nonpolymer_entities") or []} - {None}
        alle = set().union(*je_eintrag.values()) if je_eintrag else set()
        if alle:
            gemeinsam = set.intersection(*je_eintrag.values())
            wechselnd = sorted(alle - gemeinsam)
            notiz = "kein Nicht-Puffer-Ligand; gefiltert: %s" % ",".join(
                sorted(alle))
            if wechselnd:
                notiz += ("; unterschiedlich je Eintrag: %s -- koennte der "
                          "Analyt sein, dann in kandidaten/analyten.tsv "
                          "eintragen" % ",".join(wechselnd))
    return {"acc": daten["uniprot"], "eintraege": len(eintraege),
            "ligand": ligand, "kontrolle": kontrolle,
            "datensaetze": datensaetze, "urteil": urteil, "notiz": notiz}
