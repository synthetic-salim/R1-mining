"""Aus kandidaten/<acc>.json einen Config-VORSCHLAG bauen.

Vorschlag, nicht Ergebnis. Das Skript fuellt, was aus den Metadaten
folgt -- Ketten, Ligandencode, Zustandsnamen, Nullverteilung nach
Kontrollstaerke -- und laesst alles offen, was es nicht wissen KANN:

  * Ob eine beladene Struktur geschlossen ist. 3M9X traegt Xylose und ist
    trotzdem offen. Wer das raet, baut sich den DctB-Fehler nach: eine
    Struktur im falschen Topf, und das Ergebnis sieht gut aus.
    Ersatzweise wird der Eintragstitel durchsucht (open/closed) und das
    Ergebnis als HEURISTIK markiert.
  * rolle, domaene, mechanismus. CLAUDE.md Regel 9 verlangt Belege aus
    der mmCIF; die liegt vor dem Download nicht vor. Bleibt als TODO.

Neue Kandidaten landen in runs/sieb/. Wer sich bewaehrt, wandert nach
hits/ -- und dann muss "ausgabe" mitwandern.

Braucht kein Netz. Nur Standardbibliothek.

    python config_bauen.py P37387 --name XylF
"""

import json
import os
import statistics
import sys

import triage

ORDNER = "kandidaten"


def _titel(eintrag):
    return ((eintrag.get("struct") or {}).get("title") or "").lower()


def _aufl(eintrag):
    werte = (eintrag.get("rcsb_entry_info") or {}).get("resolution_combined")
    return werte[0] if werte else 99.0


def _form_aus_titel(eintrag):
    """offen / zu / unklar -- HEURISTIK, nur aus dem Titel."""
    t = _titel(eintrag)
    offen = any(w in t for w in ("open", "unliganded open", "apo form"))
    zu = any(w in t for w in ("closed", "close form"))
    if zu and not offen:
        return "zu"
    if offen and not zu:
        return "offen"
    return "unklar"


# Wie weit die hinterlegte Konstruktlaenge vom Median abweichen darf.
# Regel 11: mit Toleranz pruefen, nicht als harte Kante -- Tags und
# abgeschnittene Termini unterscheiden sich zwischen Hinterlegungen
# regelmaessig um ein paar Prozent, und das ist harmlos.
LAENGE_TOLERANZ = 0.15
# Was ein Konstrukt ueber die UniProt-Laenge hinaus haben darf, bevor es
# als Fusion gilt: His-Tag, Thrombinstelle, Linker (DctB: 21 Reste).
TAG_SPIELRAUM = 0.10


def _kettenlaengen(eintraege, acc):
    """{"6xks A": 145, ...} -- hinterlegte Konstruktlaenge je Kette.

    Nicht die aufgeloeste: die steht erst in der Datei. Fuer das Sieb
    genuegt die hinterlegte, weil sie beide Faelle faengt, die am
    14.12.2026 Zahlen erfunden haben -- 6XKS mit 145 von 238 Resten
    (verkuerztes Konstrukt) und 5L2E mit 688 statt 265 (Fusion).
    """
    laengen = {}
    for eintrag in eintraege:
        pdb = eintrag["rcsb_id"].lower()
        for pe in eintrag.get("polymer_entities") or []:
            kennung = pe.get("rcsb_polymer_entity_container_identifiers") or {}
            if acc and not any(
                    (v.get("database_accession") or "").upper() == acc.upper()
                    for v in kennung.get("reference_sequence_identifiers")
                    or []):
                continue
            seq = (pe.get("entity_poly") or {}).get(
                "pdbx_seq_one_letter_code_can") or ""
            if not seq:
                continue
            for kette in kennung.get("auth_asym_ids") or []:
                laengen["%s %s" % (pdb, kette)] = len(seq)
    return laengen


def _richtlaenge(laengen, uniprot_laenge=0):
    """Welche Konstruktlaenge als die richtige gilt, und warum.

    Massgeblich ist, ob die Ketten UNTEREINANDER vergleichbar sind, nicht
    ob sie das ganze Genprodukt abdecken: r1_pipeline rechnet ueber die
    gemeinsamen Reste, und eine Kette, die aus der Reihe faellt,
    schneidet sie fuer alle anderen mit weg. Deshalb zaehlt die Laenge,
    die sich WIEDERHOLT -- das native oder das ueblich verkuerzte
    Konstrukt --, nicht der Median: bei MBP sind die meisten der 362
    Datensaetze Fusionen, der Median liegt bei 464 und haette die 370
    Reste des echten Proteins aussortiert (14.12.2026).

    Die UniProt-Laenge ist dabei nur die OBERGRENZE, nicht der Anker.
    Als Anker war sie am 14.12.2026 der groessere Fehler: die
    Glutamatrezeptoren der Serie sind durchweg als isolierte
    Ligandenbindedomaene kristallisiert (P19493: 257 Reste von 902), und
    DctBs 2ZBB ist die Sensordomaene (305 von 621). Gegen die volle
    Laenge geprueft waeren das lauter "Fragmente" gewesen -- aussortiert
    haette man die ganze Config. Umgekehrt kann ein Konstrukt nicht
    laenger sein als das Protein plus Tag; was darueber liegt, ist eine
    Fusion. Genau dafuer ist die Zahl gut.
    """
    if not laengen:
        return 0, LAENGE_TOLERANZ, ""
    werte = list(laengen.values())
    deckel = uniprot_laenge * (1 + TAG_SPIELRAUM) if uniprot_laenge else 0
    unter_deckel = [w for w in werte if not deckel or w <= deckel]
    grund = "haeufigste Laenge"
    if deckel and unter_deckel and len(unter_deckel) < len(werte):
        grund = ("haeufigste Laenge unter %d (UniProt %d + Tag-Spielraum) "
                 "-- was darueber liegt, ist Fusion"
                 % (deckel, uniprot_laenge))
    kandidaten = unter_deckel or werte
    haeufigste = statistics.multimode(kandidaten)
    if kandidaten.count(haeufigste[0]) > 1:
        # Bei Gleichstand die GROESSTE, denn die Obergrenze hat die
        # Fusionen schon aussortiert -- was jetzt noch gleich haeufig ist,
        # unterscheidet sich darin, wie viel vom Protein das Konstrukt
        # abdeckt, und da ist mehr richtiger. Vorher stand hier der Median
        # zwischen den gleichhaeufigen Laengen (bei A7XY94 also 636
        # zwischen 824 und 448, womit JEDE Kette aus der Toleranz fiel),
        # danach die kleinste -- und die holte sich am 18.12.2026 bei
        # Q9TUM0 (2-mal 689, 2-mal 45) die 45 Reste der beiden
        # Lactoferrinfragmente aus dem OmpC-Komplex 2J4U und warf die
        # beiden vollstaendigen Lactoferrine 1DTZ und 1I6Q hinaus -- also
        # genau das apo/holo-Paar, um das es ging.
        anker = max(haeufigste)
    else:
        anker = statistics.median(kandidaten)
        grund = "Median -- keine Laenge wiederholt sich"
    if uniprot_laenge and anker < 0.75 * uniprot_laenge:
        grund += ("; Konstrukt deckt %d von %d UniProt-Resten, ist also "
                  "eine Domaene -- der Lauf vergleicht nur sie (Regel 9)"
                  % (anker, uniprot_laenge))
    return anker, LAENGE_TOLERANZ, grund


def _basis(code):
    """"BEM*3" -> "BEM".

    Die Oligolaenge gehoert nicht in den Ligandenvergleich und schon gar
    nicht in das "ligand"-Feld der Config: in der mmCIF steht BEM.
    """
    return (code or "").split("*")[0]


def haupt_ligand(eintraege, acc=None):
    zaehler = {}
    for eintrag in eintraege:
        ketten, _ = triage.ketten_zustand(eintrag, acc)
        for codes in ketten.values():
            for code in codes:
                zaehler[code] = zaehler.get(code, 0) + 1
    if not zaehler:
        return None, {}
    return max(zaehler, key=zaehler.get), zaehler


def bauen(acc, kurzname):
    daten = json.load(open(os.path.join(ORDNER, "%s.json" % acc),
                           encoding="utf-8"))
    eintraege = [e for e in daten["eintraege"]
                 if "X-RAY" in str(e.get("exptl"))]
    ligand, zaehlung = haupt_ligand(eintraege, acc)
    if not ligand:
        print("Kein Nicht-Puffer-Ligand gefunden -- kein holo-Zustand.")
        return None

    strukturen, beladen, leer, unklar = {}, [], [], []
    anders = []
    abweichend = []
    laengen = _kettenlaengen(eintraege, acc)
    mittellaenge, laengen_toleranz, laengen_grund = _richtlaenge(
        laengen, daten.get("uniprot_laenge") or 0)
    offen_beladen = []
    warnungen = []

    for eintrag in sorted(eintraege, key=lambda e: e["rcsb_id"]):
        pdb = eintrag["rcsb_id"].lower()
        ketten, _ = triage.ketten_zustand(eintrag, acc)
        form = _form_aus_titel(eintrag)
        for kette, codes in sorted(ketten.items()):
            schluessel = "%s %s" % (pdb, kette)
            # Ketten, deren Konstrukt aus der Reihe faellt, gar nicht
            # erst in die Config nehmen. Eine davon verdirbt den ganzen
            # Lauf: r1_pipeline rechnet ueber die GEMEINSAMEN Reste, ein
            # Fragment schneidet sie also fuer alle zusammen (bei LAO von
            # 236 auf 144), und die DDM-Zahlen stehen danach fuer einen
            # anderen Ausschnitt des Proteins als die aus NOTES.md.
            laenge = laengen.get(schluessel)
            if (laenge and mittellaenge
                    and abs(laenge - mittellaenge)
                    > laengen_toleranz * mittellaenge):
                abweichend.append((schluessel, laenge))
                continue
            hat = ligand in codes
            # Eine Kette, die IRGENDEINEN Nicht-Puffer-Liganden traegt,
            # ist nicht frei -- auch wenn es nicht der haeufigste Code
            # ist. Diese Unterscheidung hat am 14.12.2026 gefehlt und
            # zwei belegte Kandidaten der Serie kassiert (Regel 3):
            #   AlgQ1  Die Oligolaenge steckt im Code. Haupt-Ligand wurde
            #          BEM*2, also galten BEM, BEM*3 und LGU*25 als frei;
            #          das geschlossene 3A09 wurde Referenz, der echte
            #          apo-Eintrag 1Y3Q landete in holo. Patch: 0.
            #   LAO    Bindet Lysin, Arginin UND Histidin. Haupt-Ligand
            #          wurde ARG, also galten die LYS- und HIS-beladenen
            #          Ketten als frei -- drei geschlossene Ketten im
            #          Nenner, S/N 0,2 statt 8,4.
            # Darum drei Toepfe statt zwei. Was anders beladen ist, geht
            # nie nach null; ob Analytvariante (-> holo) oder Fremdstoff
            # (-> ganz raus), entscheidet der Mensch.
            fremdcodes = sorted(codes - {ligand})
            if hat:
                zustand = "%s_%s" % (_basis(ligand).lower(), form)
            elif fremdcodes:
                zustand = "%s_%s" % (_basis(fremdcodes[0]).lower(), form)
            else:
                zustand = "frei_%s" % form
            strukturen[schluessel] = {"datei": "%s.cif" % pdb,
                                      "kette": kette,
                                      "zustand": zustand}
            if (hat or fremdcodes) and form == "offen":
                # Regel 6: Ligand gebunden, aber nicht geschaltet. Das ist
                # die wertvollste Kontrolle und gehoert in null, nie in
                # holo. XylFs 3M9X ist der Fall, der das gelehrt hat.
                offen_beladen.append((schluessel, _aufl(eintrag)))
            elif hat and form == "zu":
                beladen.append(schluessel)
            elif hat:
                unklar.append(schluessel)
            elif fremdcodes:
                anders.append((schluessel, ",".join(fremdcodes)))
            else:
                leer.append((schluessel, _aufl(eintrag)))

    if abweichend:
        warnungen.append(
            "Konstruktlaenge weicht ueber %d %% von %d Resten ab (%s), "
            "deshalb NICHT in der Config: %s. Verkuerzte Konstrukte und "
            "Fusionen schneiden die gemeinsamen Reste fuer alle anderen "
            "mit weg (Regel 2)."
            % (laengen_toleranz * 100, mittellaenge, laengen_grund,
               ", ".join("%s (%d Reste)" % t for t in
                         abweichend[:12])
               + (" ... und %d weitere" % (len(abweichend) - 12)
                  if len(abweichend) > 12 else "")))
    if anders:
        warnungen.append(
            "Mit einem ANDEREN Nicht-Puffer-Liganden beladen: %s. Nach "
            "Regel 3 nicht in null -- vorlaeufig als holo-Kandidat "
            "gefuehrt. Von Hand entscheiden: Analytvariante (holo) oder "
            "Fremdstoff (ganz raus)."
            % ", ".join("%s %s" % t for t in anders))
        unklar.extend(s for s, _ in anders)
    if unklar:
        warnungen.append(
            "Beladen, Konformation nicht aus dem Titel ablesbar: %s. "
            "Von Hand entscheiden: geschlossen -> holo, offen -> null "
            "(Regel 6)." % ", ".join(unklar))
    if offen_beladen:
        warnungen.append(
            "Laut Titel beladen UND offen: %s. Nach Regel 6 in null "
            "gesetzt, nicht in holo -- das ist die wertvollste Kontrolle. "
            "Titel gegenpruefen." % ", ".join(s for s, _ in offen_beladen))
    if not beladen and unklar:
        # Kein Titel nennt "closed". Statt holo leer zu lassen, kommen
        # ALLE beladenen Ketten hinein: die DDM-Rangfolge im Report sagt
        # hinterher, welche sich wirklich bewegen, und durchlauf.py baut
        # holo danach neu. Raten muss man dafuer nichts.
        beladen = list(unklar)
        unklar = []
        warnungen.append(
            "Kein Titel nennt 'closed' -- holo enthaelt vorlaeufig alle "
            "beladenen Ketten. Nach dem ersten Lauf aus der DDM-Rangfolge "
            "neu setzen (durchlauf.py tut das).")

    # Deckel. MBP hat 460 Eintraege; eine Config daraus laedt 460
    # Dateien und rechnet ueber ebenso viele Ketten. Fuer ein Sieb sind
    # die bestaufgeloesten genug -- wer einen Kandidaten behaelt, baut
    # die Config ohnehin von Hand neu und nimmt dann alles.
    MAX_BELADEN, MAX_LEER = 8, 6
    leer_sortiert = [s for s, _ in sorted(leer, key=lambda x: x[1])]
    gekuerzt = []
    if len(leer_sortiert) > MAX_LEER:
        gekuerzt.append("%d leere Ketten auf %d gekuerzt"
                        % (len(leer_sortiert), MAX_LEER))
        leer_sortiert = leer_sortiert[:MAX_LEER]
    if len(beladen) > MAX_BELADEN:
        gekuerzt.append("%d beladene Ketten auf %d gekuerzt"
                        % (len(beladen), MAX_BELADEN))
        beladen = beladen[:MAX_BELADEN]
    if len(offen_beladen) > MAX_LEER:
        offen_beladen = offen_beladen[:MAX_LEER]
    if gekuerzt:
        warnungen.append(
            "Siebfassung: %s (bestaufgeloeste zuerst). Fuer einen Befund "
            "die Config von Hand mit allen Eintraegen neu bauen."
            % ", ".join(gekuerzt))
        behalten = set(leer_sortiert) | set(beladen) | {
            s for s, _ in offen_beladen}
        strukturen = {k: v for k, v in strukturen.items() if k in behalten}

    # Nullverteilung nach Kontrollstaerke, siehe triage.py
    kontrolle = leer_sortiert + [s for s, _ in sorted(
        offen_beladen, key=lambda x: x[1])]
    if len(kontrolle) >= 3:
        null = kontrolle
        null_grund = ("%d ligandenfreie + %d beladen-offene Ketten -- "
                      "zweite Sorte ist die Regel-6-Kontrolle"
                      % (len(leer_sortiert), len(offen_beladen)))
    elif len(beladen) >= 3:
        # Unter drei gleichartigen Kontrollketten. Statt eine unlesbare
        # S/N-Zahl aus ein, zwei Ketten zu bilden, nimmt null die
        # Streuung des GESCHLOSSENEN Zustands ueber die Kristalle --
        # dieselbe Variationsquelle wie der Zaehler, weil apo/holo ein
        # Vergleich zwischen Kristallen ist (Regel 5, Praezisierung).
        # So sind die Handfassungen von AlgQ1 und LAO gebaut. Die freie
        # Kette bleibt Referenz und steht in der DDM-Rangfolge.
        null = beladen
        null_grund = ("nur %d Kontrollkette(n) -- null = holo, also die "
                      "Streuung des geschlossenen Zustands ueber mehrere "
                      "Kristalle (Regel 5, Praezisierung)."
                      % len(kontrolle))
    elif kontrolle:
        null = kontrolle
        null_grund = ("nur %d Kontrollkette(n) und unter 3 beladene -- "
                      "S/N nicht lesbar (Regel 4)." % len(kontrolle))
    else:
        null = []
        null_grund = "zu wenig Ketten fuer eine Nullverteilung."
    if len(null) < 3:
        warnungen.append("null hat nur %d Ketten, Regel 4 will 3. %s"
                         % (len(null), null_grund))

    if not strukturen:
        # Kann die Laengenpruefung ausloesen: bleibt keine Kette uebrig,
        # gibt es nichts zu vergleichen. Lieber keinen Vorschlag als
        # einen aus einer leeren Liste (A7XY94, 14.12.2026).
        print("Keine Kette bleibt uebrig -- Richtlaenge %d, alles andere "
              "ausserhalb der Toleranz. Kein Vorschlag." % mittellaenge)
        return None
    referenz = leer_sortiert[0] if leer_sortiert else (
        kontrolle[0] if kontrolle else (unklar[0] if unklar else beladen[0]))

    config = {
        "name": "%s / %s (Vorschlag aus config_bauen.py)" % (kurzname,
                                                             ligand),
        "notiz": ("AUTOMATISCH ERZEUGT, ungeprueft. " + " | ".join(warnungen)
                  if warnungen else "AUTOMATISCH ERZEUGT, ungeprueft."),
        "steckbrief": {
            "protein": "TODO",
            "organismus": "TODO",
            "analyt": "Ligandencode %s (%dx in den Ketten)"
                      % (ligand, zaehlung[ligand]),
            "rolle": "TODO -- aus _struct.title der mmCIF belegen (Regel 9)",
            "domaene": "TODO -- aus _struct_keywords belegen (Regel 9)",
            "mechanismus": "TODO",
            "mehrwert": "TODO",
            "vorbehalt": "Ungeprueft. " + " ".join(warnungen),
        },
        "mode": "composite",
        "ordner": "ApoHolo/%s_coords" % kurzname,
        # Siebergebnisse kommen nach runs/sieb/, nicht nach runs/miss/:
        # dort steht, was GEPRUEFT und verworfen wurde, und das ist eine
        # Aussage, die 163 ungepruefte Laeufe daneben kaputtmachen.
        # Bewaehrt sich ein Kandidat, wandert die Config in die Wurzel --
        # und "ausgabe" muss dann mitwandern (runs/README.md).
        "ausgabe": "runs/sieb/%s_composite.txt" % kurzname.lower(),
        "strukturen": strukturen,
        "referenz": referenz,
        "holo": beladen,
        "null": null,
        # Dateicode: "BEM*2" steht in keiner mmCIF (Regel 2).
        "ligand": _basis(ligand),
        # Die Oligo-Schreibweise bleibt daneben erhalten, weil sie sagt,
        # wie lang die Kette ist -- das unterscheidet Xylobiose von Xylose.
        "ligand_oligo": ligand if "*" in ligand else None,
        "d_offen": 15.0,
        "d_zu": 10.0,
        "sasa_min": 20.0,
        "linker_radius": 9.0,
        "patch_min": 3,
    }

    # Vorschlaege bleiben unter sich. In der Wurzel stehen nur die von
    # Hand gepflegten Configs -- sonst findet man sie zwischen hundert
    # automatisch erzeugten nicht wieder.
    os.makedirs("vorschlaege", exist_ok=True)
    ziel = os.path.join("vorschlaege", "config_%s.json" % kurzname.lower())
    with open(ziel, "w", encoding="utf-8") as datei:
        json.dump(config, datei, indent=2, ensure_ascii=True)

    print("Ligand        : %s  (andere: %s)"
          % (ligand, ", ".join(c for c in zaehlung if c != ligand) or "keine"))
    print("Referenz      : %s" % referenz)
    print("holo          : %s" % (", ".join(beladen) or "LEER -- von Hand"))
    print("null          : %s" % (", ".join(null) or "LEER"))
    print("               %s" % null_grund)
    if abweichend:
        print("ausgelassen   : %d Ketten wegen Konstruktlaenge (%s: %d) -- %s"
              % (len(abweichend), laengen_grund, mittellaenge,
                 ", ".join("%s (%d)" % t for t in abweichend[:8])
                 + (" ..." if len(abweichend) > 8 else "")))
    if offen_beladen:
        print("beladen+offen : %s  (-> null, Regel 6)"
              % ", ".join(s for s, _ in offen_beladen))
    if unklar:
        print("unklar        : %s" % ", ".join(unklar))
    print()
    for warnung in warnungen:
        print("[!] %s" % warnung)
    print("\n-> %s" % ziel)
    print("   Vor dem Lauf: Regel 2 (Dateien inventarisieren), Regel 9 "
          "(Steckbrief belegen).")
    return ziel


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    name = None
    if "--name" in sys.argv:
        name = sys.argv[sys.argv.index("--name") + 1]
    if not args:
        print(__doc__)
        return 1
    acc = args[0].upper()
    return 0 if bauen(acc, name or acc) else 1


if __name__ == "__main__":
    sys.exit(main())
