#!/usr/bin/env python3
"""Sequenz-Deskriptoren als Loeslichkeits-Screen.

    python sequenz.py ApoHolo/BxlE_coords/3vxc.cif
    python sequenz.py --fasta config_cbp.json

**Was das ist und was nicht.** Hier steht *kein* Loeslichkeitsvorhersager.
Die veroeffentlichten Verfahren sind entweder trainierte Modelle, die ohne
ihren Datensatz nicht nachbaubar sind (Protein-Sol: 10 Features, E.-coli-
Daten aus zellfreier Expression), oder alte Diskriminanzformeln, deren
Koeffizienten in den Quellen widerspruechlich wiedergegeben werden
(Wilkinson-Harrison 1991). Koeffizienten aus zweiter Hand abzuschreiben
waere genau der Fehler, den Regel 2 verbietet.

Berechnet werden deshalb nur Groessen, die *exakt* aus der Sequenz folgen und
deren Definition hier steht. Sie korrelieren bekanntermaassen mit
Loeslichkeit, ersetzen aber keine Messung und kein trainiertes Modell. Das
Gesamturteil bleibt offen -- fuer eine validierte Zahl die FASTA-Ausgabe in
Protein-Sol geben (protein-sol.manchester.ac.uk).

Und der wichtigste Vorbehalt fuer diese Serie: **jeder Kandidat hier hat eine
Kristallstruktur**, ist also nachweislich exprimierbar und loeslich. Der
Screen taugt fuer neue Kandidaten und fuer verkuerzte Konstrukte, nicht als
Nachtraegliches Urteil ueber die bestehenden.

Nur Standardbibliothek.
"""

import json
import os
import re
import sys

from r1_pipeline import _open, lese_cif

# ---------------------------------------------------------------------------
# Tabellen -- jede mit benannter Quelle, damit die Zahlen nachpruefbar sind
# ---------------------------------------------------------------------------

# Kyte & Doolittle 1982, J Mol Biol 157:105. Der Standard-Hydropathieindex.
KD = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}

# Zwei pKa-Saetze, weil derselbe pI je nach Satz um bis zu einer halben
# Einheit abweicht. Wer Zahlen mit einem anderen Werkzeug vergleicht, muss
# wissen, welchen Satz es benutzt -- genau daran ist hier schon eine
# Verwirrung entstanden.
#
#   EMBOSS      -- Epk.dat, Voreinstellung von EMBOSS/iep
#   Bjellqvist  -- der Satz hinter Expasy ProtParam, wie ihn Biopython
#                  (Bio.SeqUtils.IsoelectricPoint) implementiert und dort
#                  auf Bjellqvist et al. zurueckfuehrt
#
# Die residuenspezifischen Korrekturen fuer den jeweils ersten und letzten
# Rest, die Biopython zusaetzlich kennt (N-terminales Pro 8.36 usw.), sind
# NICHT drin: sie betreffen zwei von mehreren hundert Resten und verschieben
# den pI um weniger als 0,1. Steht hier, damit niemand exakte Gleichheit mit
# ProtParam erwartet.
PKA_SAETZE = {
    "EMBOSS": {
        "pos": {"K": 10.8, "R": 12.5, "H": 6.5},
        "neg": {"D": 3.9, "E": 4.1, "C": 8.5, "Y": 10.1},
        "nterm": 8.6, "cterm": 3.6,
    },
    "Bjellqvist": {
        "pos": {"K": 10.0, "R": 12.0, "H": 5.98},
        "neg": {"D": 4.05, "E": 4.45, "C": 9.0, "Y": 10.0},
        "nterm": 7.5, "cterm": 3.55,
    },
}
STANDARD_SATZ = "EMBOSS"

# Turn-bildende Reste. Diese vier sind der Satz, den Wilkinson & Harrison als
# zweitstaerksten Korrelat zur Einschlusskoerperbildung gefunden haben; der
# Anteil ist exakt berechenbar, die Formel darum herum nicht uebernommen.
TURN = ("N", "G", "P", "S")

HYDROPHOB = ("A", "C", "F", "I", "L", "M", "V", "W", "Y")

DREI_ZU_EINS = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    # Modifizierte Reste, die als HETATM stehen und sonst fehlen wuerden.
    "MSE": "M", "SEC": "C", "PYL": "K",
}


# ---------------------------------------------------------------------------
# Sequenz holen
# ---------------------------------------------------------------------------


def sequenz_aus_entity(path):
    """{entity_id: Sequenz} aus _entity_poly.pdbx_seq_one_letter_code.

    Das ist die *hinterlegte Konstruktsequenz*, also mit den Resten, die im
    Modell fehlen (ungeordnete Schleifen). Aus den ATOM-Zeilen bekaeme man nur
    das, was aufgeloest ist -- fuer einen Loeslichkeitsscreen die falsche
    Sequenz, weil ausgerechnet die ungeordneten Stuecke oft die loeslichen
    sind.

    Zeilenweise gelesen, nicht per Regex: der Wert steht als ;-Block, dessen
    erste Zeile direkt hinter dem Semikolon beginnt (";RSELTIVP..."). Eine
    Regex mit \s+ liest davon genau die erste Zeile und liefert stillschweigend
    eine 80 Reste lange "Sequenz" -- der Fehler ist hier schon passiert.
    """
    with _open(path) as f:
        zeilen = f.read().splitlines()

    def block_ab(i):
        """;-Block ab Zeile i einlesen. Gibt (text, naechste_zeile)."""
        teile = [zeilen[i][1:]]          # alles hinter dem ersten ';'
        j = i + 1
        while j < len(zeilen) and not zeilen[j].startswith(";"):
            teile.append(zeilen[j])
            j += 1
        return "".join(teile), j + 1

    out, i = {}, 0
    # Bevorzugt die kanonische Fassung: dort stehen modifizierte Reste schon
    # als Standardbuchstabe (MSE -> M) statt als (MSE).
    for schluessel in ("_entity_poly.pdbx_seq_one_letter_code_can",
                       "_entity_poly.pdbx_seq_one_letter_code"):
        i = 0
        while i < len(zeilen):
            z = zeilen[i].strip()
            if z == schluessel or z.startswith(schluessel + " "):
                rest = z[len(schluessel):].strip()
                if rest and rest != "?":          # Wert in derselben Zeile
                    out[str(len(out) + 1)] = rest.strip("'\"")
                    i += 1
                    continue
                j = i + 1
                while j < len(zeilen) and not zeilen[j].strip():
                    j += 1
                if j < len(zeilen) and zeilen[j].startswith(";"):
                    txt, i = block_ab(j)
                    out[str(len(out) + 1)] = txt
                    continue
            i += 1
        if out:
            break

    if out:
        return {k: _putze(v) for k, v in out.items()}

    # Schleifenform oder fehlendes Feld: alle ;-Bloecke sammeln, die wie eine
    # Proteinsequenz aussehen. In diesem Repo ist pro Datei ein Protein.
    i = 0
    while i < len(zeilen):
        if zeilen[i].startswith(";"):
            txt, i = block_ab(i)
            s = _putze(txt)
            if len(s) > 30 and sum(s.count(a) for a in DREI_ZU_EINS.values()) > 0.9 * len(s):
                out[str(len(out) + 1)] = s
            continue
        i += 1
    return out


def _putze(s):
    """Zeilenumbrueche weg, (XYZ)-Klammern fuer modifizierte Reste aufloesen."""
    s = re.sub(r"\((\w{1,3})\)", lambda m: DREI_ZU_EINS.get(m.group(1).upper(), "X"), s)
    return "".join(s.split()).upper()


def sequenz_aus_atomen(path, kette):
    """Fallback: Sequenz aus den ATOM-Zeilen einer Kette, mit Luecken."""
    cols, rows = lese_cif(path)
    iG, iA, iC = cols["group_PDB"], cols["label_atom_id"], cols["label_comp_id"]
    iN = cols.get("auth_asym_id", cols.get("label_asym_id"))
    iS = cols.get("auth_seq_id", cols.get("label_seq_id"))
    gesehen, seq = set(), []
    for r in rows:
        if r[iA] != "CA" or r[iN] != kette:
            continue
        try:
            num = int(r[iS])
        except ValueError:
            continue
        if num in gesehen:
            continue
        gesehen.add(num)
        seq.append(DREI_ZU_EINS.get(r[iC].upper(), "X"))
    return "".join(seq)


def hole_sequenz(path, kette):
    """Beste verfuegbare Sequenz plus Angabe, woher sie kommt."""
    ent = sequenz_aus_entity(path)
    # Die laengste Polymer-Entity ist die Proteinkette; Zucker und Peptide
    # sind kuerzer. X-Anteil begrenzen, sonst ist es keine Proteinsequenz.
    kandidaten = [s for s in ent.values() if len(s) > 30 and s.count("X") < 0.2 * len(s)]
    if kandidaten:
        return max(kandidaten, key=len), "hinterlegte Konstruktsequenz"
    s = sequenz_aus_atomen(path, kette)
    return s, "aus ATOM-Zeilen, Luecken fehlen"


# ---------------------------------------------------------------------------
# Deskriptoren
# ---------------------------------------------------------------------------


def nettoladung(seq, ph=7.0, satz=STANDARD_SATZ):
    """Henderson-Hasselbalch mit dem genannten pKa-Satz."""
    p = PKA_SAETZE[satz]
    q = 1.0 / (1.0 + 10.0 ** (ph - p["nterm"]))
    q -= 1.0 / (1.0 + 10.0 ** (p["cterm"] - ph))
    for a, pk in p["pos"].items():
        q += seq.count(a) / (1.0 + 10.0 ** (ph - pk))
    for a, pk in p["neg"].items():
        q -= seq.count(a) / (1.0 + 10.0 ** (pk - ph))
    return q


def isoelektrisch(seq, satz=STANDARD_SATZ):
    """pI durch Bisektion auf nettoladung() -- derselbe pKa-Satz."""
    lo, hi = 0.0, 14.0
    for _ in range(100):
        mid = (lo + hi) / 2.0
        if nettoladung(seq, mid, satz) > 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2.0


def gravy(seq):
    gueltig = [KD[a] for a in seq if a in KD]
    return sum(gueltig) / len(gueltig) if gueltig else 0.0


def fenster_max(seq, breite=19):
    """Groesstes mittleres KD im Fenster -- Kyte-Doolittle-Standardbreite.

    Bewusst ohne Schwelle und ohne TM-Urteil: hohe Werte *koennen* auf eine
    Transmembranhelix deuten, die Grenze dafuer schreibe ich nicht aus zweiter
    Hand hin. Die Zahl zum Vergleichen reicht.
    """
    w = [KD.get(a, 0.0) for a in seq]
    if len(w) < breite:
        return gravy(seq), 0
    best, wo, s = None, 0, sum(w[:breite])
    best, wo = s / breite, 0
    for i in range(1, len(w) - breite + 1):
        s += w[i + breite - 1] - w[i - 1]
        if s / breite > best:
            best, wo = s / breite, i
    return best, wo


def laengste_hydrophobe(seq):
    best = lauf = 0
    for a in seq:
        lauf = lauf + 1 if a in HYDROPHOB else 0
        best = max(best, lauf)
    return best


def anteil(seq, satz):
    return sum(seq.count(a) for a in satz) / len(seq) if seq else 0.0


# Motive, die aus dem Expressionsvektor stammen und nicht zum Protein
# gehoeren. Sie sitzen am N-Terminus und verschieben genau die Groessen, die
# dieser Screen misst: sechs Histidine verschieben pI und Ladung, ein
# Signalpeptid liefert das hydrophobe Maximum. Wer sie mitrechnet, bewertet
# den Vektor.
TAGS = [
    ("His6-Tag", "HHHHHH"),
    ("Thrombin-Stelle (pET-28a)", "LVPRGS"),
    ("TEV-Stelle", "ENLYFQ"),
    ("PreScission-/GST-Rest", "GPLGS"),
    ("FLAG", "DYKDDDDK"),
    ("Strep-tag II", "WSHPQFEK"),
    ("Klonierungsnarbe GSHM", "GSHM"),
    ("Klonierungsnarbe GHM", "GHM"),
]


def tags_erkennen(seq, fenster=60):
    """(Liste der Funde, Laenge des abzuschneidenden N-Terminus).

    Gesucht wird nur in den ersten `fenster` Resten. Abgeschnitten wird bis
    zum Ende des letzten erkannten Motivs -- bewusst konservativ: was nicht
    benannt werden kann, bleibt dran und wird nur gemeldet.
    """
    kopf = seq[:fenster]
    funde, ende = [], 0
    for name, motiv in TAGS:
        pos = kopf.find(motiv)
        if pos >= 0:
            funde.append((name, pos + 1, pos + len(motiv)))
            ende = max(ende, pos + len(motiv))
    # Laengerer Histidin-Lauf als die sechs im Motiv.
    i = 0
    while i < len(kopf):
        if kopf[i] == "H":
            j = i
            while j < len(kopf) and kopf[j] == "H":
                j += 1
            # Nur melden, wenn der Lauf nicht schon als His6-Motiv drinsteht.
            schon = any(a <= i + 1 and j <= b for _, a, b in funde)
            if j - i >= 5 and not schon:
                funde.append((f"Histidin-Lauf ({j - i})", i + 1, j))
                ende = max(ende, j)
            i = j
        else:
            i += 1
    funde.sort(key=lambda f: f[1])
    return funde, ende


def nterm_hydrophob(seq, bis=45, breite=15):
    """Groesstes mittleres KD im N-Terminus -- Signalpeptid-Verdacht.

    Ohne Schwelle: ein Signalpeptid hat dort typisch einen klar positiven
    Wert, wo das reife Protein hydrophil ist. Die Grenze schreibe ich nicht
    aus zweiter Hand hin, die Zahl zum Vergleich genuegt.
    """
    w = [KD.get(a, 0.0) for a in seq[:bis]]
    if len(w) < breite:
        return gravy(seq[:bis]), 1
    best = max((sum(w[i:i + breite]) / breite, i + 1)
               for i in range(len(w) - breite + 1))
    return round(best[0], 2), best[1]


def _kern_screen(seq):
    """Die Deskriptoren selbst, ohne Tag-Logik."""
    n = len(seq)
    fmax, fwo = fenster_max(seq)
    q = nettoladung(seq)
    return {
        "laenge": n,
        "gravy": round(gravy(seq), 3),
        "fenster19_max": round(fmax, 2),
        "fenster19_ab": fwo + 1,
        "nettoladung": round(q, 1),
        "ladung_pro_rest": round(q / n, 4) if n else 0.0,
        "pi": round(isoelektrisch(seq, "EMBOSS"), 2),
        "pi_bjellqvist": round(isoelektrisch(seq, "Bjellqvist"), 2),
        "turn_anteil": round(anteil(seq, TURN), 3),
        "hydrophob_anteil": round(anteil(seq, HYDROPHOB), 3),
        "geladen_anteil": round(anteil(seq, ("D", "E", "K", "R")), 3),
        "cys": seq.count("C"),
        "longest_hydrophob": laengste_hydrophobe(seq),
    }


def screen(seq, herkunft=""):
    """Alle Deskriptoren als dict. Keine Gesamtnote -- bewusst.

    Zusaetzlich: erkannte Vektor-Motive und, wenn eines gefunden wurde,
    dieselben Deskriptoren fuer die Sequenz ohne diesen N-Terminus. Die
    Tag-Fassung steht daneben und nicht statt der anderen -- der Nutzer soll
    sehen, wie viel der Vektor ausmacht.
    """
    funde, ende = tags_erkennen(seq)
    nk, nwo = nterm_hydrophob(seq)
    d = dict(_kern_screen(seq))
    d.update({
        "herkunft": herkunft,
        "unbekannt": seq.count("X"),
        "tags": [{"name": n, "von": a, "bis": b} for n, a, b in funde],
        "tag_bis": ende,
        "nterm_kd15": nk,
        "nterm_kd15_ab": nwo,
        "ohne_tag": _kern_screen(seq[ende:]) if ende and len(seq) - ende > 30 else None,
    })
    return d


# Grenzen, die ich vertreten kann: GRAVY < 0 heisst hydrophil im Mittel
# (Kyte-Doolittle-Definition), und ein pI nahe dem Arbeits-pH faellt aus der
# Loeslichkeit heraus, weil die Nettoladung dort verschwindet. Alles andere
# sind Vergleichswerte ohne Schwelle.
def hinweise(s, arbeits_ph=7.4):
    aus = []
    if s["gravy"] > 0:
        aus.append(f"GRAVY {s['gravy']:+.2f} > 0: im Mittel hydrophob")
    if abs(s["pi"] - arbeits_ph) < 1.0:
        aus.append(
            f"pI {s['pi']:.1f} liegt unter 1 Einheit am Arbeits-pH {arbeits_ph} -- "
            "dort ist die Nettoladung ~0 und die Loeslichkeit am geringsten"
        )
    if s["cys"] >= 4:
        aus.append(f"{s['cys']} Cysteine: Fehlpaarung bei cytoplasmatischer Expression moeglich")
    if s["longest_hydrophob"] >= 10:
        aus.append(f"{s['longest_hydrophob']} hydrophobe Reste in Folge")
    # Das Wichtigste zuerst, darum vorne einsortiert: wer einen Tag
    # mitrechnet, bewertet den Vektor und nicht das Protein.
    if s.get("tags"):
        namen = ", ".join(f"{t['name']} ({t['von']}-{t['bis']})" for t in s["tags"])
        aus.insert(0, f"Vektor-Motive am N-Terminus: {namen}. Die Werte oben "
                      f"gelten fuer das Konstrukt MIT diesen {s['tag_bis']} Resten.")
    if s.get("nterm_kd15", 0) > 1.0:
        aus.insert(0, f"N-Terminus hydrophob: KD {s['nterm_kd15']:+.2f} im 15er-Fenster "
                      f"ab Rest {s['nterm_kd15_ab']} -- Signalpeptid moeglich, dann "
                      "gehoert dieser Abschnitt nicht zum reifen Protein")
    return aus


def fasta(name, seq, breite=60):
    zeilen = [f">{name}"]
    zeilen += [seq[i:i + breite] for i in range(0, len(seq), breite)]
    return "\n".join(zeilen)


def bericht(seq, herkunft, name="Sequenz", arbeits_ph=7.4):
    """Textblock fuer die Reports."""
    s = screen(seq, herkunft)
    z = [
        "--- Loeslichkeits-Screen (Sequenzdeskriptoren, KEIN Vorhersagemodell) ---",
        f"  Sequenz          {s['laenge']} Reste ({herkunft})"
        + (f", {s['unbekannt']} unbekannt" if s["unbekannt"] else ""),
        f"  GRAVY            {s['gravy']:+.3f}   (Kyte-Doolittle; < 0 = hydrophil)",
        f"  max KD im 19er   {s['fenster19_max']:+.2f}   ab Rest {s['fenster19_ab']}",
        f"  Nettoladung pH 7 {s['nettoladung']:+.1f}   ({s['ladung_pro_rest']:+.4f} je Rest)",
        f"  pI               {s['pi']:.2f} (EMBOSS)   {s['pi_bjellqvist']:.2f} (Bjellqvist/ProtParam)",
        f"  Turn N/G/P/S     {s['turn_anteil'] * 100:.1f} %",
        f"  hydrophob        {s['hydrophob_anteil'] * 100:.1f} %   laengste Folge {s['longest_hydrophob']}",
        f"  geladen D/E/K/R  {s['geladen_anteil'] * 100:.1f} %",
        f"  Cysteine         {s['cys']}",
        f"  max KD N-Term    {s['nterm_kd15']:+.2f}   15er-Fenster ab Rest {s['nterm_kd15_ab']}",
    ]
    o = s.get("ohne_tag")
    if o:
        z += [
            f"  --- ohne die ersten {s['tag_bis']} Reste (erkannte Vektor-Motive) ---",
            f"  Laenge           {o['laenge']}",
            f"  GRAVY            {o['gravy']:+.3f}",
            f"  Nettoladung pH 7 {o['nettoladung']:+.1f}",
            f"  pI               {o['pi']:.2f} (EMBOSS)   {o['pi_bjellqvist']:.2f} (Bjellqvist)",
            f"  Cysteine         {o['cys']}",
        ]
    hw = hinweise(s, arbeits_ph)
    if hw:
        z.append("  Hinweise:")
        z += [f"    - {h}" for h in hw]
    z.append(
        "  Kein Gesamturteil: die veroeffentlichten Modelle sind trainiert "
        "(Protein-Sol)\n  oder ihre Koeffizienten in den Quellen "
        "widerspruechlich (Wilkinson-Harrison).\n  Fuer eine validierte Zahl "
        "die FASTA in protein-sol.manchester.ac.uk geben."
    )
    return "\n".join(z)


def main(argv):
    if not argv:
        print(__doc__)
        return 1
    nur_fasta = "--fasta" in argv
    ziele = [a for a in argv if not a.startswith("--")]
    for pfad in ziele:
        if pfad.endswith(".json"):
            with open(pfad, encoding="utf-8") as f:
                cfg = json.load(f)
            label = cfg["holo"][0]
            s = cfg["strukturen"][label]
            pfad = os.path.join(cfg.get("ordner", "."), s["datei"])
            kette = s["kette"]
        else:
            kette = "A"
        seq, herkunft = hole_sequenz(pfad, kette)
        name = os.path.splitext(os.path.basename(pfad))[0]
        if nur_fasta:
            print(fasta(name, seq))
        else:
            print(f"=== {pfad} (Kette {kette}) ===")
            print(bericht(seq, herkunft, name))
            print()
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
