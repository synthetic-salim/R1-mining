#!/usr/bin/env python3
"""
R1-Pipeline: apo/holo-Konformationsanalyse und Epitop-Vorhersage.

Superpositionsfrei (Differenz-Distanzmatrix auf internen CA-CA-Abstaenden).
Liest mmCIF (auch .gz) direkt als Text -- kein ChimeraX, kein gemmi.

Aufruf:
    python r1_pipeline.py config.json
    python r1_pipeline.py --beispiel         # schreibt eine Beispiel-config

Braucht nur numpy:
    python -m pip install numpy
"""

import gzip
import itertools
import json
import os
import sys

import numpy as np

# ----------------------------------------------------------------------------
# mmCIF lesen
# ----------------------------------------------------------------------------


def _open(path):
    return gzip.open(path, "rt", errors="ignore") if path.endswith(".gz") else open(
        path, "rt", errors="ignore"
    )


def lese_cif(path):
    """Gibt (cols, rows) der _atom_site-Schleife zurueck.

    Robust gegen unterschiedliche Spaltenreihenfolgen; ignoriert alles ausser
    ATOM/HETATM. Bewusst primitiv -- mmCIF-Multiline-Werte kommen in
    _atom_site nicht vor.
    """
    cols, rows = {}, []
    with _open(path) as f:
        for line in f:
            if line.startswith("_atom_site."):
                cols[line.strip().split(".", 1)[1]] = len(cols)
            elif line.startswith(("ATOM", "HETATM")):
                rows.append(line.split())
    if not cols:
        raise ValueError(f"keine _atom_site-Schleife in {path}")
    return cols, rows


def _spalte(cols, *namen):
    """Erste vorhandene Spalte aus einer Praeferenzliste.

    AHoJ-Output hat nur label_seq_id, PDB-Downloads haben beides. auth_* ist
    die PDB-Nummerierung und damit die, die man im Paper wiederfindet --
    deshalb zuerst.
    """
    for n in namen:
        if n in cols:
            return cols[n]
    raise KeyError(f"keine der Spalten {namen} vorhanden")


def ca_koordinaten(path, kette):
    """{resnum: xyz} fuer die CA-Atome einer Kette.

    Filtert auf element == C, sonst werden Calcium-Ionen (comp CA, atom CA)
    mitgezaehlt. Erste Konformation gewinnt bei Altloc.
    """
    cols, rows = lese_cif(path)
    iG, iA = cols["group_PDB"], cols["label_atom_id"]
    iN = _spalte(cols, "auth_asym_id", "label_asym_id")
    iE = cols.get("type_symbol")
    iS = _spalte(cols, "auth_seq_id", "label_seq_id")
    ix, iy, iz = cols["Cartn_x"], cols["Cartn_y"], cols["Cartn_z"]
    out = {}
    for r in rows:
        if r[iG] != "ATOM" or r[iA] != "CA" or r[iN] != kette:
            continue
        if iE is not None and r[iE] != "C":
            continue
        try:
            num = int(r[iS])
        except ValueError:
            continue
        if num in out:          # Altloc: erste behalten
            continue
        out[num] = np.array([float(r[ix]), float(r[iy]), float(r[iz])])

    if out:
        return out

    # Kette nicht gefunden. Enthaelt die Datei genau eine Proteinkette, ist das
    # fast immer eine Umbenennung durch das Alignment-Tool -- dann die
    # vorhandene nehmen und das sagen, statt abzubrechen.
    vorhanden = sorted(
        {r[iN] for r in rows if r[iG] == "ATOM" and r[iA] == "CA"}
    )
    if len(vorhanden) == 1:
        print(
            f"    [i] {os.path.basename(path)}: Kette {kette} nicht da, "
            f"nehme {vorhanden[0]}"
        )
        return ca_koordinaten(path, vorhanden[0])
    raise ValueError(
        f"keine CA-Atome fuer Kette {kette} in {path} -- vorhanden: {vorhanden}"
    )


def heteroatome(path):
    """{comp_id: atomzahl} aller HETATM ausser Wasser -- zur Kontrolle."""
    cols, rows = lese_cif(path)
    iG, iC = cols["group_PDB"], cols["label_comp_id"]
    het = {}
    for r in rows:
        if r[iG] == "HETATM" and r[iC] != "HOH":
            het[r[iC]] = het.get(r[iC], 0) + 1
    return het


# ----------------------------------------------------------------------------
# DDM
# ----------------------------------------------------------------------------


def innere_abstaende(koord, reste):
    P = np.array([koord[n] for n in reste])
    return np.linalg.norm(P[:, None, :] - P[None, :, :], axis=2)


def ddm_tabelle(matrizen, ref):
    """Mittlere und maximale Abstandsaenderung jeder Struktur gegen die Referenz."""
    D0 = matrizen[ref]
    zeilen = []
    for label, D in matrizen.items():
        d = np.abs(D - D0)
        zeilen.append((label, float(d.mean()), float(d.max())))
    return sorted(zeilen, key=lambda z: -z[1])


# ----------------------------------------------------------------------------
# Modus 1: Verschiebung pro Rest (DctB-Typ)
# ----------------------------------------------------------------------------


def profil(matrizen, label, ref):
    return np.abs(matrizen[label] - matrizen[ref]).mean(axis=1)


def modus_shift(matrizen, reste, ref, holo, null, z_min, shift_min):
    """Reste, die in ALLEN holo-Ketten sowohl z > z_min als auch > shift_min zeigen."""
    pn = np.array([profil(matrizen, l, ref) for l in null])
    if len(null) < 3:
        raise ValueError("fuer die Nullverteilung mindestens 3 Ketten gleichen Zustands")
    mu, sd = pn.mean(axis=0), pn.std(axis=0, ddof=1)
    sd = np.where(sd < 1e-6, 1e-6, sd)

    treffer = []
    for i, resnum in enumerate(reste):
        ps = [profil(matrizen, l, ref)[i] for l in holo]
        zs = [(p - mu[i]) / sd[i] for p in ps]
        if all(z > z_min for z in zs) and all(p > shift_min for p in ps):
            treffer.append((resnum, float(min(zs)), float(min(ps))))
    return treffer, mu, sd


# ----------------------------------------------------------------------------
# Modus 2: Komposit-Paare (XylF-Typ)
# ----------------------------------------------------------------------------


def modus_composite(matrizen, reste, ref, holo, d_offen, d_zu):
    """Restpaare, die im Referenzzustand weit und in ALLEN holo-Ketten nah sind."""
    D0 = matrizen[ref]
    Dh = [matrizen[l] for l in holo]
    n = len(reste)
    paare = []
    for i, j in itertools.combinations(range(n), 2):
        if D0[i, j] <= d_offen:
            continue
        if all(D[i, j] < d_zu for D in Dh):
            paare.append(
                (reste[i], reste[j], float(D0[i, j]), float(max(D[i, j] for D in Dh)))
            )
    return sorted(paare, key=lambda p: -(p[2] - p[3]))


# ----------------------------------------------------------------------------
# SASA
# ----------------------------------------------------------------------------


VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "SE": 1.90,
       "H": 1.20, "F": 1.47, "CL": 1.75, "BR": 1.85, "I": 1.98}
VDW_DEFAULT = 1.70
PROBE = 1.4


def _kugelpunkte(n):
    """n annaehernd gleichverteilte Punkte auf der Einheitskugel (Fibonacci)."""
    i = np.arange(n, dtype=float) + 0.5
    phi = np.arccos(1.0 - 2.0 * i / n)
    theta = np.pi * (1.0 + 5.0 ** 0.5) * i
    return np.column_stack(
        [np.cos(theta) * np.sin(phi), np.sin(theta) * np.sin(phi), np.cos(phi)]
    )


def sasa_pro_rest(path, kette, n_punkte=200):
    """{resnum: SASA in A^2} nach Shrake-Rupley. Nur numpy, kein freesasa.

    Jedes Atom bekommt eine Kugel mit Radius vdW + Sondenradius. Auf der Kugel
    liegen n_punkte Testpunkte; gezaehlt wird, wie viele davon in keiner
    Nachbarkugel liegen. Dieser Anteil mal Kugelflaeche ist die zugaengliche
    Flaeche des Atoms; die Atomflaechen werden pro Rest summiert.

    Gerechnet wird auf der isolierten Kette -- bei einem Dimer ist das die
    konservative Variante (das Epitop muss am Monomer zugaenglich sein).
    """
    cols, rows = lese_cif(path)
    iG, iA = cols["group_PDB"], cols["label_atom_id"]
    iN = _spalte(cols, "auth_asym_id", "label_asym_id")
    iS = _spalte(cols, "auth_seq_id", "label_seq_id")
    iE = cols.get("type_symbol")
    ix, iy, iz = cols["Cartn_x"], cols["Cartn_y"], cols["Cartn_z"]

    xyz, radien, resnum = [], [], []
    seen = set()
    for r in rows:
        if r[iG] != "ATOM" or r[iN] != kette:
            continue
        el = (r[iE] if iE is not None else r[iA][0]).upper()
        if el == "H":                       # Wasserstoffe zaehlen nicht mit
            continue
        try:
            num = int(r[iS])
        except ValueError:
            continue
        key = (num, r[iA])
        if key in seen:                     # Altloc: erste behalten
            continue
        seen.add(key)
        xyz.append([float(r[ix]), float(r[iy]), float(r[iz])])
        radien.append(VDW.get(el, VDW_DEFAULT) + PROBE)
        resnum.append(num)

    if not xyz:
        return None

    xyz = np.asarray(xyz)
    radien = np.asarray(radien)
    resnum = np.asarray(resnum)
    punkte = _kugelpunkte(n_punkte)
    flaeche_pro_punkt = 4.0 * np.pi / n_punkte

    # Nachbarschaftsliste: weiter als r_i + r_j kann kein Atom stoeren.
    rmax = radien.max()
    out = {}
    for i in range(len(xyz)):
        d = np.linalg.norm(xyz - xyz[i], axis=1)
        nb = np.where((d < radien[i] + rmax) & (d > 1e-6))[0]
        test = xyz[i] + punkte * radien[i]
        frei = np.ones(n_punkte, dtype=bool)
        for j in nb:
            if not frei.any():
                break
            frei &= np.sum((test - xyz[j]) ** 2, axis=1) > radien[j] ** 2
        a = flaeche_pro_punkt * radien[i] ** 2 * frei.sum()
        out[resnum[i]] = out.get(resnum[i], 0.0) + float(a)
    return out


# ----------------------------------------------------------------------------
# Geometrie
# ----------------------------------------------------------------------------


def patches(resnums, koord, max_dist=12.0):
    """Gruppiert Reste in raeumlich zusammenhaengende Patches (Single-Linkage)."""
    rest = list(resnums)
    gruppen = []
    while rest:
        g = [rest.pop(0)]
        geaendert = True
        while geaendert:
            geaendert = False
            for r in list(rest):
                if any(np.linalg.norm(koord[r] - koord[m]) < max_dist for m in g):
                    g.append(r)
                    rest.remove(r)
                    geaendert = True
        gruppen.append(sorted(g))
    return sorted(gruppen, key=len, reverse=True)


def footprint(kern, koord, radius):
    """Alle Reste innerhalb radius um irgendeinen Kernrest (Binder-Reichweite)."""
    return sorted(
        n
        for n, xyz in koord.items()
        if any(np.linalg.norm(xyz - koord[k]) < radius for k in kern if k in koord)
    )


def ligandenabstand(path, kette, resnums, ligand):
    """(min, max) Abstand der CA dieser Reste zum naechsten Ligandenatom."""
    cols, rows = lese_cif(path)
    iG, iC = cols["group_PDB"], cols["label_comp_id"]
    ix, iy, iz = cols["Cartn_x"], cols["Cartn_y"], cols["Cartn_z"]
    lig = np.array(
        [
            [float(r[ix]), float(r[iy]), float(r[iz])]
            for r in rows
            if r[iG] == "HETATM" and r[iC] == ligand
        ]
    )
    if len(lig) == 0:
        return None
    ca = ca_koordinaten(path, kette)
    ds = [
        float(np.linalg.norm(lig - ca[n], axis=1).min()) for n in resnums if n in ca
    ]
    return (min(ds), max(ds)) if ds else None


# ----------------------------------------------------------------------------
# Hauptlauf
# ----------------------------------------------------------------------------


BEISPIEL = {
    "name": "XylF / Xylose",
    "mode": "composite",
    "ordner": ".",
    "strukturen": {
        "3m9w A": {"datei": "3m9w.cif", "kette": "A", "zustand": "apo"},
        "3m9x A": {"datei": "3m9x.cif", "kette": "A", "zustand": "holo_offen"},
        "3ma0 A": {"datei": "3ma0.cif", "kette": "A", "zustand": "holo"},
        "3ma0 B": {"datei": "3ma0.cif", "kette": "B", "zustand": "holo"},
        "3ma0 C": {"datei": "3ma0.cif", "kette": "C", "zustand": "holo"},
    },
    "referenz": "3m9w A",
    "holo": ["3ma0 A", "3ma0 B", "3ma0 C"],
    "null": ["3ma0 A", "3ma0 B", "3ma0 C"],
    "ligand": "XYS",
    "z_min": 3.0,
    "shift_min": 1.0,
    "d_offen": 15.0,
    "d_zu": 10.0,
    "sasa_min": 20.0,
    "linker_radius": 9.0,
}


class _Tee:
    """Schreibt gleichzeitig auf stdout und in eine Datei.

    Damit bleibt der Report im Terminal sichtbar und liegt trotzdem auf
    Platte -- ohne dass man beim Aufruf umleiten muss.
    """

    def __init__(self, stream, datei):
        self.stream = stream
        self.datei = datei

    def write(self, s):
        self.stream.write(s)
        self.datei.write(s)
        return len(s)

    def flush(self):
        self.stream.flush()
        self.datei.flush()


def steckbrief(cfg):
    """Den "steckbrief"-Block der Config unter den Report schreiben.

    Reine Textausgabe, keine Rechnung. Zweck: der Report soll allein lesbar
    sein. Die Zahlen sagen, *wie stark* sich etwas bewegt -- nicht, was das
    Protein misst, welche Faltungsklasse es hat und warum uns das nuetzt. Das
    stand bisher nur in NOTES.md und fehlte dem, der eine einzelne Datei aus
    runs/ in die Hand bekommt.

    Gedruckt wird, was da ist -- fehlt der Block, bleibt es still. Erfunden
    wird nichts: die Felder kommen aus der Config, nicht aus dem Skript.
    """
    sb = cfg.get("steckbrief")
    if not sb:
        return

    # Reihenfolge fest, damit alle Reports gleich aussehen. Was nicht in
    # dieser Liste steht, kommt hinten dran, statt verschluckt zu werden.
    bekannt = [
        ("protein", "Protein"),
        ("organismus", "Organismus"),
        ("analyt", "Analyt"),
        ("rolle", "Sensorfunktion"),
        ("domaene", "Domaenentyp"),
        ("mechanismus", "Mechanismus"),
        ("mehrwert", "Mehrwert fuer R1"),
        ("vorbehalt", "Vorbehalt"),
    ]
    rest = [(k, k.capitalize()) for k in sb if k not in dict(bekannt)]

    print("\n" + "=" * 72)
    print("=== Steckbrief ===")
    for key, label in bekannt + rest:
        wert = sb.get(key)
        if not wert:
            continue
        # Weicher Umbruch bei 72 Zeichen, eingerueckt unter das Label --
        # die Reports werden im Terminal und im Editor gelesen.
        breite, zeile, zeilen = 54, "", []
        for wort in str(wert).split():
            if zeile and len(zeile) + 1 + len(wort) > breite:
                zeilen.append(zeile)
                zeile = wort
            else:
                zeile = f"{zeile} {wort}".strip()
        zeilen.append(zeile)
        print(f"  {label:<16s} {zeilen[0]}")
        for z in zeilen[1:]:
            print(f"  {'':<16s} {z}")


def main(cfg):
    """Analyse laufen lassen, dann den Steckbrief anhaengen.

    Der Steckbrief gehoert unter *jeden* Report, auch unter einen, der kein
    Epitop findet -- bei den verworfenen Kandidaten ist die Einordnung sogar
    das Wertvollste, was in der Datei steht. _analyse() kehrt an mehreren
    Stellen frueh zurueck; deshalb die Trennung, statt den Druck an jedes
    return anzuhaengen.
    """
    _analyse(cfg)
    loeslichkeit(cfg)
    steckbrief(cfg)


def loeslichkeit(cfg):
    """Sequenzdeskriptoren der holo-Kette unter den Report schreiben.

    Liegt in sequenz.py, damit build_site.py dieselben Zahlen benutzt. Fehlt
    das Modul, bleibt es still -- die Analyse haengt nicht davon ab.
    """
    if not cfg.get("loeslichkeit", True):
        return
    try:
        from sequenz import bericht, hole_sequenz
    except ImportError:
        return
    label = cfg["holo"][0]
    s = cfg["strukturen"][label]
    pfad = os.path.join(cfg.get("ordner", "."), s["datei"])
    if not os.path.exists(pfad):
        return
    try:
        seq, herkunft = hole_sequenz(pfad, s["kette"])
    except (ValueError, KeyError, OSError) as e:
        print(f"\n[!] Loeslichkeits-Screen uebersprungen: {e}")
        return
    if len(seq) < 30:
        print(f"\n[!] Loeslichkeits-Screen uebersprungen: Sequenz zu kurz ({len(seq)})")
        return
    print()
    print(bericht(seq, herkunft, label, cfg.get("arbeits_ph", 7.4)))


def _analyse(cfg):
    ordner = cfg.get("ordner", ".")
    strukturen = cfg["strukturen"]
    ref = cfg["referenz"]
    holo = cfg["holo"]
    null = cfg.get("null", holo)

    print(f"=== {cfg.get('name', 'R1-Kandidat')} ===")
    print(f"Modus: {cfg['mode']}   Referenz: {ref}\n")

    # --- 1. laden und Inventur -------------------------------------------
    print("--- Inventur ---")
    koords, pfade = {}, {}
    for label, s in strukturen.items():
        p = os.path.join(ordner, s["datei"])
        if not os.path.exists(p):
            sys.exit(f"FEHLT: {p}")
        pfade[label] = p
        koords[label] = ca_koordinaten(p, s["kette"])
        # "versatz" zieht eine abweichende Kettennummerierung gerade.
        # Gesetzt wird er von nummerierung.py und nur mit Beleg ueber die
        # Restnamen -- hier wird er angewandt und in der Inventur genannt,
        # damit im Report steht, dass umnummeriert wurde (Regel 11).
        versatz = s.get("versatz", 0)
        if versatz:
            koords[label] = {n + versatz: xyz
                             for n, xyz in koords[label].items()}
        het = heteroatome(p)
        hetstr = ", ".join(f"{k}*{v}" for k, v in sorted(het.items())) or "-"
        nums = sorted(koords[label])
        marke = f"  [Versatz {versatz:+d}]" if versatz else ""
        print(
            f"{label:12s} {s['zustand']:12s} {nums[0]}-{nums[-1]} "
            f"({len(nums)} CA)  HET: {hetstr}{marke}"
        )

    # --- 2. gemeinsame Reste ---------------------------------------------
    reste = sorted(set.intersection(*[set(k) for k in koords.values()]))
    if not reste:
        sys.exit("FEHLER: kein gemeinsamer Restbereich -- Kettennummerierung pruefen")
    print(f"\ngemeinsame Reste: {len(reste)}  ({reste[0]}-{reste[-1]})")

    matrizen = {l: innere_abstaende(k, reste) for l, k in koords.items()}

    # --- 3. DDM-Rangfolge -------------------------------------------------
    print("\n--- DDM-Rangfolge (gegen Referenz) ---")
    print(f"{'Struktur':12s} {'Zustand':12s} {'mittel':>8s} {'max':>8s}")
    for label, m, mx in ddm_tabelle(matrizen, ref):
        print(
            f"{label:12s} {strukturen[label]['zustand']:12s} {m:8.2f} {mx:8.2f}"
        )

    rang = {l: m for l, m, _ in ddm_tabelle(matrizen, ref)}
    sig = np.mean([rang[l] for l in holo])
    rausch = np.std([rang[l] for l in null], ddof=1) if len(null) > 1 else float("nan")
    if rausch > 0:
        print(f"\nSignal/Rauschen: {sig / rausch:.1f}")

    # --- 4. Kern finden ---------------------------------------------------
    if cfg["mode"] == "shift":
        print("\n--- Reste mit Verschiebung ---")
        treffer, mu, sd = modus_shift(
            matrizen, reste, ref, holo, null,
            cfg.get("z_min", 3.0), cfg.get("shift_min", 1.0),
        )
        print(f"Nullverteilung: SD {sd.min():.2f}-{sd.max():.2f} A")
        print(f"Kriterien: z > {cfg.get('z_min', 3.0)} UND > {cfg.get('shift_min', 1.0)} A in allen holo-Ketten")
        print(f"\n{len(treffer)} Reste:")
        for num, z, p in treffer:
            print(f"  {num:5d}  z={z:6.1f}  {p:5.2f} A")
        kern = [t[0] for t in treffer]

    elif cfg["mode"] == "composite":
        print("\n--- Restpaare, die zusammenkommen ---")
        paare = modus_composite(
            matrizen, reste, ref, holo,
            cfg.get("d_offen", 15.0), cfg.get("d_zu", 10.0),
        )
        print(f"Kriterien: > {cfg.get('d_offen', 15.0)} A in {ref}, < {cfg.get('d_zu', 10.0)} A in allen holo-Ketten")
        print(f"\n{len(paare)} Paare:")
        for a, b, do, dz in paare:
            print(f"  {a:5d} <-> {b:5d}   {do:5.1f} -> {dz:5.1f} A   (-{do - dz:.1f})")
        kern = sorted({a for a, _, _, _ in paare} | {b for _, b, _, _ in paare})

    else:
        sys.exit("mode muss 'shift' oder 'composite' sein")

    if not kern:
        print("\nKein Kern gefunden -- Kriterien lockern oder Kandidat verwerfen.")
        return

    # --- 5. SASA-Filter ---------------------------------------------------
    holo_ref = holo[0]
    sasa = sasa_pro_rest(pfade[holo_ref], strukturen[holo_ref]["kette"])
    if sasa is None:
        print("\n[!] keine Atome gefunden -- SASA-Filter uebersprungen.")
        kern_exp = kern
        flaeche = None
    else:
        smin = cfg.get("sasa_min", 20.0)
        kern_exp = [n for n in kern if sasa.get(n, 0.0) > smin]
        flaeche = sum(sasa.get(n, 0.0) for n in kern_exp)
        print(f"\n--- SASA (in {holo_ref}, Schwelle {smin} A^2) ---")
        for n in kern:
            mark = "" if n in kern_exp else "   <- verworfen"
            print(f"  {n:5d}  {sasa.get(n, 0.0):7.1f} A^2{mark}")
        print(f"\n{len(kern_exp)} exponierte Reste, {flaeche:.0f} A^2")

    if not kern_exp:
        print("\nAlles begraben -- kein zugaengliches Epitop.")
        return

    # --- 6. Geometrie -----------------------------------------------------
    kh = koords[holo_ref]
    gruppen = patches(kern_exp, kh)
    radius = cfg.get("linker_radius", 9.0)
    lig = cfg.get("ligand")

    # Ein Binder bindet EIN Patch. Deshalb Footprint pro Patch, nicht ueber
    # alle Kernreste -- sonst zieht ein isolierter Einzelrest am anderen Ende
    # des Proteins die Zahlen auseinander.
    print(f"\n--- Patches (Footprint-Radius {radius} A) ---")
    for i, g in enumerate(gruppen, 1):
        kopf = f"  Patch {i}: {len(g)} Reste  {g}"
        if len(g) < cfg.get("patch_min", 3):
            print(kopf + "   <- zu klein fuer ein Epitop")
            continue
        print(kopf)
        if sasa is not None:
            pf = sum(sasa.get(n, 0.0) for n in g)
            # Massgeblich ist die bewegliche Flaeche, nicht das 700-900-Fenster:
            # das ist, was ein Paratop insgesamt bedeckt. Siehe CLAUDE.md.
            # Das Urteil haengt am Durchmesser: eine verkettete Gruppe ist
            # kein Epitop, ihre Flaeche also keine Patchflaeche (Regel 8).
            P = np.array([kh[n] for n in g])
            dm = float(np.linalg.norm(P[:, None, :] - P[None, :, :], axis=2).max())
            if dm > 25.0 * 1.08:
                urteil = (f"Durchmesser {dm:.1f} A > ~25, verkettet - "
                          "Flaeche erst nach Neuclustern gueltig")
            elif pf >= 500:
                urteil = f"Durchmesser {dm:.1f} A, Flaeche reicht"
            else:
                urteil = f"Durchmesser {dm:.1f} A, Flaeche unter ~500, zu klein"
            print(f"      Patchflaeche: {pf:.0f} A^2   ({urteil})")
        fp = footprint(g, kh, radius)
        print(f"      Footprint: {len(fp)} Reste, davon {100.0 * len(g) / len(fp):.0f} % beweglich")
        if sasa is not None:
            print(
                f"      Footprintflaeche: {sum(sasa.get(n, 0.0) for n in fp):.0f} A^2"
                "   (Scaffold-Paratop deckt typisch 700-900)"
            )
        if lig:
            d = ligandenabstand(
                pfade[holo_ref], strukturen[holo_ref]["kette"], g, lig
            )
            if d:
                print(f"      Abstand zu {lig}: {d[0]:.1f} - {d[1]:.1f} A")

    # --- 7. Zusammenfassung ----------------------------------------------
    gross = [g for g in gruppen if len(g) >= cfg.get("patch_min", 3)]
    print("\n=== Epitop-Kandidaten ===")
    if not gross:
        print("Nur Einzelreste -- kein zusammenhaengendes Epitop.")
    for i, g in enumerate(gross, 1):
        fl = f", {sum(sasa.get(n, 0.0) for n in g):.0f} A^2" if sasa else ""
        print(f"Patch {i}: {', '.join(str(n) for n in g)}  ({len(g)} Reste{fl})")
    verworfen = [n for g in gruppen if g not in gross for n in g]
    if verworfen:
        print(f"Einzelreste (verworfen): {', '.join(str(n) for n in verworfen)}")


if __name__ == "__main__":
    if len(sys.argv) == 2 and sys.argv[1] == "--beispiel":
        with open("config_beispiel.json", "w") as f:
            json.dump(BEISPIEL, f, indent=2)
        print("config_beispiel.json geschrieben")
    elif len(sys.argv) == 2:
        with open(sys.argv[1]) as f:
            cfg = json.load(f)
        # "ausgabe": Pfad fuer den Report. Relative Pfade zaehlen vom
        # Arbeitsverzeichnis, nicht von "ordner" -- der zeigt auf die
        # Strukturen, nicht auf die Ergebnisse.
        ziel = cfg.get("ausgabe")
        if not ziel:
            main(cfg)
        else:
            verz = os.path.dirname(os.path.abspath(ziel))
            if verz:
                os.makedirs(verz, exist_ok=True)
            alt = sys.stdout
            with open(ziel, "w") as rep:
                sys.stdout = _Tee(alt, rep)
                try:
                    main(cfg)
                finally:
                    sys.stdout = alt
            print(f"\n[Report geschrieben: {os.path.abspath(ziel)}]")
    else:
        print(__doc__)
        sys.exit(1)
