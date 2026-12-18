#!/usr/bin/env python3
"""Baut die Datendatei fuer die interaktive Seite in site/.

    python build_site.py                      # alle config_*.json
    python build_site.py config_cbp.json      # nur eine

Der Sinn: die Seite soll zeigen, was die Reports nur als Zahl sagen -- wo
sich das Protein bewegt, wie stark, und wo der Patch sitzt, an den ein Binder
koennte. Dazu braucht sie Koordinaten, und zwar nur die CA-Spur: das sind
wenige Kilobyte pro Kandidat, waehrend die .cif-Dateien Megabyte haben und
nach .gitignore ohnehin nicht im Repo liegen. site/daten.json ist damit die
Bruecke -- sie wird committet, die Strukturen nicht.

Neue Kandidaten brauchen hier nichts: was eine config_*.json hat, landet
automatisch auf der Seite. Die Einordnung hits/miss liest das Skript aus dem
"ausgabe"-Pfad, den Text aus dem "steckbrief"-Block.

Nur numpy, wie die Pipeline.
"""

import glob
import json
import os
import sys
import time
import urllib.error
import urllib.request

import numpy as np

from sequenz import fasta, hinweise, hole_sequenz, screen
from r1_pipeline import (
    ca_koordinaten,
    footprint,
    innere_abstaende,
    lese_cif,
    modus_composite,
    modus_shift,
    patches,
    sasa_pro_rest,
)

# Ab diesem Durchmesser ist ein "Patch" ein Verkettungsartefakt und wird neu
# geclustert -- Regel 8. Bei AlgQ1 waren es 45,7 A, bei CBP 42,2 A.
MAX_DURCHMESSER = 25.0

# Zwei Reste gelten als starr zueinander, wenn sich ihr Abstand um weniger
# als das aendert. Deutlich ueber dem Kettenrauschen (0,2-0,5 A) und deutlich
# unter einem echten Scharniersignal (1,4-2,2 A).
STARR_TOL = 1.0


def kabsch(P, Q):
    """Rotation+Translation, die P auf Q legt. Gibt (R, t) zurueck."""
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    return R, qc - R @ pc


def starrkoerper(E, reste, tol=STARR_TOL, min_groesse=12):
    """Reste in Gruppen zerlegen, die sich intern kaum verformen.

    E ist |D_apo - D_holo|. Eine Gruppe ist eine Menge, in der *jedes*
    Restpaar unter tol bleibt -- nicht nur im Mittel. Genau daran ist die
    grobe Lappengrenze bei CBP aufgefallen: Mittelwert 0,49 A sah starr aus,
    das interne Maximum lag bei 16,4 A.

    Greedy: wer die meisten starren Partner hat, eroeffnet die Gruppe; dann
    kommt dazu, wer zu allen bisherigen Mitgliedern passt.
    """
    P = E < tol
    np.fill_diagonal(P, True)
    offen = np.ones(len(reste), dtype=bool)
    gruppen = []

    while offen.sum() >= min_groesse:
        # Grad nur innerhalb der noch offenen Reste zaehlen.
        grad = (P & offen[None, :]).sum(1) * offen
        start = int(grad.argmax())
        mitglieder = [start]
        maske = np.zeros(len(reste), dtype=bool)
        maske[start] = True
        # Kandidaten in der Reihenfolge ihres Grades -- so wachsen die
        # Gruppen um ihren Kern und nicht um einen Randrest.
        for k in np.argsort(-grad):
            k = int(k)
            if not offen[k] or maske[k]:
                continue
            if P[k][maske].all():
                maske[k] = True
                mitglieder.append(k)
        if len(mitglieder) < min_groesse:
            break
        gruppen.append(sorted(mitglieder))
        offen &= ~maske

    gruppen.sort(key=len, reverse=True)
    return gruppen


def durchmesser(koord, gruppe):
    if len(gruppe) < 2:
        return 0.0
    P = np.array([koord[n] for n in gruppe])
    return float(np.linalg.norm(P[:, None] - P[None], axis=2).max())


STUFEN = (12.0, 10.0, 9.0, 8.0, 7.0, 6.0, 5.0)


def patches_geprueft(kern, koord):
    """patches() mit der Durchmesser-Pruefung aus Regel 8.

    Gibt (gruppen, max_dist) zurueck. Enger clustern, bis keine Gruppe mehr
    ueber MAX_DURCHMESSER liegt -- sonst meldet die Seite denselben
    zusammengeketteten Unsinn wie der Report.

    MAX_DURCHMESSER ist bewusst mit Toleranz gefasst: die Regel heisst
    "~25 A", und eine Gruppe bei 25,1 A ist keine verkettete. Ohne die
    Toleranz wurde bei XylF eine brauchbare 504-A^2-Gruppe wegen 0,1 A in
    zwei Bruchstuecke zerlegt.
    """
    grenze = MAX_DURCHMESSER * 1.08
    for md in STUFEN:
        gruppen = patches(kern, koord, max_dist=md)
        gross = [g for g in gruppen if len(g) >= 3]
        if not gross or max(durchmesser(koord, g) for g in gross) <= grenze:
            return gruppen, md
    return gruppen, md


def stufenleiter(kern, koord, sasa, patch_min):
    """Alle Clusterstufen nebeneinander -- damit nichts unsichtbar wegfaellt.

    Die Seite soll zeigen, dass die Wahl von max_dist das Ergebnis macht, und
    welche Reste bei welcher Stufe aus dem Raster fallen.
    """
    aus = []
    for md in STUFEN:
        gruppen = patches(kern, koord, max_dist=md)
        aus.append({
            "md": md,
            "gruppen": [
                {
                    "n": len(g),
                    "flaeche": round(sum(sasa.get(n, 0.0) for n in g), 1),
                    "durchmesser": round(durchmesser(koord, g), 1),
                    "zu_klein": len(g) < patch_min,
                }
                for g in gruppen
            ],
        })
        if len(gruppen) == len(kern):     # alles zerfallen, tiefer sinnlos
            break
    return aus


# 2D-Strukturformeln kommen von PDBeChem (EBI). Die Dateien sind von RDKit
# erzeugt, selbstenthaltend und haben einen weissen Hintergrund -- sie
# funktionieren damit in beiden Themes und brauchen keinen externen Abruf aus
# der Seite heraus, was im Artifact ohnehin gesperrt waere.
LIGAND_SVG = "https://www.ebi.ac.uk/pdbe/static/files/pdbechem_v2/{}_200.svg"


def hole_ligandbilder(codes, ordner=os.path.join("site", "liganden")):
    """Fehlende Ligandenbilder nachladen. Vorhandene bleiben unberuehrt."""
    os.makedirs(ordner, exist_ok=True)
    da = {}
    for code in sorted({c for c in codes if c}):
        ziel = os.path.join(ordner, f"{code}.svg")
        if os.path.exists(ziel) and os.path.getsize(ziel) > 500:
            da[code] = ziel
            continue
        try:
            req = urllib.request.Request(
                LIGAND_SVG.format(code), headers={"User-Agent": "r1-pipeline-site/1.0"}
            )
            with urllib.request.urlopen(req, timeout=30) as r:
                daten = r.read()
            if b"<svg" not in daten[:400]:
                raise ValueError("kein SVG")
            with open(ziel, "wb") as f:
                f.write(daten)
            print(f"  + {ziel}  ({len(daten)} B)")
            da[code] = ziel
        except (urllib.error.URLError, OSError, ValueError) as e:
            print(f"  ! {code}: Strukturformel nicht geladen ({e})")
    return da


def hetatm_je_kette(path):
    """{kette: {comp_id: Zahl der Reste}} -- HETATM ohne Wasser.

    Pro Kette und pro *Rest*, nicht pro Atom: nur so sieht man, dass CBPs
    Ligand zwei NAG sind (Chitobiose) und nicht ein Zucker mit 29 Atomen.
    Genau diese Unterscheidung fehlt heteroatome() in der Pipeline, und das
    hat bei DctB die leere Kette verdeckt (Regel 3).
    """
    cols, rows = lese_cif(path)
    iG, iC = cols["group_PDB"], cols["label_comp_id"]
    iN = cols.get("auth_asym_id", cols.get("label_asym_id"))
    iS = cols.get("auth_seq_id", cols.get("label_seq_id"))
    gesehen, out = set(), {}
    for r in rows:
        if r[iG] != "HETATM" or r[iC] == "HOH":
            continue
        schluessel = (r[iN], r[iC], r[iS])
        if schluessel in gesehen:
            continue
        gesehen.add(schluessel)
        out.setdefault(r[iN], {}).setdefault(r[iC], 0)
        out[r[iN]][r[iC]] += 1
    return out


def ligand_atome(path, comp_id):
    """Alle Atome eines HETATM-Restes, ueber die ganze Datei.

    Bewusst nicht nach Kette gefiltert -- genau wie ligandenabstand() in der
    Pipeline. Bei BxlE und CBP sitzt der Zucker unter einer auth-Kette ohne
    CA-Atome; wer hier nach Kette filtert, findet ihn nie.
    """
    if not comp_id:
        return []
    cols, rows = lese_cif(path)
    iG, iC = cols["group_PDB"], cols["label_comp_id"]
    ix, iy, iz = cols["Cartn_x"], cols["Cartn_y"], cols["Cartn_z"]
    return [
        [float(r[ix]), float(r[iy]), float(r[iz])]
        for r in rows
        if r[iG] == "HETATM" and r[iC] == comp_id
    ]


def schublade(cfg):
    """hits / miss / unsortiert -- aus dem "ausgabe"-Pfad der Config."""
    ziel = (cfg.get("ausgabe") or "").replace("\\", "/")
    for s in ("hits", "miss"):
        if f"/{s}/" in ziel:
            return s
    return "unsortiert"


def ein_kandidat(pfad):
    with open(pfad, encoding="utf-8") as f:
        cfg = json.load(f)

    ordner = cfg.get("ordner", ".")
    strukturen = cfg["strukturen"]
    ref_label = cfg["referenz"]
    holo_label = cfg["holo"][0]

    def datei(label):
        return os.path.join(ordner, strukturen[label]["datei"])

    fehlt = [datei(l) for l in strukturen if not os.path.exists(datei(l))]
    if fehlt:
        print(f"  ! {pfad}: {fehlt[0]} fehlt -- uebersprungen")
        return None

    # Alle Strukturen laden, nicht nur das gezeigte Paar: der Kern muss mit
    # dem Report uebereinstimmen, und den rechnen modus_composite/modus_shift
    # ueber *alle* holo-Ketten (bzw. gegen die Nullverteilung).
    # "versatz" muss hier genauso gelten wie in r1_pipeline._analyse, sonst
    # beurteilt die Seite eine andere Paarung als der Report. Ohne das sah
    # Lactoferrin (P02788) hier 0 gemeinsame Reste, waehrend der Report mit
    # 688 rechnete.
    koords = {l: {n + s.get("versatz", 0): xyz for n, xyz
                  in ca_koordinaten(datei(l), s["kette"]).items()}
              for l, s in strukturen.items()}
    reste = sorted(set.intersection(*[set(k) for k in koords.values()]))
    if len(reste) < 20:
        print(f"  ! {pfad}: nur {len(reste)} gemeinsame Reste -- uebersprungen")
        return None
    matrizen = {l: innere_abstaende(k, reste) for l, k in koords.items()}

    apo, holo = koords[ref_label], koords[holo_label]
    A = np.array([apo[n] for n in reste])
    B = np.array([holo[n] for n in reste])
    E = np.abs(matrizen[holo_label] - matrizen[ref_label])

    # --- Starrkoerper und Superposition ---------------------------------
    # Die Pipeline rechnet superpositionsfrei, zum *Zeigen* braucht es aber
    # eine gemeinsame Lage. Welcher Teil dabei festgehalten wird, entscheidet,
    # was sich im Bild bewegt -- das ist eine Wahl der Darstellung und keine
    # Eigenschaft des Proteins. Deshalb werden mehrere Auflagen mitgeliefert
    # und die Seite laesst waehlen; sonst sieht ein Patch im festgehaltenen
    # Koerper aus, als bewege er sich nicht, obwohl er nur das Bezugssystem
    # ist. Genau diese Verwirrung hat XylF ausgeloest.
    gruppen = starrkoerper(E, reste)
    mitte = A.mean(0)

    auflagen = []
    kandidaten_auflage = (
        [(i, np.array(g)) for i, g in enumerate(gruppen[:3])]
        if gruppen else [(None, np.arange(len(reste)))]
    )
    for nr, idx in kandidaten_auflage:
        R, t = kabsch(B[idx], A[idx])
        auflagen.append({
            "koerper": None if nr is None else nr + 1,
            "n": int(len(idx)),
            "von": reste[int(idx.min())],
            "bis": reste[int(idx.max())],
            # fit = R @ p + t - mitte, damit die Seite nur multiplizieren muss
            "R": [round(v, 6) for v in R.flatten().tolist()],
            "t": [round(v, 4) for v in (t - mitte).tolist()],
        })

    # Fuer den Ligandabstand zaehlt eine Kette, die den Liganden auch
    # TRAEGT. Bei mehrfachspezifischen Bindeproteinen ist die erste
    # holo-Kette nicht zwangslaeufig die mit dem Haupt-Code: Q9CES5 bindet
    # Glutamin, Asparagin und Arginin, 6fxg traegt das Asparagin -- der
    # Abstand blieb dadurch leer, obwohl 8b5d das Glutamin zeigt, und der
    # wichtigste Pruefwert des Kandidaten fehlte in der Tabelle.
    lig_label = holo_label
    if cfg.get("ligand"):
        for kandidat in cfg["holo"]:
            if ligand_atome(datei(kandidat), cfg["ligand"]):
                lig_label = kandidat
                break
    lig = ligand_atome(datei(lig_label), cfg.get("ligand"))
    lig_koords = koords[lig_label]

    # Was sitzt wirklich in der holo-Kette? Der "ligand"-Code der Config ist
    # oft nur eine Komponente: CBPs Chitobiose sind zwei NAG, AlgQ1s
    # Oligosaccharide bestehen aus BEM/LGU/MAV/MAW gemischt.
    het = hetatm_je_kette(datei(lig_label))
    code = cfg.get("ligand")
    kopien = sum(k.get(code, 0) for k in het.values()) if code else 0
    begleiter = sorted(
        {c: n for k in het.values() for c, n in k.items() if c != code}.items(),
        key=lambda x: -x[1],
    )

    # Zu welchem Starrkoerper gehoert welcher Rest (fuer Faerbung und fuer
    # die Patchbewertung unten). -1 = keinem, also Scharnier oder Rand.
    koerper_von = [-1] * len(reste)
    for gi_, g_ in enumerate(gruppen):
        for i_ in g_:
            koerper_von[i_] = gi_

    # --- Kern, SASA, Patches --------------------------------------------
    sasa = sasa_pro_rest(datei(holo_label), strukturen[holo_label]["kette"]) or {}
    smin = cfg.get("sasa_min", 20.0)

    # Genau die Funktionen der Pipeline, damit der Kern dem Report gleicht.
    if cfg["mode"] == "composite":
        paare = modus_composite(
            matrizen, reste, ref_label, cfg["holo"],
            cfg.get("d_offen", 15.0), cfg.get("d_zu", 10.0),
        )
        kern = sorted({a for a, _, _, _ in paare} | {b for _, b, _, _ in paare})
        paar_liste = [[a, b, round(do, 1), round(dz, 1)] for a, b, do, dz in paare]
    else:
        treffer, _, _ = modus_shift(
            matrizen, reste, ref_label, cfg["holo"], cfg.get("null", cfg["holo"]),
            cfg.get("z_min", 3.0), cfg.get("shift_min", 1.0),
        )
        kern = [t[0] for t in treffer]
        paar_liste = []

    kern_exp = [n for n in kern if sasa.get(n, 0.0) > smin]

    def beschreibe(gruppen_p):
        out = []
        for g in gruppen_p:
            if len(g) < cfg.get("patch_min", 3):
                continue
            fp = footprint(g, holo, cfg.get("linker_radius", 9.0))
            dists = []
            if lig:
                # Die Ligandenatome und die CA MUESSEN aus derselben Kette
                # kommen. Stammen sie aus zwei Eintraegen, misst man den
                # Abstand zweier nicht superponierter Kristalle: bei Q9CES5
                # kamen so 80-91 A heraus, mehr als das Protein breit ist,
                # waehrend das Glutamin tatsaechlich 3,0 A von einem CA
                # seiner eigenen Kette sitzt.
                L = np.array(lig)
                for n in g:
                    if n in lig_koords:
                        dists.append(float(
                            np.linalg.norm(L - lig_koords[n], axis=1).min()))

            # Aendert der Patch seine *eigene* Form? Nur die Restpaare
            # innerhalb des Patches, superpositionsfrei. Bleibt das unter dem
            # Rauschband, ist die Eigenform in apo und holo dieselbe -- dann
            # kann ein Binder die Zustaende an dieser Stelle nicht
            # unterscheiden, so gross das Signal im restlichen Protein auch
            # ist. Das ist die Zahl, die XylF aussortiert.
            gi = [reste.index(n) for n in g]
            Eg = E[np.ix_(gi, gi)]
            koerper_hier = sorted({koerper_von[i] + 1 for i in gi if koerper_von[i] >= 0})

            out.append({
                "reste": g,
                "flaeche": round(sum(sasa.get(n, 0.0) for n in g), 1),
                "durchmesser": round(durchmesser(holo, g), 1),
                "footprint": len(fp),
                "beweglich": round(100.0 * len(g) / len(fp), 0) if fp else None,
                "lig_min": round(min(dists), 1) if dists else None,
                "lig_max": round(max(dists), 1) if dists else None,
                "eigen_mittel": round(float(Eg.mean()), 2),
                "eigen_max": round(float(Eg.max()), 2),
                "koerper": koerper_hier,
                # Liegt alles in einem Starrkoerper, ist die Eigenform fix.
                "starr": bool(Eg.max() < STARR_TOL),
            })
        out.sort(key=lambda p: -p["flaeche"])
        return out

    # Zwei Fassungen, bewusst beide: "roh" ist, was der Report meldet
    # (max_dist=12,0 fest verdrahtet), "geprueft" ist dasselbe nach Regel 8.
    # Wo sie auseinandergehen, ist der gemeldete Patch zusammengekettet --
    # das soll die Seite zeigen und nicht stillschweigend ausbuegeln.
    if kern_exp:
        roh = beschreibe(patches(kern_exp, holo, max_dist=12.0))
        gruppen_p, md = patches_geprueft(kern_exp, holo)
        patch_liste = beschreibe(gruppen_p)
        stufen = stufenleiter(kern_exp, holo, sasa, cfg.get("patch_min", 3))
    else:
        roh, patch_liste, md, stufen = [], [], None, []

    # Exponierte Kernreste, die in *keinem* Patch landen, weil ihre Gruppe
    # unter patch_min bleibt. Der Report nennt sie als "Einzelreste
    # (verworfen)"; auf der Seite duerfen sie nicht einfach verschwinden --
    # sonst fehlt zum Beispiel XylFs Rest 42, der im Kern steht und mit
    # 25 A^2 exponiert ist.
    im_patch = {n for p in patch_liste for n in p["reste"]}
    uebrig = [n for n in kern_exp if n not in im_patch]

    # --- Loeslichkeits-Screen --------------------------------------------
    # Sequenz der holo-Kette, dieselbe Rechnung wie im Report. Kein
    # Gesamturteil, siehe sequenz.py.
    try:
        seq, herkunft = hole_sequenz(datei(holo_label), strukturen[holo_label]["kette"])
    except (ValueError, KeyError, OSError):
        seq, herkunft = "", ""
    if len(seq) >= 30:
        lo = screen(seq, herkunft)
        lo["hinweise"] = hinweise(lo, cfg.get("arbeits_ph", 7.4))
        lo["fasta"] = fasta(f"{os.path.basename(pfad)[7:-5]}_{holo_label.replace(' ', '')}", seq)
        lo["geloest"] = len(reste)
    else:
        lo = None

    return {
        "id": os.path.basename(pfad)[len("config_"):-len(".json")],
        "name": cfg.get("name", pfad),
        "schublade": schublade(cfg),
        "modus": cfg["mode"],
        "config": os.path.basename(pfad),
        "report": cfg.get("ausgabe"),
        "steckbrief": cfg.get("steckbrief", {}),
        "notiz": cfg.get("notiz"),
        "ligandcode": cfg.get("ligand"),
        "ligand_kopien": kopien,
        "ligand_begleiter": [{"code": c, "n": n} for c, n in begleiter],
        "ligand_svg": f"liganden/{code}.svg" if code else None,
        # HETATM der holo-Datei pro Kette. Steht auf der Seite, weil
        # heteroatome() in der Pipeline ueber die ganze Datei zaehlt und genau
        # das bei DctB die leere Kette verdeckt hat (Regel 3).
        "het_je_kette": [
            {"kette": kette,
             "reste": sorted(({"code": c, "n": n} for c, n in comps.items()),
                             key=lambda x: -x["n"])}
            for kette, comps in sorted(het.items())
        ],
        "paar": {
            "apo": ref_label,
            "apo_zustand": strukturen[ref_label]["zustand"],
            "holo": holo_label,
            "holo_zustand": strukturen[holo_label]["zustand"],
        },
        "strukturen": [
            {"label": l, "zustand": s["zustand"], "datei": s["datei"], "kette": s["kette"]}
            for l, s in strukturen.items()
        ],
        "ddm_mittel": round(float(E.mean()), 3),
        "ddm_max": round(float(E.max()), 2),
        "reste": reste,
        # apo auf seinen Schwerpunkt zentriert; holo in Rohlage, weil die
        # Seite je nach gewaehlter Auflage selbst dreht.
        "apo": np.round(A - mitte, 2).tolist(),
        "holo_roh": np.round(B, 2).tolist(),
        "auflagen": auflagen,
        # ddm: Aenderung der Abstaende zu allen anderen Resten. NICHT die
        # Eigenbewegung des Restes -- ein stillstehender Rest bekommt einen
        # hohen Wert, sobald sich der andere Lappen gegen ihn dreht.
        "ddm": np.round(E.mean(1), 2).tolist(),
        "sasa": [round(sasa.get(n, 0.0), 1) for n in reste],
        "koerper": koerper_von,
        "koerper_info": [
            {
                "n": len(g),
                "von": reste[min(g)],
                "bis": reste[max(g)],
                "intern": round(float(E[np.ix_(g, g)].mean()), 2),
                "intern_max": round(float(E[np.ix_(g, g)].max()), 2),
            }
            for g in gruppen
        ],
        "kern": kern,
        "kern_exponiert": kern_exp,
        "ohne_patch": uebrig,
        "ohne_patch_flaeche": round(sum(sasa.get(n, 0.0) for n in uebrig), 1),
        "paare": paar_liste,
        "patches": patch_liste,
        "patches_roh": roh,
        "stufen": stufen,
        "patch_max_dist": md,
        "verkettet": bool(roh and roh[0]["durchmesser"] > MAX_DURCHMESSER),
        # Ligand ebenfalls in Rohlage -- wird mit derselben Auflage gedreht.
        "ligand_roh": [[round(v, 2) for v in p] for p in lig],
        "loeslichkeit": lo,
    }


def _ist_entwurf(pfad):
    """Ungepruefte Entwuerfe gehoeren nicht auf eine oeffentliche Seite.

    config_bauen.py erzeugt Vorschlaege mit TODO-Steckbrief und dem Hinweis
    "AUTOMATISCH ERZEUGT, ungeprueft". Ohne diese Sperre nimmt build_site.py
    sie mit, weil es jede config_*.json greift -- und dann steht ein
    ungepruefter Entwurf samt TODO neben den belegten Kandidaten. Das ist
    genau die Verwechslung, vor der Regel 9 schuetzen soll.

    Zwei Erkennungswege, damit es nicht an einer Namenskonvention haengt:
    der Dateiname und ein ausdrueckliches Feld in der Config.
    """
    if "_vorschlag" in os.path.basename(pfad):
        return True
    try:
        with open(pfad, encoding="utf-8") as f:
            cfg = json.load(f)
    except (OSError, ValueError):
        return False
    if cfg.get("entwurf"):
        return True
    sb = cfg.get("steckbrief") or {}
    return any("TODO" in str(v) for v in sb.values())


SIEB_QUELLEN = [
    (os.path.join("kandidaten", "geprueft.md"),
     "Nach Regel 8 und 10 nachgerechnet"),
    (os.path.join("kandidaten", "morgen.md"),
     "Der ganze Stapel, nach Signal"),
]


def _md_inline(s):
    s = s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    while "**" in s:
        s = s.replace("**", "<b>", 1)
        if "**" in s:
            s = s.replace("**", "</b>", 1)
        else:
            s += "</b>"
    teile = s.split("`")
    return "".join(x if i % 2 == 0 else f"<code>{x}</code>"
                   for i, x in enumerate(teile))


def _md_zu_html(text):
    """Nur so viel Markdown, wie in morgen.md und geprueft.md vorkommt:
    Ueberschriften, Absaetze, Tabellen. Kein allgemeiner Parser."""
    aus, absatz, tabelle = [], [], []

    def absatz_zu():
        if absatz:
            aus.append("<p>%s</p>" % _md_inline(" ".join(absatz)))
            absatz.clear()

    def tabelle_zu():
        if not tabelle:
            return
        zellen = [[z.strip() for z in r.strip().strip("|").split("|")]
                  for r in tabelle]
        kopf = zellen[0]
        koerper = [z for z in zellen[1:]
                   if not all(set(c) <= set("-: ") for c in z)]
        aus.append("<div class='tabwrap'><table><thead><tr>%s</tr></thead>"
                   "<tbody>%s</tbody></table></div>" % (
                       "".join("<th>%s</th>" % _md_inline(c) for c in kopf),
                       "".join("<tr>%s</tr>" % "".join(
                           "<td>%s</td>" % _md_inline(c) for c in z)
                           for z in koerper)))
        tabelle.clear()

    for zeile in text.splitlines():
        s = zeile.rstrip()
        if s.startswith("|"):
            absatz_zu()
            tabelle.append(s)
            continue
        if not s.strip():
            # Leerzeile schliesst die Tabelle NICHT: morgen.py setzt eine
            # zwischen Kopf und Rumpf, und ohne diese Zeile wurde daraus
            # eine kopflose Tabelle plus eine, deren erste Datenzeile der
            # Kopf war (15.12.2026).
            absatz_zu()
            continue
        tabelle_zu()
        if s.startswith("#"):
            absatz_zu()
            stufe = min(len(s) - len(s.lstrip("#")), 3)
            aus.append("<h%d>%s</h%d>" % (stufe + 1,
                                          _md_inline(s.lstrip("# ")),
                                          stufe + 1))
        else:
            absatz.append(s.strip())
    absatz_zu()
    tabelle_zu()
    return "\n".join(aus)


def sieb_seite(ziel=os.path.join("site", "sieb.html")):
    """kandidaten/*.md als Seite -- damit die Tabellen auch ohne Rechner
    lesbar sind, auf dem Handy etwa. Fehlen die Dateien (frischer Clone
    ohne Stapellauf), passiert nichts."""
    teile = []
    for pfad, untertitel in SIEB_QUELLEN:
        if not os.path.exists(pfad):
            continue
        with open(pfad, encoding="utf-8") as f:
            teile.append((untertitel, _md_zu_html(f.read()), pfad))
    if not teile:
        return None
    stand = time.strftime("%d.%m.%Y", time.localtime(
        max(os.path.getmtime(p) for _, _, p in teile)))
    rumpf = "\n".join(
        f"<section><p class='quelle'>{u} &middot; <code>{q}</code></p>{h}"
        "</section>" for u, h, q in teile)
    html = SIEB_VORLAGE % {"stand": stand, "rumpf": rumpf}
    with open(ziel, "w", encoding="utf-8") as f:
        f.write(html)
    print(f"Siebtabellen -> {ziel}  ({os.path.getsize(ziel) / 1024:.0f} KB)")
    return ziel


SIEB_VORLAGE = """<!DOCTYPE html>
<html lang="de"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Sieblauf \u2014 Rezeptorkandidaten R1</title>
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=IBM+Plex+Sans:wght@400;500;600&family=IBM+Plex+Mono:wght@400;500&display=swap">
<style>
  :root { color-scheme: light;
    --bg:#f7f8fa; --flaeche:#fff; --flaeche-2:#eef1f5; --linie:#dde2e9;
    --linie-2:#c6cdd8; --text:#171a1f; --text-2:#5b6472; --text-3:#8a94a3;
    --akzent:#257de0; --patch:#f47230;
    --serif:"IBM Plex Sans",system-ui,-apple-system,"Segoe UI",sans-serif;
    --mono:"IBM Plex Mono",ui-monospace,Consolas,monospace; }
  * { box-sizing: border-box; }
  body { margin:0; background:var(--bg); color:var(--text);
         font-family:var(--serif); font-size:15px; line-height:1.55;
         -webkit-text-size-adjust:100%%; }
  .wrap { max-width:1100px; margin:0 auto; padding:18px 14px 60px; }
  .kopf { display:flex; flex-wrap:wrap; gap:4px 16px; align-items:baseline; }
  h1 { font-size:21px; margin:0; font-weight:600; letter-spacing:-0.01em; }
  h2 { font-size:17px; margin:30px 0 8px; font-weight:600; }
  h3 { font-size:15px; margin:22px 0 6px; font-weight:600; color:var(--text-2); }
  p { margin:8px 0; }
  a { color:var(--akzent); }
  code { font-family:var(--mono); font-size:0.88em; background:var(--flaeche-2);
         padding:1px 4px; border-radius:4px; }
  .chip { font-family:var(--mono); font-size:11px; padding:2px 7px;
          border-radius:99px; border:1px solid var(--linie-2);
          color:var(--text-2); white-space:nowrap; text-decoration:none; }
  .lead { color:var(--text-2); max-width:70ch; }
  .quelle { color:var(--text-3); font-size:12px; margin:0 0 4px; }
  section { margin-top:26px; }
  .tabwrap { overflow-x:auto; -webkit-overflow-scrolling:touch;
             border:1px solid var(--linie); border-radius:6px;
             background:var(--flaeche); }
  table { border-collapse:collapse; width:100%%; font-size:13px; }
  th, td { text-align:left; padding:6px 9px; border-bottom:1px solid var(--linie);
           white-space:nowrap; }
  th { background:var(--flaeche-2); font-weight:600; font-size:12px;
       position:sticky; top:0; }
  tr:last-child td { border-bottom:none; }
  td:nth-child(n+3) { font-family:var(--mono); }
  @media (max-width:560px) { body { font-size:14px; } table { font-size:12px; }
    th, td { padding:5px 7px; } }
</style></head><body><div class="wrap">
<div class="kopf"><h1>Sieblauf</h1>
  <span class="chip">Stand %(stand)s</span>
  <a class="chip" href="index.html">&larr; Kandidaten</a></div>
<p class="lead">Vorsortierung aus dem Stapellauf, <b>keine Befunde</b>: die
Configs dazu sind automatisch erzeugt, niemand hat die Dateien inventarisiert
und niemand hat den Steckbrief belegt (Regel&nbsp;2 und 9). Ein gro&szlig;es
Signal ist ein Hinweis, der von Hand nachzurechnen ist; ein kleines kann ein
Zuordnungsfehler sein. Das Band echter Scharniersignale liegt bei
1,4&ndash;2,2&nbsp;&Aring;, alles unter ~0,5&nbsp;&Aring; ist Rauschen. Die
gepr&uuml;ften Kandidaten stehen unter
<a href="index.html">Kandidaten</a>.</p>
%(rumpf)s
</div></body></html>
"""


def main(argv):
    configs = [a for a in argv if a.endswith(".json")] or sorted(
        glob.glob("config_*.json")
    )
    if not configs:
        sys.exit("keine config_*.json gefunden")

    # Ausdruecklich genannte Configs werden gebaut, auch Entwuerfe -- wer
    # sie auf der Kommandozeile nennt, will sie sehen. Nur beim Sammeln
    # ueber glob bleiben sie draussen.
    if not [a for a in argv if a.endswith(".json")]:
        entwuerfe = [c for c in configs if _ist_entwurf(c)]
        for c in entwuerfe:
            print(f"  {c}  <- Entwurf, uebersprungen (nicht auf die Seite)")
        configs = [c for c in configs if c not in entwuerfe]

    kandidaten = []
    for pfad in configs:
        print(f"  {pfad}")
        k = ein_kandidat(pfad)
        if k:
            kandidaten.append(k)

    if not kandidaten:
        sys.exit("nichts gebaut -- fehlen die Strukturen? python fetch_structures.py")

    bilder = hole_ligandbilder([k["ligandcode"] for k in kandidaten])
    for k in kandidaten:
        if k["ligandcode"] not in bilder:
            k["ligand_svg"] = None

    # hits zuerst, darin das staerkste Signal oben.
    rang = {"hits": 0, "unsortiert": 1, "miss": 2}
    kandidaten.sort(key=lambda k: (rang.get(k["schublade"], 1), -k["ddm_mittel"]))

    os.makedirs("site", exist_ok=True)
    ziel = os.path.join("site", "daten.json")
    with open(ziel, "w", encoding="utf-8") as f:
        json.dump(
            {"kandidaten": kandidaten, "starr_tol": STARR_TOL,
             "max_durchmesser": MAX_DURCHMESSER},
            f, ensure_ascii=False, separators=(",", ":"),
        )
    # FASTA aller Kandidaten -- die Datei gibt man Protein-Sol fuer die
    # validierte Zahl, die dieses Repo bewusst nicht selbst berechnet.
    fa = os.path.join("site", "sequenzen.fasta")
    with open(fa, "w", encoding="utf-8") as f:
        for k in kandidaten:
            if k["loeslichkeit"]:
                f.write(k["loeslichkeit"]["fasta"] + "\n")
    print(f"\nFASTA -> {fa}")

    sieb_seite()

    kb = os.path.getsize(ziel) / 1024
    print(f"{len(kandidaten)} Kandidaten -> {ziel}  ({kb:.0f} KB)")
    for k in kandidaten:
        p = k["patches"][0]["flaeche"] if k["patches"] else 0
        r = k["patches_roh"][0] if k["patches_roh"] else None
        warn = f"  <- gemeldet {r['flaeche']:.0f} A^2 bei {r['durchmesser']:.0f} A" if k["verkettet"] else ""
        print(
            f"  {k['schublade']:11s} {k['id']:16s} DDM {k['ddm_mittel']:5.2f} A  "
            f"Patch {p:6.0f} A^2  Starrkoerper {len(k['koerper_info'])}{warn}"
        )


if __name__ == "__main__":
    main(sys.argv[1:])
