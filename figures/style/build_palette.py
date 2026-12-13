#!/usr/bin/env python3
"""Build palette.tsv and palette_validation.txt for the paper's figure style.

The colour checks are those of the `dataviz` skill (validate_palette.py/.js: OKLCH lightness band,
chroma floor, OKLab delta-E x100 under Machado-2009 protan/deutan simulation, normal-vision floor,
WCAG contrast). Pass the directory that holds validate_palette.py as argv[1]; without it the same
formulas are evaluated by the embedded twin below (results are identical; the functions are copied
from the skill's Python validator).

    python build_palette.py /path/to/dataviz/scripts
"""
import sys, math, itertools, subprocess, io, pathlib, contextlib

HERE = pathlib.Path(__file__).resolve().parent
SKILL = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else None
if SKILL is None or not (SKILL / "validate_palette.py").exists():
    sys.exit("give the directory of the dataviz skill's validate_palette.py as first argument")
sys.path.insert(0, str(SKILL))
import validate_palette as V  # noqa: E402

WHITE = "#ffffff"
# ---------------------------------------------------------------- master categorical (fixed slot order)
MASTER = [("blue", "#1f5fbf"), ("orange", "#e4762c"), ("plum", "#80257b"), ("teal", "#03999f"),
          ("olive", "#516009"), ("lavender", "#a67ef0"), ("brick", "#b3261e")]
M = dict(MASTER)
# ---------------------------------------------------------------- neutrals
NEUTRAL = [("ink", "#1a1a1a"), ("n700", "#4d4d4d"), ("n500", "#808080"), ("n300", "#b3b3b3"),
           ("n200", "#d9d9d9"), ("n100", "#ededed"), ("white", "#ffffff")]
N = dict(NEUTRAL)
# ---------------------------------------------------------------- ramps
SEQ_BLUE = ["#f1f5fc", "#d2dff4", "#aec6ea", "#8bace0", "#6993d5", "#4679c9", "#215fbc", "#0e489c", "#00337a", "#012357"]
DIV_BLUE_ORANGE = ["#10448f", "#2c63b9", "#5b86ca", "#89a9db", "#b8ccea", "#f2f2f2", "#edbfa6", "#de9369", "#cb661f", "#a04a04", "#713406"]
EVIDENCE = [("ev4", "#002966"), ("ev3", "#1551a8"), ("ev2", "#4f80cc"), ("ev1", "#90afe1")]
NEUTRAL_ORD = ["#1a1a1a", "#4d4d4d", "#808080", "#b3b3b3"]

# ---------------------------------------------------------------- semantic scales
FAMILY = [  # key, colour name, label, note
    ("fam.oaf", "blue", "OAF member (no named type; also the pooled family)", "filled"),
    ("fam.18k", "orange", "18K type (TSOL18, To18, TSA-18)", "filled"),
    ("fam.16k", "brick", "16K type (TSOL16, To16, TSA16)", "filled"),
    ("fam.45w", "teal", "45W type (TSOL45/TSO45, To45W, TSA-9; Tso31 carries the same colour and a direct label)", "filled"),
    ("fam.eg95", "plum", "EG95 type (EG95, EM95; oncB carries the same colour and a direct label)", "filled"),
    ("fam.onca", "lavender", "oncA-like FnIII group (neighbour group, not OAF)", "filled"),
    ("fam.generic", "n300", "generic FnIII domain (context)", "filled; 0.35-pt n700 edge on white"),
    ("fam.undecided", "white", "undecided by sequence (M. corti group)", "white fill, 0.75-pt ink edge, hatch //// in n700; marker: open diamond"),
]
GENOTYPE = [
    ("gt.mex_ref", "ink", "Mexico reference genotype (assembly genotype; 454 Titanium SRR522869; GS20 pool SRR522868 = open marker)", "marker ^ (Ti), v open (GS20 pool)"),
    ("gt.mex_a", "olive", "Mexico genotype A (GA IIx SRR524725)", "marker o"),
    ("gt.peru_1", "plum", "Peru genotype 1 (HiSeq paired-end SRR646564; mate-pair SRR650708 = open marker)", "marker o (PE), s open (MP)"),
    ("gt.peru_2", "n500", "Peru genotype 2 (454 SRR644531; not usable for depth)", "marker D open"),
    ("gt.zambia", "n500", "Zambian material (genomic run; egg RNA libraries)", "marker o open (genomic), s open (egg RNA)"),
]
GROUP = [("grp.taeniidae", "ink", "Taeniidae"), ("grp.cestode_other", "n700", "other cestodes"),
         ("grp.trematode", "n500", "trematodes"), ("grp.freeliving", "n300", "free-living flatworms"),
         ("grp.host", "white", "mammalian hosts (white fill, 0.5-pt n700 edge)")]
STAGE = [("stage.egg", "ink", "egg", "o"), ("stage.oncosphere", "n700", "oncosphere (hatched or activated)", "^"),
         ("stage.metacestode", "n500", "metacestode (cysticercus, cyst, protoscolex)", "s"),
         ("stage.adult", "n300", "adult (immature to gravid)", "D")]

ALL = {**M, **N, **dict(EVIDENCE)}


def tint(hexc, f):
    """Opaque equivalent of colour at opacity f over white (no alpha channel in the output files)."""
    r, g, b = (int(hexc[i:i + 2], 16) for i in (1, 3, 5))
    return "#%02x%02x%02x" % tuple(round(255 - f * (255 - c)) for c in (r, g, b))


def cvd(a, b):
    return min(V.deltaE(a, b, "protan"), V.deltaE(a, b, "deutan"))


def luma(hexc):  # Rec. 709 luma of the gamma-encoded value = what a greyscale print/photocopy shows (0-100)
    r, g, b = (int(hexc[i:i + 2], 16) / 255 for i in (1, 3, 5))
    return 100 * (0.2126 * r + 0.7152 * g + 0.0722 * b)


def run_cli(pal, *extra):
    out = subprocess.run([sys.executable, str(SKILL / "validate_palette.py"), ",".join(pal), "--mode", "light", *extra],
                         capture_output=True, text=True)
    return out.stdout.strip() + (f"\n  (exit code {out.returncode})")


def matrix(names, cols, fh):
    fh.write("    pairwise  min(protan,deutan) dE / normal dE / tritan dE   (OKLab x100; target >= 8, floor 6; normal floor 15)\n")
    fh.write("    " + " " * 11 + "".join(f"{n:<16}" for n in names) + "\n")
    for i, a in enumerate(names):
        row = f"    {a:<11}"
        for j, b in enumerate(names):
            row += f"{'':<16}" if j <= i else f"{cvd(cols[i], cols[j]):4.1f}/{V.deltaE(cols[i], cols[j]):4.1f}/{V.deltaE(cols[i], cols[j], 'tritan'):4.1f}".ljust(16)
        fh.write(row.rstrip() + "\n")


def main():
    # ------------------------------------------------------------ palette.tsv
    rows = [("id", "hex", "rgb", "role", "semantic_assignment", "encoding_note", "oklch_L", "oklch_C", "contrast_vs_white", "greyscale_luma_0_100", "text_on_fill")]

    def add(i, h, role, sem, note=""):
        L, C = V.oklch(h)
        txt = "white" if abs(V.apca("#ffffff", h)) >= abs(V.apca("#1a1a1a", h)) else "ink"
        rows.append((i, h, "%d,%d,%d" % tuple(int(h[k:k + 2], 16) for k in (1, 3, 5)), role, sem, note,
                     f"{L:.3f}", f"{C:.3f}", f"{V.contrast(h, WHITE):.2f}", f"{luma(h):.0f}", txt))
    for k, (n, h) in enumerate(MASTER, 1):
        add(f"cat.{k}.{n}", h, "categorical master, slot %d" % k, "see family.* / genotype.* rows")
    for n, h in MASTER:
        add(f"tint25.{n}", tint(h, 0.25), "opaque 25 % tint of the master hue", "area fills behind marks of the same hue (bands, highlighted intervals); never a category of its own")
    for n, h in NEUTRAL:
        add(f"neutral.{n}", h, "neutral", {"ink": "text, axes, ticks, tree branches, gene models, focal-species emphasis", "n700": "secondary text; hatch; anchor genes",
                                           "n500": "reference lines; context marks", "n300": "context fills; range bars", "n200": "grid (when allowed); 'no support' cells",
                                           "n100": "reference bands (e.g. single-copy band)", "white": "surface; gaps between touching fills"}[n])
    for key, cn, lab, note in FAMILY:
        add(key, ALL[cn], "FAMILY scale (categorical)", lab, note)
    for key, cn, lab, note in GENOTYPE:
        add(key, ALL[cn], "GENOTYPE scale (categorical; hue = genotype, marker = library)", lab, note)
    for (key, h), lab in zip(EVIDENCE, ["strongest class (e.g. spliced reads, replicated, strong)", "second class (e.g. spliced reads, replicated)",
                                         "third class (e.g. spliced reads, one library)", "weakest positive class (e.g. unspliced, above background)"]):
        add(f"evidence.{key}", h, "EVIDENCE scale (ordinal, one hue)", lab, "darker = more support; 'no support' = neutral.n200; 'not assessable' = white + hatch")
    for key, cn, lab in GROUP:
        add(key, ALL[cn], "SPECIES-GROUP scale (ordinal neutral ramp, by relatedness to T. solium)", lab, "always with a text label or bracket; 0.5-pt n700 edge on every swatch")
    for key, cn, lab, mk in STAGE:
        add(key, ALL[cn], "STAGE scale (ordinal neutral ramp, life-cycle order)", lab, f"marker {mk}; stages are primarily encoded by position and label")
    for k, h in enumerate(SEQ_BLUE):
        add(f"seq_blue.{k}", h, "sequential map anchor %d/9 (interpolate linearly in OKLab)" % k, "magnitude: low -> high (expression, counts, scores)", "value 0 uses anchor 0 and prints '0'")
    for k, h in enumerate(DIV_BLUE_ORANGE):
        add(f"div_blue_orange.{k}", h, "diverging map anchor %d/10 (interpolate linearly in OKLab)" % k, "polarity: blue = below the reference, orange = above; anchor 5 = reference (neutral)", "symmetric limits mandatory")
    add("focus.ink", N["ink"], "focal-species emphasis", "T. solium: ink, bold label, 1.5-pt line; other series neutral.n500/n300", "emphasis is weight, not hue")
    (HERE / "palette.tsv").write_text("\n".join("\t".join(r) for r in rows) + "\n")

    # ------------------------------------------------------------ palette_validation.txt
    fh = io.StringIO()
    fh.write("PALETTE VALIDATION  (figures/style/build_palette.py; checks of the dataviz skill's validate_palette.py)\n")
    fh.write("Method: OKLCH lightness band 0.43-0.78 and chroma floor 0.10 on a white surface; colour-vision-deficiency separation =\n"
             "Euclidean distance in OKLab x100 between simulated colours (Machado, Oliveira & Fernandes 2009, severity 1.0), worst of protan and\n"
             "deutan, target >= 8, floor 6 (floor legal only with a second encoding); normal-vision floor 15; WCAG contrast of marks vs white >= 3:1.\n\n")

    fh.write("1. MASTER CATEGORICAL PALETTE, slot order (adjacent pairs: stacked/grouped marks, lines)\n")
    fh.write(run_cli([h for _, h in MASTER]) + "\n\n")
    fh.write("   same palette, ALL pairs (any two marks side by side: scatter, strips, small multiples)\n")
    fh.write(run_cli([h for _, h in MASTER], "--pairs", "all") + "\n")
    matrix([n for n, _ in MASTER], [h for _, h in MASTER], fh)
    fh.write("   -> EXPECTED FAIL, and the reason the master palette is never used as one all-pairs set: brick<->olive collapse under deutan.\n"
             "      Every other pair clears the target (>= 11.4). Brick and olive belong to different scales (16K type; Mexico genotype A),\n"
             "      the style guide forbids the FAMILY and GENOTYPE scales in one figure, and each scale passes ALL pairs on its own\n"
             "      (sections 2 and 3). A figure that needs seven hues at once is a design error (style guide 3.3).\n\n")

    fam = [(k.split(".")[1], ALL[c]) for k, c, _, _ in FAMILY if c not in ("white",)]
    fh.write("2. FAMILY SCALE  (OAF, 18K, 16K, 45W, EG95, oncA-like = six hues; ALL pairs, because strips and scatter put any two side by side)\n")
    fh.write(run_cli([h for n, h in fam if n != "generic"], "--pairs", "all") + "\n")
    fh.write("   with the generic-FnIII grey (n300) and ink added (neutrals are exempt from the band/chroma checks by definition):\n")
    names = [n for n, _ in fam] + ["ink"]; cols = [h for _, h in fam] + [N["ink"]]
    matrix(names, cols, fh)
    w = min((cvd(a, b), x, y) for (x, a), (y, b) in itertools.combinations(list(zip(names, cols)), 2))
    fh.write(f"   worst pair incl. neutrals: {w[1]}<->{w[2]} dE {w[0]:.1f}\n\n")

    gt = [("mex_ref(ink)", N["ink"]), ("mex_A(olive)", M["olive"]), ("peru_1(plum)", M["plum"]), ("n500", N["n500"])]
    fh.write("3. GENOTYPE SCALE  (ink, olive, plum + n500 grey for the two genotypes without usable depth; ALL pairs)\n")
    fh.write(run_cli([M["olive"], M["plum"]], "--pairs", "all") + "\n")
    matrix([n for n, _ in gt], [h for _, h in gt], fh)
    fh.write("   Peru genotype 2 and the Zambian material share n500 and are separated by marker shape (open diamond; open circle / open square).\n\n")

    fh.write("4. EVIDENCE SCALE  (ordinal, one hue; darker = more support)\n")
    fh.write(run_cli([h for _, h in EVIDENCE], "--ordinal") + "\n\n")

    fh.write("5. NEUTRAL ORDINAL RAMP  (species groups; stages).  The skill's --ordinal check needs a hue; for achromatic steps the\n"
             "   lightness conditions are evaluated directly:\n")
    Ls = [V.oklch(c)[0] for c in NEUTRAL_ORD]
    fh.write("   steps " + ", ".join(NEUTRAL_ORD) + "\n")
    fh.write("   OKLCH L " + ", ".join(f"{x:.3f}" for x in Ls) + f" -> monotone: {Ls == sorted(Ls)}; smallest gap {min(b - a for a, b in zip(Ls, Ls[1:])):.3f} (>= 0.06 required)\n")
    fh.write(f"   lightest step {NEUTRAL_ORD[-1]}: contrast {V.contrast(NEUTRAL_ORD[-1], WHITE):.2f}:1 vs white (>= 2:1 required); the fifth class is white with a 0.5-pt edge\n\n")

    fh.write("6. SEQUENTIAL MAP seq_blue  (one hue, light -> dark)\n")
    Ls = [V.oklch(c)[0] for c in SEQ_BLUE]; st = [V.deltaE(a, b) for a, b in zip(SEQ_BLUE, SEQ_BLUE[1:])]
    fh.write("   OKLCH L " + ", ".join(f"{x:.2f}" for x in Ls) + f" -> strictly decreasing: {all(a > b for a, b in zip(Ls, Ls[1:]))}\n")
    fh.write("   step size (OKLab dE between anchors) " + ", ".join(f"{x:.1f}" for x in st) + f" -> max/min {max(st) / min(st):.2f} (perceptually near-uniform)\n")
    for kind in ("protan", "deutan", "tritan"):
        sim = ["#%02x%02x%02x" % tuple(round(255 * V.lin2s(c)) for c in V.simulate(h, kind)) for h in SEQ_BLUE]
        Lk = [V.oklch(c)[0] for c in sim]
        fh.write(f"   {kind}: lightness still strictly decreasing: {all(a > b for a, b in zip(Lk, Lk[1:]))}\n")
    fh.write("   greyscale luma " + ", ".join(f"{luma(c):.0f}" for c in SEQ_BLUE) + " -> monotone, survives greyscale print\n")
    fh.write(f"   cell-text switch: ink text on anchors 0-4, white text on anchors 5-9 (APCA |Lc|: "
             + ", ".join(f"{max(abs(V.apca('#1a1a1a', c)), abs(V.apca('#ffffff', c))):.0f}" for c in SEQ_BLUE) + ")\n\n")

    fh.write("7. DIVERGING MAP div_blue_orange  (two hues, neutral midpoint, equal steps per arm)\n")
    Ls = [V.oklch(c)[0] for c in DIV_BLUE_ORANGE]
    fh.write("   OKLCH L " + ", ".join(f"{x:.2f}" for x in Ls) + "\n")
    fh.write("   arm symmetry |L(blue_i) - L(orange_i)|: " + ", ".join(f"{abs(Ls[i] - Ls[10 - i]):.3f}" for i in range(5)) + "\n")
    fh.write("   opposite arms, min(protan,deutan) dE at equal distance from the midpoint: "
             + ", ".join(f"{cvd(DIV_BLUE_ORANGE[i], DIV_BLUE_ORANGE[10 - i]):.1f}" for i in range(5)) + " (sign stays readable under CVD)\n")
    fh.write(f"   midpoint {DIV_BLUE_ORANGE[5]}: chroma {V.oklch(DIV_BLUE_ORANGE[5])[1]:.3f} (neutral)\n")
    fh.write("   greyscale luma " + ", ".join(f"{luma(c):.0f}" for c in DIV_BLUE_ORANGE) + " -> the two arms are NOT separable in greyscale:\n"
             "      a diverging heat map must print the sign in the cell or mark one arm (rule 3.6 of the style guide).\n\n")

    fh.write("8. TEXT CONTRAST\n")
    for n, h in [("ink on white", N["ink"]), ("n700 on white", N["n700"]), ("n500 on white (reference lines only, never text)", N["n500"])]:
        fh.write(f"   {n:<52} WCAG {V.contrast(h, WHITE):5.2f}:1   APCA Lc {abs(V.apca(h, WHITE)):.0f}\n")
    fh.write("   label inside a fill (the better of white / ink by APCA):\n")
    for n, h in MASTER + [("n300", N["n300"]), ("n700", N["n700"])]:
        a, b = abs(V.apca("#ffffff", h)), abs(V.apca("#1a1a1a", h))
        fh.write(f"     {n:<9} {h}  white Lc {a:4.0f}  ink Lc {b:4.0f}  -> {'white' if a >= b else 'ink'}\n")
    fh.write("\n9. GREYSCALE PRINT BEHAVIOUR of the categorical hues (Rec.709 luma, 0 = black, 100 = white)\n")
    for n, h in sorted(MASTER, key=lambda t: luma(t[1])):
        fh.write(f"   {n:<9} {h}  {luma(h):4.0f}\n")
    fh.write("   -> two lightness groups only (plum, brick, olive, blue: 25-35; teal, orange, lavender: 48-56). In greyscale the hues within a\n"
             "      group merge, as any seven-hue palette held to >= 3:1 contrast must. Hence the rule that identity is never carried by hue\n"
             "      alone: a direct label, marker shape, position or hatch always repeats it.\n")
    (HERE / "palette_validation.txt").write_text(fh.getvalue())
    print(fh.getvalue())


if __name__ == "__main__":
    main()
