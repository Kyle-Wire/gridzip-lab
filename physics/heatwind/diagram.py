"""Protocol 21 diagram: where air moves in HeatSim 0.7.0 today, and where WindSim would plug in."""
import sys
from pathlib import Path
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
fig, a = plt.subplots(figsize=(13, 7.2)); a.set_xlim(0, 13); a.set_ylim(0, 7.2); a.axis("off")
GREEN, AMBER, GREY, BLUE = "#d8efd9", "#fbe7c2", "#eeeeee", "#d6e6f7"


def box(x, y, w, h, title, body, fc):
    a.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.04,rounding_size=0.12", fc=fc, ec="#555", lw=1))
    a.text(x + 0.15, y + h - 0.2, title, fontsize=10.5, weight="bold", va="top")
    a.text(x + 0.15, y + h - 0.58, body, fontsize=8.8, va="top", linespacing=1.35)


def arrow(x0, y0, x1, y1, txt="", dashed=False, col="#333"):
    a.annotate("", (x1, y1), (x0, y0), arrowprops=dict(arrowstyle="-|>", lw=1.6, color=col, ls="--" if dashed else "-"))
    if txt: a.text((x0 + x1) / 2 + 0.08, (y0 + y1) / 2, txt, fontsize=8.3, color=col)


box(0.3, 5.5, 3.2, 1.4, "Weather input", "ERA5 10 m wind: ONE speed and\ndirection per hour for the whole city", GREY)
box(4.3, 5.2, 4.2, 1.8, "1  City-scale transport   ✓ moving air", "Air above the streets (the 'slab') picks up\nheat and moisture and is carried downwind\ncell to cell, 300 m cells. Downwind blocks\nfeel upwind heat (the plume Kyle found).", GREEN)
box(4.3, 2.9, 4.2, 1.9, "2  Street ventilation   ✓ but generic", "Wind slowed with height and into the street\n(log law, Kusaka H/W rule) sets how fast\nroads, walls, roofs and trees hand heat to\nthe street air, and street air to the slab.\nKnows street depth, not layout or direction.", AMBER)
box(4.3, 0.4, 4.2, 2.1, "3  Wind people feel (PET)   ✗ one value", "300 m map: one wind per cell (H/W rule).\n2 m street layer: max(0.4 × U10, 0.5 m/s),\nthe SAME for every sidewalk in the scene.\nAll street-to-street PET contrast comes\nfrom sun and shade only.", AMBER)
box(9.3, 3.6, 3.4, 3.3, "WindSim street wind", "LBM street maps per direction\n(2 m). Channelling, wakes,\ncalm courtyards. Not used\nby heat today. Screening:\nstreets ~1.3× fast on AIJ C.", BLUE)
box(9.3, 0.4, 3.4, 2.7, "Not modelled", "Heat → wind: hot streets making\ntheir own breeze (buoyancy,\nstreet-canyon vortices driven by\nsun on one wall). A full two-way\ncouple would need this.", GREY)
arrow(3.5, 6.2, 4.3, 6.1)
arrow(3.5, 5.8, 4.3, 3.9)
arrow(3.5, 5.6, 4.3, 1.6)
arrow(9.3, 3.75, 8.5, 1.6, dashed=True, col="#1f5fa8")
arrow(9.3, 3.95, 8.5, 3.8, dashed=True, col="#1f5fa8")
a.text(9.45, 4.25, "Would feed: box 2 (roof-level exchange)\nand box 3 (wind map × U10)", fontsize=8.5, color="#1f5fa8", va="top")
a.text(0.3, 0.05, "HeatSim 0.7.0 (canopy.py, comfort.py, street.py) read 1 Dec 2026. Dashed blue = what a coupling would add.", fontsize=8, color="#555")
a.set_title("Where air moves in the heat model today", fontsize=13, weight="bold", loc="left")
fig.tight_layout(); fig.savefig(out / "hw-00-diagram.png", dpi=140)
