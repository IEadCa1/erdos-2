"""Build the mathematical note, with ReportLab diagrams and running heads."""

from io import BytesIO
from pathlib import Path
from shutil import which
from subprocess import run
from tempfile import TemporaryDirectory

import reportlab
from diagrams import comparison, cycle, residue_union, twelve, two_passes
from extra_figures import additions
from pypdf import PdfReader, PdfWriter
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

HOME = Path(__file__).resolve().parent
DEST = HOME.parent / "output" / "pdf"
for f, path in [("R", "Vera.ttf"), ("B", "VeraBd.ttf")]:
    pdfmetrics.registerFont(
        TTFont(f, str(Path(reportlab.__file__).resolve().parent / "fonts" / path))
    )
ink = HexColor("#182F45")
slate = HexColor("#486276")
green = HexColor("#006B63")
blue = HexColor("#386C99")
red = HexColor("#9D432D")
rule = HexColor("#C2D1D7")
mint = HexColor("#E6F4F1")
pale = HexColor("#F3F7F8")
white = HexColor("#FFFFFF")
m = 27 * 72 / 25.4


def text(c, x, y, s, size=9, font="R", col=ink, side="l"):
    widths = pdfmetrics.getFont(font).face.charWidths
    missing = [ch for ch in s if ord(ch) not in widths]
    if missing:
        raise ValueError((font, s, missing))
    c.setFillColor(col)
    c.setFont(font, size)
    {"l": c.drawString, "c": c.drawCentredString, "r": c.drawRightString}[side](x, y, s)


def line(c, x0, y0, x1, y1, color=rule, sw=0.7):
    c.setStrokeColor(color)
    c.setLineWidth(sw)
    c.line(x0, y0, x1, y1)


def box(c, x, y, w, h, fg, r=3):
    c.setFillColor(fg)
    c.roundRect(x, y, w, h, r, fill=1, stroke=0)


def tree(c, w, h):
    y = h - 488
    width = w - 2 * m
    box(c, m, y, width, 102, pale)
    text(c, m + 11, y + 81, "Low bits first", 9, "B", green)
    text(c, m + 11, y + 57, "First contrast", 8.4, "R", slate)
    text(c, m + 11, y + 43, "even vs odd", 8.4, "R", slate)
    text(c, m + 11, y + 22, "Two child contrasts", 8.4, "R", slate)
    left = m + 134
    dx = (width - 145) / 4
    mid = left + 2 * dx
    for u, col, parity in ((1, green, "even"), (3, blue, "odd")):
        x = left + dx * u
        line(c, mid, y + 83, x, y + 58, col, 1)
        for v in (-0.5, 0.5):
            xt = x + dx * v
            line(c, x, y + 54, xt, y + 23, col, 1)
            box(c, xt - 14, y + 10, 28, 20, col)
            digit = (0 if u == 1 else 1) + (2 if v > 0 else 0)
            text(c, xt, y + 16, str(digit), 10, "B", white, "c")
        box(c, x - 25, y + 45, 50, 20, white)
        text(c, x, y + 52, parity, 9, "B", col, "c")
    box(c, mid - 41, y + 73, 82, 20, ink)
    text(c, mid, y + 80, "all residues", 8.8, "B", white, "c")


def assignment(c, w, h):
    y = 153
    width = w - 2 * m
    box(c, m, y, width, 122, pale)
    text(c, m + 12, y + 101, "First hits on a fixed odd fibre", 9.5, "B", green)
    dx = (width - 157) / 8
    for i in range(8):
        x = m + 140 + (i + 0.5) * dx
        text(c, x, y + 79, str(i), 9, "R", slate, "c")
        for j in range(3):
            b = (i % 2 == 0, i % 4 == 1, i == 4)[j]
            cy = y + 59 - j * 19
            if b:
                box(c, x - 12, cy - 4, 24, 15, (green, blue, rule)[j])
                text(c, x, cy, "ABC"[j], 8.5, "B", white if j < 2 else slate, "c")
            else:
                line(c, x - 2, cy + 3, x + 2, cy + 3, rule)
    for j, s in enumerate(["A    0 mod 2", "B    1 mod 4", "C    4 mod 8"]):
        text(c, m + 13, y + 59 - 19 * j, s, 8.4, "B", slate)
    text(c, m + width - 12, y + 101, "A precedes C at residue 4", 8, "R", slate, "r")


def tickets(c, w, h):
    y = 126
    width = w - 2 * m
    box(c, m, y, width, 128, pale)
    text(c, m + 12, y + 105, "A ten-unit budget among 32 columns", 9.7, "B", green)
    text(
        c,
        m + width - 12,
        y + 105,
        "t = 4    hits = 3    threshold = 22",
        8.1,
        "R",
        slate,
        "r",
    )
    step = (width - 36) / 32
    start = m + 18
    j = 0
    for level, k, frac in [(0, 4, 0), (1, 12, 0), (2, 12, 0.5), (3, 4, 1)]:
        center = start + (j + k / 2) * step
        text(c, center, y + 79, "j = " + str(level), 8.5, "B", ink, "c")
        for col in range(k):
            x = start + j * step
            box(c, x + 1, y + 44, step - 2, 26, rule, 1)
            if frac:
                box(
                    c,
                    x + 1,
                    y + 44,
                    step - 2,
                    26 * frac,
                    green if level == 3 else blue,
                    1,
                )
            j += 1
        text(
            c,
            center,
            y + 27,
            ["0", "0", "12 x 1/2", "4 x 1"][level],
            8.4,
            "B",
            slate,
            "c",
        )
    text(
        c,
        m + 12,
        y + 8,
        "Allocate in decreasing subset size. All columns within a level receive the same fraction.",
        7.9,
        "R",
        slate,
    )


def decorate(c, w, h, i):
    right = w - m
    if i > 1:
        part = next(
            title
            for end, title in (
                (2, "Residue contrasts"),
                (5, "Initial comparison"),
                (12, "The two-coordinate comparison"),
                (18, "Quadratic certificates"),
                (21, "Joint word constraints"),
                (25, "A transfer at 5"),
                (31, "Another prime and the deep pairs"),
                (33, "Larger prime transfers"),
                (36, "Certificates and limits"),
                (41, "Prime and row counts"),
                (48, "Numerical verification"),
                (55, "Extending the prime comparison"),
                (62, "Counting details"),
                (66, "Reciprocal sums"),
                (70, "Further agreement laws"),
                (75, "Actual labels on mixed moduli"),
                (83, "Partners at modulus 128"),
                (89, "Actual ternary increments"),
                (93, "The three-color certificate"),
                (95, "The unrestricted bound"),
                (98, "Prime factors in an interval"),
                (103, "Trimming and common color demand"),
                (107, "Simultaneous contrast bounds"),
                (109, "Prime factor requirements"),
                (116, "Original moduli and common cylinders"),
                (123, "Splits across binary depths"),
                (125, "Collisions of old cylinders"),
                (128, "Marked row counts"),
                (131, "The reciprocal sum"),
                (135, "Shared prices and three binary digits"),
                (139, "Trit contacts and signed words"),
                (146, "Marking both 3 and 5"),
                (153, "Parity and a second marked price"),
                (157, "Reversing the order of insertion"),
                (161, "A short interval of first moduli"),
                (165, "Variable charges on the support tree"),
                (168, "A common signed error"),
                (172, "Keeping the first three binary prices"),
                (176, "Two intervals for the same assignment"),
                (181, "Vacancies in the actual list"),
                (185, "Allow a repeated rough prime"),
                (189, "Rearrangement with variable weights"),
                (193, "Trit prices on the same assignments"),
                (195, "Simultaneous parent inequalities"),
                (198, "Marked laws and propagated prices"),
                (201, "Coverage of the remaining primes"),
                (202, "First-bit prices and verification"),
                (205, "One trit and the remaining suffix"),
                (207, "The final comparison"),
                (210, "Original moduli and their residues"),
                (211, "Reproduction"),
            )
            if i <= end
        )
        text(
            c,
            m,
            h - 39,
            "D I S T I N C T    C O V E R I N G    S Y S T E M S",
            7.8,
            "B",
            green,
        )
        text(c, right, h - 39, part, 8.5, "R", slate, "r")
        line(c, m, h - 49, right, h - 49)
    line(c, m, 49, right, 49)
    text(c, m, 33, "RESEARCH DRAFT", 7.5, "B", slate)
    text(c, m + 100, 33, "30 December 2026", 7.7, "R", slate)
    text(c, right, 32, f"{i:02}", 9, "B", green, "r")
    if i == 2:
        tree(c, w, h)
    if i == 6:
        assignment(c, w, h)
    if i == 20:
        cycle(c, w, m, box, line, text, pale, ink, green, blue, slate, white)
    if i == 23:
        comparison(c, w, m, box, line, text, pale, ink, green, blue, slate, white)
    if i == 71:
        twelve(c, w, m, box, text, pale, ink, green, blue, slate, white, y=118)
    if i == 67:
        residue_union(c, w, m, box, text, pale, ink, green, blue, slate, white, y=128)
    if i == 29:
        two_passes(
            c, w, m, box, line, text, pale, ink, green, blue, slate, white, y=126
        )
    if i >= 99:
        from next_figures import cutoffs, extension, intervals, occupancy, weights, masses, census
        from current_figures import overwrite,signs,twin,two_laws,reversal,ratios,room,vacancy,variation
        from late_figures import (
            axes,
            caps,
            compare_five,
            packet,
            passage,
            interior,
            protect,
            same_set,
            shared,
        )

        settings = {
            102: (protect, h - 484),
            105: (caps, 142),
            111: (axes, h - 457),
            112: (same_set, 106),
            115: (compare_five, 131),
            119: (passage, 135),
            120: (shared, 128),
            122: (interior, 107),
            125: (packet, h - 337),
            136: (overwrite, 96),
            138: (signs, 103),
            142: (twin, 126),
            149: (two_laws, 147),
            154: (reversal, 117),
            161: (ratios, 98),
            162: (room, 122),
            165: (vacancy, 113),
            166: (variation, 126),
            169: (extension,120),
            171: (cutoffs,125),
            175: (intervals,117),
            177: (occupancy,139),
            178: (masses,143),
            180: (weights,123),
            181: (census,80),
        }
        if i in settings:
            draw, pos = settings[i]
            draw(c, w, pos)
    if i == 91:
        from color_figures import simplex

        simplex(c, w, 107)
    if i == 96:
        from color_figures import interval

        interval(c, w, 99)
    if i == 81:
        from diagrams import priority

        priority(c, w, m, box, text, pale, ink, green, blue, slate, white, h - 326)
    if i == 40:
        tickets(c, w, h)
    additions(
        c,
        w,
        h,
        i - 8 if 34 <= i <= 46 else (0 if i > 25 else i),
        m,
        box,
        line,
        text,
        pale,
        ink,
        green,
        blue,
        slate,
        rule,
        white,
    )


def create():
    tex = which("xelatex") or "/Library/TeX/texbin/xelatex"
    DEST.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix="coverage-tex-") as tmp:
        for _ in range(2):
            run(
                [
                    tex,
                    "-no-shell-escape",
                    "-halt-on-error",
                    "-interaction=batchmode",
                    "-output-directory=" + tmp,
                    "note.tex",
                ],
                cwd=HOME,
                check=True,
            )
        log = (Path(tmp) / "note.log").read_text(errors="replace")
        for msg in ["Overfull", "Missing character", "undefined references"]:
            if msg in log:
                raise RuntimeError(msg)
        rd = PdfReader(Path(tmp) / "note.pdf")
        if len(rd.pages) != 211:
            raise RuntimeError("check diagram positions and folios")
        out = PdfWriter(clone_from=rd)
        for i, p in enumerate(out.pages, 1):
            w, h = float(p.mediabox.width), float(p.mediabox.height)
            mem = BytesIO()
            canvas = Canvas(mem, pagesize=(w, h), invariant=1)
            decorate(canvas, w, h, i)
            canvas.showPage()
            canvas.save()
            mem.seek(0)
            p.merge_page(PdfReader(mem).pages[0])
            p.compress_content_streams()
        result = DEST / "Residue-contrasts.pdf"
        with result.open("wb") as target:
            out.write(target)
        print(result)


if __name__ == "__main__":
    create()
