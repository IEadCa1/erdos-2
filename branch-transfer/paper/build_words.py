"""Build the standalone article on low-digit consistency, with vector diagrams."""

from io import BytesIO
from pathlib import Path
from tempfile import TemporaryDirectory
from shutil import which
from subprocess import run
from itertools import combinations
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from pypdf import PdfReader, PdfWriter
from build import HOME, DEST, box, line, text, tree, m, ink, slate, white
from diagrams import cycle, pentagon, odd_bins, merge

accent = HexColor("#245787")
green = HexColor("#12665A")
peach = HexColor("#9A432D")
pale = HexColor("#F1F5F9")


def states(c, w, h):
    y = h - 338
    box(c, m, y, w - 2 * m, 113, pale)
    text(c, m + 12, y + 92, "Five partitions of three words", 9.3, "B", accent)
    text(c, w - m - 12, y + 92, "Staying at any state is allowed", 8, "R", slate, "r")
    l = m + 54
    r = w - m - 58
    mid = w / 2
    for k, label in enumerate(("12 | 3", "13 | 2", "23 | 1")):
        v = y + 44 + (1 - k) * 24
        line(c, l + 35, y + 44, mid - 36, v, green, 0.92)
        line(c, mid + 36, v, r - 36, y + 44, accent, 0.92)
        box(c, mid - 36, v - 9, 72, 18, green, 3)
        text(c, mid, v - 3, label, 9, "B", white, "c")
    for x, label in ((l, "123"), (r, "1 | 2 | 3")):
        box(c, x - 35, y + 32, 70, 24, accent, 3)
        text(c, x, y + 41, label, 9.7, "B", white, "c")
    text(c, l, y + 15, "All together", 8.2, "R", slate, "c")
    text(c, r, y + 15, "All distinct", 8.2, "R", slate, "c")
    text(
        c, mid, y + 3, "Binary steps move at most one column right", 7.5, "R", ink, "c"
    )


def witness(c, w):
    y = 89
    box(c, m, y, w - 2 * m, 151, pale)
    text(c, m + 12, y + 131, "A boundary point at four digits", 9, "B", accent)
    text(c, w - m - 11, y + 131, "Mass in units of 1/400", 8, "R", slate, "r")
    colors = [accent, green, HexColor("#4B9D93"), HexColor("#81C3B9"), peach]
    labels = ["Together", "Only 12", "Only 13", "Only 23", "Distinct"]
    for k, label in enumerate(labels):
        x = m + 14 + 84 * k
        box(c, x, y + 104, 6, 9, colors[k], 1)
        text(c, x + 10, y + 105, label, 7.6, "R", ink)
    data = [
        (100, 100, 100, 100, 0),
        (98, 99, 101, 101, 1),
        (96, 100, 100, 102, 2),
        (94, 0, 101, 103, 102),
    ]
    for j, row in enumerate(data, 1):
        assert sum(row) == 400
        yy = y + 89 - 21 * (j - 1)
        text(c, m + 12, yy - 3, "Digit " + str(j), 8.1, "B", slate)
        x = m + 60
        for cnt, col in zip(row, colors):
            if not cnt:
                continue
            v = cnt * (w - 2 * m - 73) / 400
            c.setFillColor(col)
            c.rect(x, yy - 7, v, 14, fill=1, stroke=0)
            if cnt >= 50:
                text(
                    c,
                    x + v / 2,
                    yy - 3,
                    str(cnt),
                    8.3,
                    "B",
                    white if col in (accent, green, peach) else ink,
                    "c",
                )
            x += v
    text(
        c,
        m + 12,
        y + 7,
        "At the final step the state with only pair 12 together is exhausted.",
        8.1,
        "R",
        ink,
    )


def split(c, w):
    y = 89
    box(c, m, y, w - 2 * m, 140, pale)
    text(c, m + 12, y + 119, "The five left signs", 9.4, "B", accent)
    text(c, w - m - 12, y + 119, "Two positive, three negative", 8.5, "R", slate, "r")
    x0 = m + 47
    x1 = m + 160
    for a in (y + 39, y + 83):
        for b in (y + 27, y + 61, y + 95):
            line(c, x0, a, x1, b, accent, 1)
    for x, vals, s, col in ((x0, [39, 83], "+", green), (x1, [27, 61, 95], "−", peach)):
        for v in vals:
            c.setFillColor(col)
            c.circle(x, y + v, 10, stroke=0, fill=1)
            text(c, x, y + v - 3.8, s, 11, "B", white, "c")
    text(c, m + 215, y + 88, "Six split edges", 10, "B", green)
    text(c, m + 215, y + 66, "Each contributes at most two.", 8.6, "R", ink)
    text(c, m + 215, y + 47, "The other four contribute zero.", 8.6, "R", ink)
    text(c, m + 215, y + 23, "Maximum signed sum    12", 9.1, "B", accent)


def incidence(c, w, h, zh=None):
    y = h - (332 if zh is None else 427)
    box(c, m, y, w - 2 * m, 162, pale)
    if zh is not None:
        zh(c, m + 12, y + 142, "跨边的第二位比较值", 9.5, accent)
        zh(c, w - m - 12, y + 142, "单位为千分之一", 8.7, slate, "r")
    else:
        text(c, m + 12, y + 142, "Signed second scores", 9.3, "B", accent)
        text(
            c, w - m - 12, y + 142, "Numbers shown in thousandths", 8.3, "R", slate, "r"
        )
    dx = (w - 2 * m - 62) / 10
    for i in range(5):
        text(c, m + 25, y + 100 - 20 * i, "L" + str(i), 8.4, "B", ink, "c")
    for k, (i, j) in enumerate(combinations(range(5), 2)):
        x = m + 49 + dx * (k + 0.5)
        text(c, x, y + 121, str(i) + str(j), 8.6, "B", ink, "c")
        for a in range(5):
            yy = y + 103 - 20 * a
            col = green if a == i else peach if a == j else white
            box(c, x - dx / 2 + 1.4, yy - 8.7, dx - 2.8, 17.4, col, 2)
            text(
                c,
                x,
                yy - 3,
                "+61" if a == i else "−61" if a == j else "0",
                8,
                "B" if a in (i, j) else "R",
                white if a in (i, j) else slate,
                "c",
            )


def decorate(c, w, h, i):
    if i > 1:
        group = next(
            x
            for n, x in (
                (2, "Residue words"),
                (7, "Three words"),
                (9, "Modulus four"),
                (12, "Equal sample weights"),
                (16, "Unbounded number of words"),
                (21, "One distinguished word"),
                (23, "Divisors and sparse tests"),
                (24, "Using the tests"),
                (26, "More than two positions"),
                (32, "Supporting forms on a divisor lattice"),
                (34, "Mixed moduli"),
                (38, "Full-depth tests"),
                (43, "Arbitrary first divisors"),
                (45, "Ternary examples"),
                (54, "Sharp denominators at modulus four"),
                (63, "Fixed denominators and unit flows"),
                (72, "Agreements on a clique"),
                (80, "Attaining the ordered bounds"),
                (86, "Signed counts and facets"),
                (88, "An obstruction on every even size"),
                (94, "One missing signed observation"),
                (95, "A mixed pair at six"),
                (97, "The signed ray"),
                (100, "All divisors at once"),
                (104, "Repairing one primitive contrast"),
                (106, "Sharp deletion parameters"),
                (107, "Verification"),
            )
            if i <= n
        )
        text(c, m, h - 39, "A G R E E M E N T    L A W S", 8, "B", accent)
        text(c, w - m, h - 39, group, 8.4, "R", slate, "r")
        line(c, m, h - 49, w - m, h - 49)
    line(c, m, 49, w - m, 49)
    text(c, m, 33, "RESEARCH DRAFT", 7.6, "B", slate)
    text(c, m + 103, 33, "28 December 2026", 7.8, "R", slate)
    text(c, w - m, 32, f"{i:02}", 9.5, "B", accent, "r")
    if i == 2:
        c.saveState()
        c.translate(0, 14)
        tree(c, w, h)
        c.restoreState()
    if i == 3:
        states(c, w, h)
    if i == 6:
        witness(c, w)
    if i == 8:
        cycle(
            c, w, m, box, line, text, pale, ink, green, accent, slate, white, y=h - 490
        )
    if i == 39:
        merge(c, w, m, box, line, text, pale, ink, green, accent, slate, white, h - 318)
    if i == 37:
        odd_bins(
            c, w, m, box, line, text, pale, ink, green, accent, slate, white, h - 378
        )
    if i == 33:
        pentagon(
            c, w, m, box, line, text, pale, ink, green, accent, slate, white, h - 352
        )
    if i == 57:
        from diagrams import network_fragment

        network_fragment(
            c, w, m, box, line, text, pale, ink, green, accent, slate, white, h - 298
        )
    if i == 68:
        from diagrams import matchings

        matchings(
            c, w, m, box, line, text, pale, ink, green, accent, slate, white, h - 366
        )
    if i in (73, 76, 77, 80):
        from ordered_figures import ordered

        ordered(
            c,
            w,
            h,
            i,
            (m, box, line, text, ink, slate, white, pale, accent, green, peach),
        )
    if i in (81, 88, 90):
        from signed_figures import draw

        draw(c, w, i)
    if i in (95, 102):
        from signed_figures import six_cells, transfer_pair

        (six_cells if i == 95 else transfer_pair)(c, w)
    if i == 13:
        split(c, w)
    if i == 14:
        incidence(c, w, h)


def create():
    tex = which("xelatex") or "/Library/TeX/texbin/xelatex"
    DEST.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix="word-tex-") as tmp:
        for _ in range(2):
            run(
                [
                    tex,
                    "-no-shell-escape",
                    "-halt-on-error",
                    "-interaction=batchmode",
                    "-output-directory=" + tmp,
                    "words.tex",
                ],
                cwd=HOME,
                check=True,
            )
        report = (Path(tmp) / "words.log").read_text(errors="replace")
        for word in ("Overfull", "Missing character", "undefined references"):
            if word in report:
                raise RuntimeError(word)
        rd = PdfReader(Path(tmp) / "words.pdf")
        if len(rd.pages) != 107:
            raise RuntimeError("check figure positions")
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
        result = DEST / "Agreement-laws.pdf"
        with result.open("wb") as f:
            out.write(f)
        print(result)


if __name__ == "__main__":
    create()
