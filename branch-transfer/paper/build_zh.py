"""Build the Chinese companion using XeLaTeX, ReportLab and pypdf."""

import os
from io import BytesIO
from pathlib import Path
from shutil import which
from subprocess import run
from tempfile import TemporaryDirectory

from build import (
    DEST,
    HOME,
    blue,
    box,
    green,
    ink,
    line,
    m,
    pale,
    red,
    rule,
    slate,
    text,
    white,
)
from diagrams import cycle, residue_union, twelve, two_passes
from pypdf import PdfReader, PdfWriter
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

options = [
    os.environ.get("C90_CJK_FONT"),
    "/System/Library/Fonts/STHeiti Medium.ttc",
    "/Library/Fonts/Arial Unicode.ttf",
    "/usr/share/fonts/truetype/wqy/wqy-zenhei.ttc",
]
font_path = next((p for p in options if p and Path(p).is_file()), None)
if not font_path:
    raise RuntimeError("Set C90_CJK_FONT to a Chinese TrueType font")
pdfmetrics.registerFont(TTFont("ZH", font_path, subfontIndex=0))


def zh(c, x, y, label, size=9.1, color=slate, side="l"):
    text(c, x, y, label, size, "ZH", color, side)


def tree(c, w, h):
    y = h - 341
    box(c, m, y, w - 2 * m, 104, pale)
    zh(c, m + 11, y + 80, "从低位到高位", 10, green)
    zh(c, m + 11, y + 53, "第一位分奇偶")
    zh(c, m + 11, y + 17, "第二位在各支内比较")
    x = m + 284
    for k, (name, color) in enumerate([("偶数支", green), ("奇数支", blue)]):
        u = x + (2 * k - 1) * 72
        line(c, x, y + 85, u, y + 54, color, 1.15)
        for j in range(2):
            v = u + (2 * j - 1) * 34
            line(c, u, y + 54, v, y + 23, color, 1.15)
            box(c, v - 17, y + 9, 34, 21, color)
            text(c, v, y + 16, str(2 * j + k), 10.6, "B", white, "c")
        box(c, u - 25, y + 46, 50, 19, white)
        zh(c, u, y + 53, name, 9.4, color, "c")
    box(c, x - 34, y + 74, 68, 20, ink)
    zh(c, x, y + 81, "所有标签", 9.4, white, "c")


def first_hit(c, w, h):
    y = 103
    box(c, m, y, w - 2 * m, 135, pale)
    zh(c, m + 12, y + 113, "一条固定奇数截面上的首次命中", 10, green)
    zh(c, w - m - 10, y + 113, "余数 4 先由 A 命中", 9, slate, "r")
    for i in range(8):
        x = m + 139 + (i + 0.5) * (w - 2 * m - 155) / 8
        text(c, x, y + 90, str(i), 9, "R", ink, "c")
        for t, present in enumerate((i % 2 == 0, i % 4 == 1, i == 4)):
            yy = y + 69 - t * 23
            if present:
                box(c, x - 13, yy - 5, 26, 17, (green, blue, rule)[t])
                text(c, x, yy, "ABC"[t], 9, "B", white if t < 2 else slate, "c")
            else:
                line(c, x - 2, yy + 3, x + 2, yy + 3, rule)
    for t, name in enumerate(["A     0  mod  2", "B     1  mod  4", "C     4  mod  8"]):
        text(c, m + 13, y + 69 - t * 23, name, 9, "B", ink)


def support(c, w, h):
    y = h - 383
    span = w - 2 * m
    box(c, m, y, span, 119, pale)
    mid = w * 0.5
    zh(c, m + 12, y + 99, "删去最小素数", 10, green)
    zh(c, w - m - 11, y + 99, "每一项误差只支付一次", 9, slate, "r")
    coords = [
        (mid, y + 82, "{11}"),
        (mid - 136, y + 48, "{3, 11}"),
        (mid, y + 48, "{5, 11}"),
        (mid + 136, y + 48, "{7, 11}"),
        (mid - 24, y + 17, "{3, 5, 11}"),
        (mid + 97, y + 17, "{3, 7, 11}"),
        (mid + 171, y + 17, "{5, 7, 11}"),
    ]
    for a, b in [(0, 1), (0, 2), (0, 3), (2, 4), (3, 5), (3, 6)]:
        x1, y1, _ = coords[a]
        x2, y2, _ = coords[b]
        line(c, x1, y1, x2, y2, slate, 0.9)
    for j, (x, v, label) in enumerate(coords):
        box(c, x - 33, v - 9, 66, 18, green if j == 0 else blue if j < 4 else white)
        text(c, x, v - 3, label, 8.8, "B", white if j < 4 else ink, "c")


def forms(c, w, h):
    y = 102
    dx = (w - 2 * m - 150) / 3
    box(c, m, y, w - 2 * m, 140, pale)
    zh(c, m + 12, y + 119, "同一个系数进入哪些矩阵", 10.1, green)
    zh(c, w - m - 10, y + 119, "每条边只付一次原价", 9, slate, "r")
    for j in range(3):
        x = m + 131 + (j + 0.5) * dx
        text(c, x, y + 94, "M" + str(j + 1), 9.6, "B", ink, "c")
        zh(c, m + 15, y + 71 - 24 * j, "模 " + str(1 << (j + 1)) + " 相同", 9.5, ink)
        for t in range(3):
            center = m + 131 + (t + 0.5) * dx
            box(c, center - 32, y + 66 - 24 * j, 64, 17, (green if t <= j else white))
            text(
                c,
                center,
                y + 71 - 24 * j,
                "A" + str(j + 1) if t <= j else "–",
                9,
                "B",
                white if t <= j else rule,
                "c",
            )


def four(c, w, h):
    y = 98
    box(c, m, y, w - 2 * m, 116, pale)
    zh(c, m + 12, y + 95, "21 列都取偶数标签时", 10, green)
    zh(c, w - m - 11, y + 95, "把标签全部反转，均值不变", 9, slate, "r")
    width = (w - 2 * m - 24) / 2
    for j in range(2):
        x = m + 12 + j * width
        color = [green, blue][j]
        box(c, x, y + 54, width - 4, 24, color)
        zh(c, x + width / 2 - 2, y + 62, ["偶数支", "奇数支"][j], 9.8, white, "c")
        for k in (0, 1):
            v = x + width * (0.25 + 0.5 * k) - 1
            zh(c, v, y + 34, "余 " + str(2 * k + j), 9.2, slate, "c")
            text(
                c, v, y + 13, [["15/13", "8/5"], ["0", "1"]][j][k], 10.8, "B", ink, "c"
            )


def shrink(c, w, h):
    y = 97
    box(c, m, y, w - 2 * m, 124, pale)
    zh(c, m + 12, y + 101, "首位保留 101 个符号", 10, green)
    zh(c, w - m - 12, y + 101, "原素数 103", 9, slate, "r")
    step = (w - 2 * m - 24) / 103
    for i in range(103):
        box(
            c,
            m + 12 + i * step,
            y + 65,
            step - 1,
            20,
            red if i in (23, 80) else green,
            0.5,
        )
    zh(c, m + 12, y + 42, "禁止的两种余因子", 9, red)
    for j, t in enumerate(["103 × 98 = 10094", "103 × 99 = 10197"]):
        text(c, m + 13 + j * 167, y + 18, t, 9.3, "B", ink)


def tickets(c, w, h):
    y = h - 487
    width = w - 2 * m
    box(c, m, y, width, 108, pale)
    zh(c, m + 12, y + 87, "32 列共享 10 个单位", 10.4, green)
    zh(c, m + width - 12, y + 87, "从选中素数较多的组开始分配", 9, slate, "r")
    step = (width - 36) / 32
    start = m + 18
    j = 0
    for level, k, frac in [(0, 4, 0), (1, 12, 0), (2, 12, 0.5), (3, 4, 1)]:
        center = start + (j + k / 2) * step
        text(c, center, y + 65, "j = " + str(level), 8.8, "B", ink, "c")
        for _ in range(k):
            x = start + j * step
            box(c, x + 1, y + 32, step - 2, 25, rule, 1)
            if frac:
                box(
                    c,
                    x + 1,
                    y + 32,
                    step - 2,
                    25 * frac,
                    green if level == 3 else blue,
                    1,
                )
            j += 1
        text(
            c,
            center,
            y + 15,
            ["0", "0", "12 × 1/2", "4 × 1"][level],
            9.2,
            "B",
            slate,
            "c",
        )


def page(c, w, h, i):
    if i > 1:
        zh(c, m, h - 39, "覆盖系统中的模四方法与奇支撑传递", 8.1, green)
        text(c, w - m, h - 39, "PROBLEM 2   /   C90", 7.8, "B", slate, "r")
        line(c, m, h - 49, w - m, h - 49)
    line(c, m, 49, w - m, 49)
    zh(c, m, 32, "研究草稿     /     中文导读", 8.1, slate)
    text(c, w - m, 32, str(i).zfill(2), 9, "B", green, "r")
    if i >= 85:
        from next_figures import cutoffs, extension, intervals, occupancy, weights, masses, census
        from current_figures import overwrite,signs,twin,two_laws,reversal,ratios,room,vacancy,variation
        from late_figures import axes, caps, passage, protect, same_set, shared, interior, packet

        settings = {
            87: (protect, h - 491),
            89: (caps, 120),
            92: (same_set, 112),
            93: (axes, h - 363),
            95: (shared, h - 364),
            96: (passage, 109),
            100: (interior, h - 448),
            101: (packet, h - 374),
            107: (overwrite,h-398),
            108: (signs,147),
            110: (twin,h-319),
            113: (two_laws,h-324),
            115: (reversal,147),
            117: (ratios,h-275),
            118: (room,130),
            120: (vacancy,h-413),
            121: (variation,h-379),
            124: (extension,142),
            126: (cutoffs,155),
            128: (intervals,149),
            130: (occupancy,151),
            131: (masses,150),
            132: (weights,164),
            133: (census,158),
        }
        if i in settings:
            draw, pos = settings[i]
            draw(c, w, pos, zh=zh)
        return
    # Figure positions in the original sections of the guide.
    if 24 <= i <= 31:
        if i == 28:
            from color_figures import simplex

            simplex(c, w, h - 412, zh=zh)
        return
    if 68 <= i <= 69:
        if i == 68:
            from color_figures import interval

            interval(c, w, h - 327, zh=zh)
        return
    i -= 10 if i >= 70 else 8 if i >= 32 else 0
    if i in (2, 4, 6, 14, 56, 59, 60):
        {
            2: tree,
            4: first_hit,
            6: support,
            14: forms,
            56: four,
            59: shrink,
            60: tickets,
        }[i](c, w, h)
    if i == 49:
        from diagrams import network_fragment

        network_fragment(
            c,
            w,
            m,
            box,
            line,
            text,
            pale,
            ink,
            green,
            blue,
            slate,
            white,
            h - 299,
            zh=zh,
        )
    if i == 54:
        from diagrams import matchings

        matchings(
            c,
            w,
            m,
            box,
            line,
            text,
            pale,
            ink,
            green,
            blue,
            slate,
            white,
            h - 377,
            zh=zh,
        )
    if i == 42:
        from diagrams import merge

        merge(
            c,
            w,
            m,
            box,
            line,
            text,
            pale,
            ink,
            green,
            blue,
            slate,
            white,
            h - 243,
            zh=zh,
        )
    if i == 70:
        from diagrams import priority

        priority(
            c, w, m, box, text, pale, ink, green, blue, slate, white, h - 344, zh=zh
        )
    if i == 66:
        twelve(
            c, w, m, box, text, pale, ink, green, blue, slate, white, y=h - 273, zh=zh
        )
    if i == 38:
        residue_union(
            c, w, m, box, text, pale, ink, green, blue, slate, white, y=h - 346, zh=zh
        )
    if i == 12:
        two_passes(
            c, w, m, box, line, text, pale, ink, green, blue, slate, white, y=133, zh=zh
        )
    if i == 27:
        from build_words import incidence

        incidence(c, w, h, zh=zh)
    if i == 26:
        cycle(
            c, w, m, box, line, text, pale, ink, green, blue, slate, white, y=346, zh=zh
        )
    if i == 34:
        from diagrams import odd_bins

        odd_bins(
            c,
            w,
            m,
            box,
            line,
            text,
            pale,
            ink,
            green,
            blue,
            slate,
            white,
            h - 330,
            zh=zh,
        )
    if i == 40:
        from diagrams import pentagon

        pentagon(
            c,
            w,
            m,
            box,
            line,
            text,
            pale,
            ink,
            green,
            blue,
            slate,
            white,
            h - 361,
            zh=zh,
        )


def compile_guide():
    tex = which("xelatex") or "/Library/TeX/texbin/xelatex"
    DEST.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix="residue-zh-") as folder:
        for _ in range(2):
            run(
                [
                    tex,
                    "-no-shell-escape",
                    "-halt-on-error",
                    "-interaction=batchmode",
                    "-output-directory=" + folder,
                    "guide.tex",
                ],
                cwd=HOME,
                check=True,
            )
        log = (Path(folder) / "guide.log").read_text(errors="replace")
        for note in ("Overfull", "Missing character", "undefined references"):
            if note in log:
                raise RuntimeError(note)
        reader = PdfReader(Path(folder) / "guide.pdf")
        if len(reader.pages) != 156:
            raise RuntimeError("check layout")
        doc = PdfWriter(clone_from=reader)
        for i, p in enumerate(doc.pages, 1):
            stream = BytesIO()
            canvas = Canvas(
                stream,
                pagesize=(float(p.mediabox.width), float(p.mediabox.height)),
                invariant=1,
            )
            page(canvas, float(p.mediabox.width), float(p.mediabox.height), i)
            canvas.showPage()
            canvas.save()
            stream.seek(0)
            p.merge_page(PdfReader(stream).pages[0])
            p.compress_content_streams()
        dest = DEST / "C90-guide-zh.pdf"
        with dest.open("wb") as f:
            doc.write(f)
        print(dest)


if __name__ == "__main__":
    compile_guide()
