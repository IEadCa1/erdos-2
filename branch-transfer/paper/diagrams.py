"""Vector drawings for four-word compatibility and the two insertion orders."""

from reportlab.lib.colors import HexColor


def cycle(
    c, w, m, box, line, text, pale, ink, green, blue, slate, white, y=86, zh=None
):
    span = w - 2 * m
    cut = HexColor("#A34831")
    box(c, m, y, span, 141, pale)
    cx = m + 98
    dx = 57
    yy = y + 71
    pts = [
        (cx - dx, yy + 39),
        (cx + dx, yy + 39),
        (cx - dx, yy - 39),
        (cx + dx, yy - 39),
    ]
    for a, b, sign in [(0, 1, 1), (1, 3, -1), (3, 2, -1), (2, 0, -1)]:
        x0, y0 = pts[a]
        x1, y1 = pts[b]
        color = green if sign > 0 else cut
        if sign < 0:
            c.setDash(3.5, 2)
        line(c, x0, y0, x1, y1, color, 1.3)
        c.setDash()
        X = (x0 + x1) / 2
        Y = (y0 + y1) / 2
        box(c, X - 15, Y - 7, 30, 14, pale)
        text(c, X, Y - 3, "+1/2" if sign > 0 else "−1/2", 8.7, "B", color, "c")
    for i, (x, y0) in enumerate(pts):
        is1 = i in (0, 3)
        color = green if is1 else blue
        if is1:
            c.setFillColor(color)
            c.circle(x, y0, 10, fill=1, stroke=0)
        else:
            box(c, x - 10, y0 - 10, 20, 20, color, 2)
        text(c, x, y0 - 3, str(i + 1), 9, "B", white, "c")
    x = m + 192
    if zh:
        zh(c, x, y + 108, "四条边的符号无法同时实现", 11, ink)
        zh(c, x, y + 83, "圆形是一组，方形是另一组。", 9.2, slate)
        zh(c, x, y + 65, "只有两组奇偶相同时，四条边才有贡献。", 9.2, slate)
        zh(c, x, y + 35, "要求的符号乘积为负，闭环乘积必须为正。", 9.2, cut)
    else:
        text(c, x, y + 108, "The four required signs conflict", 10, "B", ink)
        text(
            c, x, y + 84, "Circles share parity. Squares share parity.", 8.8, "R", slate
        )
        text(
            c,
            x,
            y + 67,
            "All four edges contribute on the same event.",
            8.8,
            "R",
            slate,
        )
        text(c, x, y + 37, "Required product   −1", 9, "B", cut)
        text(c, x, y + 19, "Actual cycle product   +1", 9, "B", green)


def comparison(c, w, m, box, line, text, pale, ink, green, blue, slate, white):
    width = w - 2 * m
    y = 125
    box(c, m, y, width, 122, pale)
    text(c, m + 13, y + 99, "Rearranging the same unweighted remainder", 9.5, "B", ink)
    for height, caption, a, b, col, detail in [
        (64, "First order", "5", "3", blue, "separates the two losses"),
        (30, "Reverse order", "3", "5", green, "retains the loss when 3 misses"),
    ]:
        text(c, m + 13, y + height - 3, caption, 8.6, "B", col)
        line(c, m + 114, y + height, m + 215, y + height, col, 1)
        for shift, v in [(110, a), (218, b)]:
            box(c, m + shift - 13, y + height - 10, 26, 20, col)
            text(c, m + shift, y + height - 3, v, 9, "B", white, "c")
        c.setStrokeColor(col)
        c.line(m + 158, y + height + 3, m + 163, y + height)
        c.line(m + 158, y + height - 3, m + 163, y + height)
        text(c, m + 250, y + height - 3, detail, 8.4, "R", slate)


def residue_union(
    c, w, m, box, text, pale, ink, green, blue, slate, white, y=106, zh=None
):
    span = w - 2 * m
    both = HexColor("#8E432E")
    box(c, m, y, span, 101, pale)
    if zh:
        zh(c, m + 12, y + 80, "被改写的 15 种低位中，有 7 种属于这个并集", 10.8, ink)
    else:
        text(
            c,
            m + 12,
            y + 80,
            "Seven of the fifteen overwritten residues lie in the union",
            10,
            "B",
            ink,
        )
    dx = (span - 22) / 15
    for r in range(15):
        x = m + 11 + r * dx
        fill = (
            both if r == 0 else green if r % 3 == 0 else blue if r % 5 == 0 else white
        )
        box(c, x + 1, y + 40, dx - 2, 25, fill)
        text(
            c,
            x + dx / 2,
            y + 49,
            str(r),
            9.6,
            "B",
            slate if fill == white else white,
            "c",
        )
    for step, color, cn, en in [
        (0, green, "只被 3 整除", "3 only"),
        (1, blue, "只被 5 整除", "5 only"),
        (2, both, "同时被 3 和 5 整除", "Both divisors"),
        (3, white, "不在并集内", "Neither"),
    ]:
        x = m + 13 + step * (span - 22) / 4
        box(c, x, y + 16, 10, 10, color, 2)
        if zh:
            zh(c, x + 15, y + 17, cn, 8.6, slate)
        else:
            text(c, x + 15, y + 17, en, 8.6, "R", slate)


def two_passes(
    c, w, m, box, line, text, pale, ink, green, blue, slate, white, y=104, zh=None
):
    span = w - 2 * m
    box(c, m, y, span, 107, pale)
    if zh:
        zh(c, m + 12, y + 85, "同一个模 7 误差，依次删去两个较小的坐标", 10.6, ink)
    else:
        text(
            c,
            m + 12,
            y + 85,
            "Carry the error at 7 through two successive misses",
            10,
            "B",
            ink,
        )
    points = [m + 68, m + span / 2, m + span - 68]
    for i, (x, num, cn, en) in enumerate(
        zip(
            points,
            [5, 3, 0],
            ["保留 3 和 5", "只保留 3", "删去 3 和 5"],
            ["3 and 5 real", "Only 3 real", "Both deleted"],
        )
    ):
        box(c, x - 29, y + 41, 58, 24, ink if i == 2 else green if i == 1 else blue)
        text(c, x - 2, y + 49, "E", 11, "B", white, "c")
        text(c, x + 5, y + 45, str(num), 7.2, "B", white, "c")
        if zh:
            zh(c, x, y + 18, cn, 9.1, slate, "c")
        else:
            text(c, x, y + 18, en, 8.7, "R", slate, "c")
        if i == 2:
            continue
        right = points[i + 1] - 34
        left = x + 34
        line(c, left, y + 53, right, y + 53, slate, 1.2)
        line(c, right - 4, y + 56, right, y + 53, slate, 1.2)
        line(c, right - 4, y + 50, right, y + 53, slate, 1.2)
        text(
            c,
            (right + left) / 2,
            y + 59,
            "4 / 5" if i == 0 else "2 / 3",
            8.4,
            "B",
            slate,
            "c",
        )


def twelve(c, w, m, box, text, pale, ink, green, blue, slate, white, y=110, zh=None):
    span = w - 2 * m
    for j, col in [(0, green), (1, blue)]:
        left = m + j * (span + 10) / 2
        width = (span - 10) / 2
        box(c, left, y, width, 106, pale)
        if zh:
            zh(c, left + 10, y + 88, "偶数" if j == 0 else "奇数", 9.5, col)
            zh(c, left + width - 9, y + 88, "按模 4 分成两列", 8.1, slate, "r")
        else:
            text(c, left + 10, y + 88, "Even" if j == 0 else "Odd", 9.1, "B", col)
            text(
                c,
                left + width - 9,
                y + 88,
                "Columns by residue mod 4",
                8.1,
                "R",
                slate,
                "r",
            )
        step = (width - 75) / 2
        for k in range(2):
            offset = left + 65 + (k + 0.5) * step
            a = j + 2 * k
            text(c, offset, y + 72, str(a), 8.7, "B", col, "c")
            for b in range(3):
                v = a + 4 * ((b - a) % 3)
                row = y + 52 - 20 * b
                if k == 0:
                    text(c, left + 11, row + 3, "mod 3", 7.8, "R", slate)
                    text(c, left + 55, row + 3, str(b), 8.4, "B", col, "c")
                box(c, offset - step / 2 + 2, row - 1, step - 4, 17, white, 2)
                text(c, offset, row + 3, str(v), 9.4, "B", ink, "c")


def pentagon(
    c, w, m, box, line, text, pale, ink, green, blue, slate, white, y, zh=None
):
    """The order simplex intersected with p2<=1/2 and p3<=2/3."""
    from reportlab.lib.colors import HexColor

    def label(x, h, en, cn):
        if zh:
            zh(c, x, h, cn, 9.2, blue)
        else:
            text(c, x, h, en, 9.1, "B", blue)

    x = m + 35
    z = y + 25
    u = 143
    box(c, m, y, w - 2 * m, 148, pale, 5)
    edge = HexColor("#95ACBF")
    fill = HexColor("#D6E6EB")
    accent = HexColor("#974028")
    line(c, x - 3, z, x + 116, z, slate, 0.72)
    line(c, x, z - 3, x, z + 109, slate, 0.72)
    text(c, x + 127, z - 3, "p2", 8.7, "B", slate, "c")
    text(c, x - 6, z + 105, "p3", 8.7, "B", slate, "r")
    points = [(0, 0), (0.5, 0), (0.5, 0.5), (1 / 3, 2 / 3), (0, 2 / 3)]
    coords = [(x + i * u, z + j * u) for i, j in points]
    p = c.beginPath()
    p.moveTo(*coords[0])
    for q in coords[1:]:
        p.lineTo(*q)
    p.close()
    c.setStrokeColor(blue)
    c.setLineWidth(1.1)
    c.setFillColor(fill)
    c.drawPath(p, fill=1, stroke=1)
    for k, (X, Y) in enumerate(coords):
        col = accent if k == 2 else blue
        c.setFillColor(col)
        c.circle(X, Y, 3.35 if k == 2 else 2.6, stroke=0, fill=1)
        dx, dy = [(-8, -11), (0, -12), (10, -3), (1, 7), (-10, -3)][k]
        text(c, X + dx, Y + dy, "ABCDE"[k], 8.3, "B", col, "c")
    at = m + 177
    line(c, at - 4, y + 13, at - 4, y + 135, edge, 0.5)
    label(at + 10, y + 127, "Order list", "顺序")
    for j, p0 in enumerate(("p2", "p3", "p6")):
        text(c, at + 139 + j * 44, y + 127, p0, 8.8, "B", blue, "c")
    line(c, at + 10, y + 117, w - m - 15, y + 117, edge, 0.5)
    for j, (a, t1, t2, t3) in enumerate(
        [
            ("6", "0", "0", "1"),
            ("2, 6", "1/2", "0", "1/2"),
            ("2, 3", "1/2", "1/2", "0"),
            ("3, 2", "1/3", "2/3", "0"),
            ("3, 6", "0", "2/3", "1/3"),
        ]
    ):
        Y = y + 100 - j * 21
        col = accent if j == 2 else ink
        if j == 2:
            box(c, at + 6, Y - 6, w - m - at - 17, 16, white, 2)
        text(c, at + 14, Y, "ABCDE"[j], 8.4, "B", col)
        text(c, at + 53, Y, a, 8.8, "B" if j == 2 else "R", col)
        for k, t in enumerate((t1, t2, t3)):
            text(c, at + 139 + k * 44, Y, t, 8.6, "B" if j == 2 else "R", col, "c")


def odd_bins(
    c, w, m, box, line, text, pale, ink, green, blue, slate, white, y, zh=None
):
    """Four odd positions indexed only up to permutation."""
    from reportlab.lib.colors import HexColor

    width = w - 2 * m
    box(c, m, y, width, 103, pale, 5)
    if zh:
        zh(c, m + 13, y + 83, "模 8 的四个奇数位置", 10, blue)
        zh(c, w - m - 13, y + 83, "只数七个普通标签", 8.7, slate, "r")
    else:
        text(c, m + 13, y + 83, "Four odd residues modulo eight", 9.5, "B", blue)
        text(c, w - m - 13, y + 83, "Counts of ordinary leaves", 8.4, "R", slate, "r")
    step = (width - 18) / 4
    for k, (v, en, ch) in enumerate(
        [
            ("x", "Position of 1", "1 号所在格"),
            ("y", "Other position", "其余位置"),
            ("z", "Other position", "其余位置"),
            ("0", "Position of 2", "2 号所在格"),
        ]
    ):
        x = m + 9 + (k + 0.5) * step
        color = [green, blue, blue, HexColor("#91432C")][k]
        box(c, x - step / 2 + 4, y + 12, step - 8, 59, white, 4)
        box(c, x - step / 2 + 4, y + 67, step - 8, 4, color, 1)
        text(c, x, y + 40, v, 16, "B", color, "c")
        if zh:
            zh(c, x, y + 21, ch, 8.4, slate, "c")
        else:
            text(c, x, y + 21, en, 8.3, "R", slate, "c")


def merge(c, w, m, box, line, text, pale, ink, green, blue, slate, white, top, zh=None):
    """An actual pair of translations on the branches of Z/9."""
    span = w - 2 * m
    bottom = top - 110
    box(c, m, bottom, span, 110, pale)
    if zh:
        for x, label in [
            (61, "模 9"),
            (span / 2 - 28, "支内位移"),
            (span - 127, "模 6"),
        ]:
            zh(c, m + x, top - 16, label, 9.1, ink, "c")
    else:
        for x, label in [
            (61, "Modulo 9"),
            (span / 2 - 28, "Translation"),
            (span - 127, "Modulo 6"),
        ]:
            text(c, m + x, top - 16, label, 9, "B", ink, "c")
    for i, (row, target) in enumerate(
        [([0, 3, 6], [0, 2, 4]), ([1, 4, 7], [3, 5, 1]), ([2, 5, 8], [5, 1, 3])]
    ):
        y = top - 34 - 26 * i
        color = green if i == 0 else blue
        for center, labels in [(m + 61, row), (w - m - 127, target)]:
            for j, number in enumerate(labels):
                x = center + (j - 1) * 33
                box(c, x - 14, y - 9, 28, 18, color, 3)
                text(c, x, y - 3, str(number), 9.2, "B", white, "c")
        start = m + 117
        end = w - m - 184
        mid = (start + end) / 2
        line(c, start, y, end, y, color, 1)
        line(c, end - 5, y - 3, end, y, color, 1)
        line(c, end - 5, y + 3, end, y, color, 1)
        box(c, mid - 20, y - 9, 40, 18, white)
        text(c, mid, y - 3, ("0", "+1", "+2")[i], 9, "B", color, "c")
    line(c, w - m - 70, top - 52, w - m - 70, top - 94, blue, 1)
    for y in (top - 52, top - 94):
        line(c, w - m - 75, y, w - m - 70, y, blue, 1)
    if zh:
        zh(c, w - m - 38, top - 37, "偶数支", 9, green, "c")
        zh(c, w - m - 38, top - 77, "同一奇数支", 9, blue, "c")
    else:
        text(c, w - m - 38, top - 37, "Even", 8.7, "B", green, "c")
        text(c, w - m - 38, top - 76, "Both odd", 8.7, "B", blue, "c")


def priority(c, w, m, box, text, pale, ink, green, blue, slate, white, top, zh=None):
    """The four lifts are ordered by their first, then their second bit."""
    span = w - 2 * m
    box(c, m, top - 108, span, 108, pale)

    def label(x, y, a, b, col=slate, sz=8.6):
        if zh:
            zh(c, x, y, b, sz + 0.6, col)
        else:
            text(c, x, y, a, sz, "B" if col == ink else "R", col)

    label(m + 12, top - 17, "One side at a fixed parent", "固定父格的同一侧", ink, 9.2)
    start = m + 160
    dx = (span - 173) / 4
    for i, q in enumerate(("00", "01", "10", "11")):
        text(c, start + (i + 0.5) * dx, top - 17, q, 8.8, "B", slate, "c")
    for r, (cap, cn, width) in enumerate(
        [
            ("An odd index wins", "奇下标优先", 4),
            ("One additional bit", "多指定一位", 2),
            ("Two additional bits", "多指定两位", 1),
        ]
    ):
        floor = top - 46 - 25 * r
        label(m + 12, floor + 6, cap, cn)
        color = green if r == 0 else blue
        box(c, start + 1.5, floor, width * dx - 3, 18, color, 3)
        text(
            c,
            start + width * dx / 2,
            floor + 6,
            ["1", "1/2", "1/4"][r],
            9,
            "B",
            white,
            "c",
        )
        for i in range(width, 4):
            box(c, start + i * dx + 1.5, floor, dx - 3, 18, white, 3)
            text(c, start + (i + 0.5) * dx, floor + 6, "·", 9.5, "B", slate, "c")


def network_fragment(
    c, w, m, box, line, text, pale, ink, green, blue, slate, white, y, zh=None
):
    """A source, its two outgoing edges and the pair of inserted midpoints."""
    span = w - 2 * m
    box(c, m, y, span, 110, pale)

    def label(x, v, en, cn, color=ink):
        if zh:
            zh(c, x, v, cn, 9.1, color, "c")
        else:
            text(c, x, v, en, 8.7, "B", color, "c")

    def seven(x, z, s):
        c.setFillColor(green)
        c.circle(x, z, 13.2, fill=1, stroke=0)
        text(c, x, z - 2.5, s, 7.6 if len(s) > 2 else 8.7, "B", white, "c")

    def eight(x, z):
        box(c, x - 10, z - 10, 20, 20, blue, 3)
        text(c, x, z - 3, "8", 9.5, "B", white, "c")

    for j in range(3):
        x = m + span * (j + 0.5) / 3
        u = x - 45
        v = x + 45
        mid = y + 52
        a = mid + 20
        b = mid - 20
        label(
            x,
            y + 91,
            ["Two arcs", "Subdivide", "Identify the midpoints"][j],
            ["两条出边", "各加一个中点", "两个中点合并"][j],
        )
        if j < 2:
            line(c, u, mid, v, a, slate, 1.2)
            line(c, u, mid, v, b, slate, 1.2)
        else:
            for dy in (-3, 3):
                line(c, u, mid + dy, x, mid + dy, slate, 1.2)
            line(c, x, mid, v, a, slate, 1.2)
            line(c, x, mid, v, b, slate, 1.2)
        seven(u, mid, "a")
        seven(v, a, "2a")
        seven(v, b, "2a+1")
        if j == 1:
            eight(x, mid + 10.5)
            eight(x, mid - 10.5)
        elif j == 2:
            eight(x, mid)
        if j < 2:
            line(
                c,
                m + span * (j + 1) / 3,
                y + 11,
                m + span * (j + 1) / 3,
                y + 99,
                white,
                1,
            )
    label(
        w / 2,
        y + 8,
        "Circles represent cells of seven. Squares represent cells of eight.",
        "圆形代表七元组，方形代表八元组。",
        slate,
    )


def matchings(
    c, w, m, box, line, text, pale, ink, green, blue, slate, white, y, zh=None
):
    """The three matchings at the same 3+1 coloring."""
    span = w - 2 * m
    box(c, m, y, span, 110, pale)
    for j, (title, edges) in enumerate(
        [
            ("12  +  34", ((0, 1), (2, 3))),
            ("13  +  24", ((0, 2), (1, 3))),
            ("14  +  23", ((0, 3), (1, 2))),
        ]
    ):
        x = m + span * (j + 0.5) / 3
        yy = y + 56
        pts = [
            (x - 30, yy + 19),
            (x + 30, yy + 19),
            (x - 30, yy - 19),
            (x + 30, yy - 19),
        ]
        text(c, x, y + 93, title, 9.1, "B", ink, "c")
        for i, k in edges:
            if k == 3:
                c.setDash(3, 2)
            line(c, *pts[i], *pts[k], slate if k == 3 else green, 1.6)
            c.setDash()
        for i, (a, b) in enumerate(pts):
            if i == 3:
                box(c, a - 8.8, b - 8.8, 17.6, 17.6, blue, 2.5)
            else:
                c.setFillColor(green)
                c.circle(a, b, 8.8, fill=1, stroke=0)
            text(c, a, b - 3, str(i + 1), 8.7, "B", white, "c")
        if zh:
            zh(c, x, y + 10, "同组边数为 1", 8.9, ink, "c")
        else:
            text(c, x, y + 10, "One within-parent edge", 8.3, "R", ink, "c")
        if j < 2:
            line(
                c,
                m + span * (j + 1) / 3,
                y + 11,
                m + span * (j + 1) / 3,
                y + 99,
                white,
                1,
            )
