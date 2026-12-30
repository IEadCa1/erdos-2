"""Diagrams for the local coupling criteria. Coordinates in PDF points."""

from math import hypot


def ordered(c, w, h, page, P):
    m, box, line, text, ink, slate, white, pale, blue, green, red = P

    def dot(x, y, label, color):
        c.setFillColor(color)
        c.circle(x, y, 10, stroke=0, fill=1)
        text(c, x, y - 3, label, 9, "B", white, "c")

    def arrow(x1, y1, x2, y2):
        a, b = x2 - x1, y2 - y1
        u, v = a / hypot(a, b), b / hypot(a, b)
        x, y = x2 - 13 * u, y2 - 13 * v
        line(c, x1, y1, x, y, blue, 1.3)
        for i in (1, -1):
            line(c, x, y, x - 6 * u + 3 * i * v, y - 6 * v - 3 * i * u, blue, 1.3)

    if page == 73:
        y = h - 443
        box(c, m, y, w - 2 * m, 121, pale)
        text(c, m + 13, y + 101, "The even prefix", 10, "B", blue)
        text(c, w - m - 13, y + 101, "Three incompatible pair events", 9, "B", ink, "r")
        for j, name in enumerate(["0", "2", "odd"]):
            x = m + 62 + 47 * j
            text(c, x, y + 79, name, 9, "B", slate, "c")
            text(c, m + 22, y + 55 - 20 * j, "ABC"[j], 9, "B", slate, "c")
            for k in range(3):
                t = y + 58 - 20 * k
                on = k in [(0, 1), (0, 2), (1, 2)][j]
                box(c, x - 21, t - 8, 42, 16, (blue, green, red)[j] if on else white)
                text(
                    c,
                    x,
                    t - 3,
                    "1/2" if on else "0",
                    9,
                    "B" if on else "R",
                    white if on else slate,
                    "c",
                )
            rx = m + 227
            text(
                c,
                rx,
                y + 76 - 25 * j,
                ["A B", "A C", "B C"][j],
                9,
                "B",
                (blue, green, red)[j],
            )
            text(
                c,
                rx + 38,
                y + 76 - 25 * j,
                ["both 0", "both 2", "both outside"][j],
                9,
                "R",
                ink,
            )
            text(
                c,
                w - m - 16,
                y + 76 - 25 * j,
                "1/2",
                9,
                "B",
                (blue, green, red)[j],
                "r",
            )
    if page == 76:
        y = 96
        box(c, m, y, w - 2 * m, 145, pale)
        text(c, m + 14, y + 122, "Four witnesses for six pairs", 10, "B", blue)
        nodes = [
            (m + 38, y + 21),
            (m + 172, y + 21),
            (m + 105, y + 95),
            (m + 105, y + 47),
        ]
        for i, j in [(0, 1), (1, 2), (2, 0)]:
            line(c, *nodes[i], *nodes[j], blue, 1.6)
        for i in range(3):
            line(c, *nodes[i], *nodes[3], green, 1.4)
        for i, p in enumerate(nodes):
            dot(*p, str(i + 1), blue if i < 3 else green)
        x = m + 211
        text(c, x, y + 94, "Row 1", 9, "B", blue)
        text(c, x, y + 78, "The three edges on labels 1, 2 and 3.", 9, "R", slate)
        text(c, x, y + 54, "Rows 2, 3 and 4", 9, "B", green)
        text(c, x, y + 38, "One edge each to the fourth label.", 9, "R", slate)
        text(c, x, y + 16, "Required time   16/15  >  1", 9, "B", red)
    if page == 77:
        y = 98
        box(c, m, y, w - 2 * m, 146, pale)
        text(c, m + 14, y + 123, "The last possible pattern", 10, "B", blue)
        nodes = [
            (m + 48, y + 94),
            (m + 166, y + 94),
            (m + 166, y + 24),
            (m + 48, y + 24),
        ]
        for i in range(4):
            arrow(*nodes[i], *nodes[(i + 1) % 4])
        for i in (0, 1):
            line(c, *nodes[i], *nodes[i + 2], red, 1.7)
        for i, p in enumerate(nodes):
            dot(*p, "abcd"[i], ink)
        x = m + 210
        text(c, x, y + 97, "Directed cycle", 9, "B", blue)
        text(c, x, y + 80, "Each arrow starts at a zero entry.", 9, "R", slate)
        text(c, x, y + 55, "Opposite vertices", 9, "B", red)
        text(c, x, y + 38, "Both ends of a diagonal are positive.", 9, "R", slate)
        text(c, x, y + 21, "Their outgoing neighbors are distinct.", 9, "R", slate)
    if page == 80:
        y = 102
        box(c, m, y, w - 2 * m, 133, pale)
        text(c, m + 14, y + 111, "Why mix the orders?", 10, "B", blue)
        text(c, w - m - 12, y + 111, "Two rows on two branches", 8.6, "R", slate, "r")
        for j, (name, l, r) in enumerate(
            [
                ("First order", 0, 1),
                ("Reverse order", 1, 0),
                ("Equal mixture", 0.5, 0.5),
            ]
        ):
            p = m + 12 + 142 * j
            text(c, p, y + 88, name, 9, "B", ink)
            for t, (label, a) in enumerate([("Row 1", l), ("Row 2", r)]):
                text(c, p, y + 62 - 21 * t, label, 8, "R", slate)
                box(c, p + 36, y + 60 - 21 * t, 74, 10, white, 1)
                if a:
                    box(
                        c,
                        p + 36,
                        y + 60 - 21 * t,
                        74 * a,
                        10,
                        green if j == 2 else blue,
                        1,
                    )
                line(c, p + 73, y + 57 - 21 * t, p + 73, y + 73 - 21 * t, red, 1.2)
            text(
                c,
                p,
                y + 18,
                ["Price  3/2", "Price  3/2", "Price  1"][j],
                9,
                "B",
                green if j == 2 else ink,
            )
        text(
            c,
            w - m - 14,
            y + 5,
            "Red marks show the other branch at 1/2.",
            7,
            "R",
            slate,
            "r",
        )
