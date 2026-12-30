"""Small vector examples for the research draft."""

from reportlab.lib.colors import HexColor


def additions(c, w, h, i, m, box, line, text, pale, ink, green, blue, slate, rule, white):
    span = w - 2 * m
    spacing = span / 2
    if i == 16:
        y = 144
        box(c, m, y, span, 112, pale)
        for j, caption in enumerate(["Same parity, opposite children", "Different parents"]):
            start = m + 11 + spacing * j
            text(c, start, y + 91, caption, 8.7, "B", ink)
            for k, r in enumerate([0, 2, 1, 3]):
                x = start + k * 45 + 16
                chosen = r in ([0, 2] if j == 0 else [0, 1])
                box(c, x - 14, y + 46, 30, 23, (green if r == 0 else blue) if chosen else white)
                text(c, x + 1, y + 54, str(r), 10, "B", white if chosen else slate, "c")
                if k in [0, 2]:
                    line(c, x - 10, y + 74, x + 57, y + 74, rule, 1)
            text(c, start, y + 24, "First product   " + ("+1" if not j else "−1"), 8.4, "R", slate)
            text(c, start, y + 10, "Second dot product   " + ("−1" if not j else "0"), 8.4, "R", slate)
    elif i == 7:
        y = 127
        box(c, m, y, span, 135, pale)
        text(c, m + 11, y + 113, "Deleting the smallest prime", 9.4, "B", green)
        text(c, m + span - 11, y + 113, "Every child has one parent", 8.1, "R", slate, "r")
        mid = m + span / 2
        coords = [
            (mid, y + 84, "{11}"),
            (mid - 134, y + 46, "{3, 11}"),
            (mid, y + 46, "{5, 11}"),
            (mid + 134, y + 46, "{7, 11}"),
            (mid - 27, y + 16, "{3, 5, 11}"),
            (mid + 100, y + 16, "{3, 7, 11}"),
            (mid + 171, y + 16, "{5, 7, 11}"),
        ]
        for a, b in [(0, 1), (0, 2), (0, 3), (2, 4), (3, 5), (3, 6)]:
            x0, y0, _ = coords[a]
            x1, y1, _ = coords[b]
            line(c, x0, y0, x1, y1, slate, 0.85)
        for index, (x, yy, s) in enumerate(coords):
            col = green if index == 0 else blue if index < 4 else white
            box(c, x - 32, yy - 9, 64, 18, col)
            text(c, x, yy - 3, s, 8.4, "B", ink if col == white else white, "c")
    elif i == 29:
        y = 91
        box(c, m, y, span, 115, pale)
        text(c, m + 12, y + 94, "Compressing 103 to 101 at cutoff 10001", 9, "B", green)
        text(c, m + 12, y + 74, "Only the cofactors 98 and 99 can cross the cutoff.", 8.6, "R", ink)
        start = m + 13
        step = (span - 25) / 103
        cut = HexColor("#AC4E31")
        for t in range(103):
            box(c, start + step * t, y + 40, max(1, step - 1), 19, cut if t in [23, 80] else green, 0.5)
        text(c, m + 12, y + 17, "Two forbidden first digits at most", 8.4, "R", cut)
        text(c, m + span - 12, y + 17, "101 permitted symbols remain available", 8.4, "B", green, "r")
    elif i == 30:
        y = 88
        box(c, m, y, span, 117, pale)
        text(c, m + 12, y + 96, "One block of three binary digits", 9.3, "B", green)
        text(c, m + span - 12, y + 96, "p = 2     a = 1     q = 4507", 8.4, "R", slate, "r")
        for j in range(8):
            x = m + 12 + j * (span - 24) / 8
            dx = (span - 24) / 8
            box(c, x, y + 54, dx - 5, 24, blue if j >= 4 else green)
            text(c, x + dx / 2 - 2, y + 62, format(j, "03b"), 9.5, "B", white, "c")
            text(c, x + dx / 2 - 2, y + 38, "digit " + str(j + 1), 8, "R", slate, "c")
        text(
            c,
            m + 12,
            y + 12,
            "With one q digit fixed, retain two binary digits for f = 0 or all three for f = 1.",
            8.3,
            "R",
            slate,
        )
