"""Two scale drawings for the ternary price and prime-interval arguments."""

from math import log, sqrt

from build import text, box, line, m, ink, green, blue, red, pale, rule, slate, white


def simplex(c, width, bottom, zh=None):
    def title(x, y, en, cn):
        if zh:
            zh(c, x, y, cn, 10, ink)
        else:
            text(c, x, y, en, 9.2, "B", ink)

    box(c, m, bottom, width - 2 * m, 128, pale)
    x, y, r = m + 73, bottom + 52, 56
    triangle = ((0, 1), (-sqrt(3) / 2, -0.5), (sqrt(3) / 2, -0.5))
    pts = [(x + r * a, y + r * b) for a, b in triangle]
    for t0, t1 in zip(pts, (pts[1], pts[2], pts[0])):
        line(c, *t0, *t1, rule, 1.2)
    for j, (a, b) in enumerate(pts):
        line(c, x, y, a, b, rule)
        c.setFillColor(ink)
        c.circle(a, b, 2.2, stroke=0, fill=1)
        text(c, a, b + (6 if j == 0 else -13), str(j), 9.1, "B", ink, "c")
    laws = [(6, 2, 1), (1, 5, 2)]
    for law, letter, color, dy in zip(laws, ("z", "w"), (green, red), (1, -3)):
        a, b = (
            start + r * sum(d * t for d, t in zip(law, dim)) / 10
            for start, dim in zip((x, y), zip(*triangle))
        )
        line(c, x, y, a, b, color, 2.2)
        c.setFillColor(color)
        c.circle(a, b, 3.3, stroke=0, fill=1)
        text(c, a - 6, b + dy, letter, 9.3, "B", color, "r")
    c.setFillColor(blue)
    c.circle(x, y, 2.4, stroke=0, fill=1)
    text(c, x + 6, y + 3, "O", 8.2, "R", slate)
    line(c, m + 142, bottom + 15, m + 142, bottom + 113)
    x = m + 160
    title(x, bottom + 102, "Two partially filled color laws", "两个位置上的三色质量")
    for j, (law, letter, color) in enumerate(zip(laws, ("z", "w"), (green, red))):
        y = bottom + 76 - 24 * j
        text(c, x, y, letter, 10, "B", color)
        text(c, x + 19, y, "( " + " , ".join(f"{i / 10:.1f}" for i in law) + " )", 9.4)
        if zh:
            zh(c, x + 151, y, "空缺", 9, slate)
        else:
            text(c, x + 142, y, "Unfilled", 8.8, "R", slate)
        text(c, x + 198, y, f"{(10 - sum(law)) / 10:.1f}", 9.4, "B", ink)
    # (6*1+2*5+1*2)/100 = .18 and (3*.18-.9*.8)/2 = -.09.
    assert sum(a * b for a, b in zip(*laws)) == 18
    line(c, x, bottom + 40, width - m - 19, bottom + 40)
    if zh:
        zh(c, x, bottom + 18, "同色质量", 9.4, slate)
        zh(c, x + 138, bottom + 18, "内积", 9.4, slate)
    else:
        text(c, x, bottom + 18, "Same color", 8.8, "R", slate)
        text(c, x + 123, bottom + 18, "Dot product", 8.8, "R", slate)
    text(c, x + 68, bottom + 18, "0.18", 9.4, "B", ink)
    text(c, x + 198, bottom + 18, "-0.09", 9.4, "B", ink)


def interval(c, width, bottom, zh=None):
    box(c, m, bottom, width - 2 * m, 102, pale)
    left, right = m + 19, width - m - 19

    def tick(p):
        return left + (right - left) * log(p / 47) / log(2_000_000_000 / 47)

    if zh:
        zh(c, left, bottom + 79, "最后一个区间的素数范围", 10, ink)
        zh(c, right, bottom + 79, "对数刻度", 8.5, slate, "r")
    else:
        text(c, left, bottom + 79, "The last interval test", 9.2, "B", ink)
        text(c, right, bottom + 79, "Logarithmic scale", 8.2, "R", slate, "r")
    stops = (47, 4523, 400000, 2_000_000_000)
    labels = [("Keep", "保留"), ("Omit", "跳过"), ("Keep", "保留")]
    y = bottom + 42
    for (a, b), color, (en, cn) in zip(
        zip(stops, stops[1:]), (green, rule, green), labels
    ):
        c.setFillColor(color)
        c.rect(tick(a), y, tick(b) - tick(a), 23, stroke=0, fill=1)
        col = ink if color == rule else white
        center = (tick(a) + tick(b)) / 2
        if zh:
            zh(c, center, y + 8, cn, 9.3, col, "c")
        else:
            text(c, center, y + 8, en, 8.6, "B", col, "c")
    for p, side in zip(stops, ("l", "c", "c", "r")):
        line(c, tick(p), y, tick(p), y - 6, slate, 0.6)
        text(c, tick(p), y - 19, f"{p:,}", 8.1, "R", ink, side)
