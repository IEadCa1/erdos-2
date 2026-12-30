"""Vector illustrations for the final margin and prefix arguments."""

from build import blue, box, green, ink, line, m, pale, red, slate, text, white


def label(c, x, y, en, cn, zh=None, bold=False, color=slate, side="l", size=8.8):
    if zh:
        zh(c, x, y, cn, size + 0.4, color, side)
    else:
        text(c, x, y, en, size, "B" if bold else "R", color, side)


def protect(c, w, y, zh=None):
    span = w - 2 * m
    box(c, m, y, span, 122, pale)
    label(
        c,
        m + 12,
        y + 102,
        "Keep one request per color",
        "每种颜色只看最大的要求",
        zh,
        True,
        green,
        size=10,
    )
    for i, (v, color) in enumerate(
        [(0.40, blue), (0.33, green), (0.22, red), (0.18, slate)]
    ):
        cy = y + 78 - i * 19
        text(c, m + 16, cy, "ABCD"[i], 8.4, "B", color)
        box(c, m + 34, cy - 1, 174, 10, white, 1.5)
        box(c, m + 34, cy - 1, v * 420, 10, color, 1.5)
        text(c, m + 220, cy, f"{v:.2f}", 8.5, "B", ink)
    x = m + 274
    line(c, x - 11, y + 12, x - 11, y + 90)
    label(c, x, y + 75, "Three largest fractions", "最大的三个比例", zh, True, ink)
    text(c, x, y + 53, "0.40 + 0.33 + 0.22", 11.3, "R", green)
    text(c, x, y + 33, "= 0.95", 13, "B", green)
    label(c, x, y + 13, "All four sum to 1.13.", "四项合计为 1.13", zh, False, slate)


def caps(c, w, y, zh=None):
    box(c, m, y, w - 2 * m, 148, pale)
    label(
        c,
        m + 12,
        y + 126,
        "Upper bounds on three signed contrasts",
        "三层偏差上界的变化",
        zh,
        True,
        green,
        size=10,
    )
    box(c, w - m - 168, y + 126, 13, 6, blue, 1)
    label(c, w - m - 150, y + 125, "Earlier", "原上界", zh)
    box(c, w - m - 85, y + 126, 13, 6, green, 1)
    label(c, w - m - 67, y + 125, "Tighter", "新上界", zh)
    for k, (a, b) in enumerate(
        [
            (0.010481253, 0.005606091),
            (0.011451325, 0.010775985),
            (0.011451325, 0.009737799),
        ]
    ):
        cy = y + 95 - 35 * k
        x = m + 67
        label(
            c,
            m + 14,
            cy - 2,
            "Digit " + str(k + 1),
            "第" + str(k + 1) + "位",
            zh,
            True,
            ink,
        )
        for v, color, p in [(a, blue, cy + 3), (b, green, cy - 9)]:
            box(c, x, p, 244 * v / 0.012, 8, color, 1)
            text(c, m + 325, p + 1, f"{v:.9f}", 8.2, "R", color)
    label(
        c,
        m + 13,
        y + 5,
        "First recurrence at minimum 12428",
        "以最小模数至少为 12428 的主递推为例",
        zh,
        size=7.8,
    )


def axes(c, w, y, zh=None):
    box(c, m, y, w - 2 * m, 119, pale)
    label(
        c,
        m + 13,
        y + 99,
        "Two independent coordinates",
        "两套坐标分开处理",
        zh,
        True,
        green,
        size=10,
    )
    for j, (a, b, d, e) in enumerate(
        [
            ("Original 73", "原来的 73", "71 retained symbols", "限制到 71 个符号"),
            ("Original 71", "原来的 71", "All 71 symbols", "保留全部 71 个符号"),
        ]
    ):
        cy = y + 73 - 34 * j
        col = blue if not j else green
        box(c, m + 13, cy - 7, 112, 23, col)
        label(c, m + 69, cy + 1, a, b, zh, True, white, "c")
        line(c, m + 125, cy + 5, m + 143, cy + 5, col, 1.2)
        box(c, m + 143, cy - 7, 137, 23, white)
        label(c, m + 211, cy + 1, d, e, zh, True, col, "c")
        label(
            c,
            m + 297,
            cy + 1,
            ["Retained rows", "Deleted rows"][j],
            ["用于保留系统", "用于被删行的提升"][j],
            zh,
            True,
            col,
        )
    label(
        c,
        m + 13,
        y + 9,
        "The restriction at 73 does not change the free digits of the erased axis.",
        "原 73 坐标的限制，不改变被删行所用的原 71 坐标。",
        zh,
        size=8.2,
    )


def same_set(c, w, y, zh=None):
    box(c, m, y, w - 2 * m, 147, pale)
    label(
        c,
        m + 12,
        y + 125,
        "Each digit has to cover the same missed set",
        "每个数字都要补齐相同的漏集",
        zh,
        True,
        green,
        size=10,
    )
    x = m + 76
    for i in range(4):
        yy = y + 93 - i * 20
        label(c, m + 13, yy + 2, "Digit " + str(i), "数字 " + str(i), zh)
        for j in range(12):
            col = green if j in (1, 4, 5, 9, 11) else white
            box(c, x + j * 28, yy, 25, 12, col, 1)
    label(
        c,
        x,
        y + 11,
        "Columns represent points in the other coordinates.",
        "各列表示其余坐标的取值，绿色为待覆盖的点。",
        zh,
        size=8.2,
    )


def shared(c, w, y, zh=None):
    box(c, m, y, w - 2 * m, 127, pale)
    label(
        c,
        m + 13,
        y + 106,
        "One vertex for a repeated modulus",
        "重复出现的同一个模数",
        zh,
        True,
        green,
        size=10,
    )
    label(c, w - m - 12, y + 106, "Last prime 53", "末素数 53", zh, False, slate, "r")
    x0, x1, x2 = m + 66, w / 2, w - m - 66
    for x, v, l, col in [
        (x0, "79 500", "0 mod 4", blue),
        (x2, "19 080", "2 mod 4", red),
    ]:
        line(c, x, y + 58, x1, y + 58, col, 1.4)
        box(c, x - 47, y + 43, 94, 30, col)
        text(c, x, y + 54, v, 11, "B", white, "c")
        text(c, x, y + 26, l, 9, "B", col, "c")
    box(c, x1 - 40, y + 43, 80, 30, green)
    text(c, x1, y + 54, "15 900", 11, "B", white, "c")
    text(c, (x0 + x1) * 0.5, y + 77, "N = 375", 8, "R", blue, "c")
    text(c, (x1 + x2) * 0.5, y + 77, "N = 225", 8, "R", red, "c")
    label(c, x1, y + 25, "One label", "共用一个余数", zh, True, green, "c")
    label(
        c,
        x1,
        y + 7,
        "The two displayed events cannot both stay unsplit.",
        "两批列无法同时保持各自内部的标签一致。",
        zh,
        color=slate,
        side="c",
        size=8.0,
    )


def passage(c, w, y, zh=None):
    box(c, m, y, w - 2 * m, 138, pale)
    label(
        c,
        m + 12,
        y + 116,
        "From a common row to a split price",
        "从原始行到分流下界",
        zh,
        True,
        green,
        size=10,
    )
    x = m + 12
    for j, ((a, b), color) in enumerate(
        zip(
            [
                ("Prefix packets", "按低位分组"),
                ("Mixed differences", "计算四点差"),
                ("Pure hinge", "保留正部损失"),
            ],
            [blue, green, red],
        )
    ):
        a0 = x + 145 * j
        box(c, a0, y + 65, 124, 31, color)
        label(c, a0 + 62, y + 77, a, b, zh, True, white, "c")
        if j < 2:
            line(c, a0 + 124, y + 80, a0 + 145, y + 80, slate, 1.0)
    label(
        c,
        x,
        y + 39,
        "Every missed earlier prime retains a factor of at least 1 - c / p.",
        "每个未命中的前序素数都保留至少 1 - c / p 的系数。",
        zh,
    )
    label(
        c,
        x,
        y + 18,
        "Test each binary prefix length on its own budget.",
        "逐个前缀长度检验同一份费用上限。",
        zh,
    )


def compare_five(c, w, y, zh=None):
    box(c, m, y, w - 2 * m, 135, pale)
    label(
        c,
        m + 14,
        y + 113,
        "Two uses of a parity law",
        "两种奇偶费用分开保留",
        zh,
        True,
        green,
        size=10,
    )
    center = w / 2
    for side in (0, 1):
        x = m + 14 + side * 210
        color = (green, blue)[side]
        label(
            c,
            x,
            y + 86,
            ["First-depth mass", "Remaining mass"][side],
            ["真实的第一层质量", "剩余的上界质量"][side],
            zh,
            True,
            color,
        )
        for k in range(3):
            xx = x + 60 * k
            take = k == 0 or side == 0
            box(c, xx, y + 47, 54, 23, color if take else white)
            text(
                c,
                xx + 27,
                y + 55,
                ["1", "2, 3", "4+"][k],
                9,
                "B",
                white if take else slate,
                "c",
            )
        label(
            c,
            x,
            y + 24,
            ["All eligible old depths", "Only depth one"][side],
            ["可以与各档旧行相遇", "仅与第一档旧行相遇"][side],
            zh,
        )
    line(c, center - 7, y + 16, center - 7, y + 98)


def interior(c, w, y, zh=None):
    span = w - 2*m
    box(c,m,y,span,143,pale)
    label(c,m+13,y+120,"Divisors retained in one event","同一批次中保留的约数",zh,True,green,size=10)
    label(c,w-m-13,y+120,"Minimal in blue","蓝色表示极小行",zh,False,slate,"r")
    cols=[m+span*t for t in (.12,.38,.63,.88)]
    nodes = (
        (15264,0,90), (22896,0,57), (17172,0,24), (45792,1,90),
        (34344,1,24), (68688,2,24), (137376,3,57),
    )
    for a,b in ((0,3),(1,3),(1,5),(2,4),(4,5),(3,6),(5,6)):
        u,i,h0=nodes[a]
        v,j,h1=nodes[b]
        assert v%u==0
        double=v==2*u and a in (4,5)
        line(c,cols[i]+31,y+h0,cols[j]-31,y+h1,
             green if double else slate,2.3 if double else .9)
    for v,i,h in nodes:
        box(c,cols[i]-35,y+h-10,70,20,blue if i==0 else green,3)
        text(c,cols[i],y+h-3,f"{v:,}".replace(",", " "),9.6,"B",white,"c")


def packet(c, w, y, zh=None):
    """One even cylinder fills both even slots, leaving two for three words."""
    span = w - 2 * m
    box(c, m, y, span, 132, pale)
    label(
        c, m + 12, y + 112,
        "Five slots requested, four available",
        "四个格子，合计需要五个位置", zh, True, green, size=10,
    )
    label(c, w - m - 12, y + 112, "One possible assignment", "一种分配方式", zh, side="r")
    left = m + 40
    step = 45
    for i, r in enumerate([0, 2, 1, 3]):
        x = left + step * i
        text(c, x + 18, y + 91, str(r), 9.1, "B", ink, "c")
        for j in range(4):
            z = y + 69 - j * 17
            present = i in [(0, 1), (2,), (3,), (2,)][j]
            color = [blue, green, green, red][j]
            if i == 0:
                text(c, m + 20, z + 4, "ABCD"[j], 8.5, "B", color, "c")
            box(c, x, z, 36, 14, color if present else white, 1.4)
            if present:
                text(c, x + 18, z + 3.8, "ABCD"[j], 8, "B", white, "c")
    x = left + step * 4 + 13
    line(c, x - 11, y + 14, x - 11, y + 98)
    for j, (en, cn) in enumerate([
        ("Residues modulo four", "按奇偶排列四个余数"),
        ("A takes both even slots.", "A 同时占据两个偶数格。"),
        ("B and C fill the odd slots.", "B 和 C 各占一个奇数格。"),
        ("D must share a slot.", "D 无论选哪格都要与前面某行相遇。"),
        ("Here B and D agree at 1.", "图中 B 和 D 都取余数 1。"),
    ]):
        label(c, x, y + 90 - 17 * j, en, cn, zh, j == 0,
              ink if j == 0 else red if j == 4 else slate, size=8.5)
