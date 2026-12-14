"""Builds the 5-slide suppression deck with python-pptx.

python3 build_deck.py deck_data.json landscape.png OUT.pptx
"""
import json
import math
import sys
from statistics import mean

from pptx import Presentation
from pptx.chart.data import XyChartData
from pptx.dml.color import RGBColor
from pptx.enum.chart import XL_CHART_TYPE, XL_LEGEND_POSITION, XL_MARKER_STYLE, XL_TICK_LABEL_POSITION
from pptx.enum.shapes import MSO_SHAPE, MSO_CONNECTOR
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.util import Inches, Pt, Emu

data = json.load(open(sys.argv[1]))
landscape_png, out = sys.argv[2], sys.argv[3]

INK = RGBColor(0x0B, 0x3C, 0x49)
MUTED = RGBColor(0x5B, 0x6F, 0x75)
GRID = RGBColor(0xD9, 0xE1, 0xE3)
TINT = RGBColor(0xEE, 0xF4, 0xF5)
HIGH = RGBColor(0x2E, 0x7D, 0x5B)
LOW = RGBColor(0x9F, 0xCB, 0x98)
EMPTY = RGBColor(0xC9, 0xD3, 0xD6)
REL = RGBColor(0xE0, 0x7B, 0x24)
REL_LIGHT = RGBColor(0xF2, 0xB4, 0x7E)
REL_DARK = RGBColor(0x9A, 0x4A, 0x0F)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
HEAD, BODY = "Cambria", "Calibri"

prs = Presentation()
prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
BLANK = prs.slide_layouts[6]
TITLE_ONLY = prs.slide_layouts[5]


def text(slide, x, y, w, h, paras, size=14, color=INK, font=BODY, anchor=MSO_ANCHOR.TOP,
         align=PP_ALIGN.LEFT, margin=0.0, space_after=0, name=None):
    """paras: list of paragraphs; each a string or a list of (text, {bold, color, size, italic})."""
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    if name:
        tb.name = name
    tf = tb.text_frame
    tf.word_wrap = True
    tf.vertical_anchor = anchor
    for side in ("left", "right", "top", "bottom"):
        setattr(tf, f"margin_{side}", Inches(margin))
    for i, para in enumerate(paras):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.alignment = align
        p.space_after = Pt(space_after)
        runs = [(para, {})] if isinstance(para, str) else para
        for t, o in runs:
            r = p.add_run()
            r.text = t
            f = r.font
            f.name = o.get("font", font)
            f.size = Pt(o.get("size", size))
            f.bold = o.get("bold", False)
            f.italic = o.get("italic", False)
            f.color.rgb = o.get("color", color)
    return tb


def title(slide, t, sub=None):
    ph = slide.shapes.title
    ph.left, ph.top, ph.width, ph.height = Inches(0.6), Inches(0.35), Inches(12.1), Inches(0.75)
    tf = ph.text_frame
    tf.text = t
    tf.word_wrap = True
    tf.vertical_anchor = MSO_ANCHOR.TOP
    for side in ("left", "right", "top", "bottom"):
        setattr(tf, f"margin_{side}", 0)
    p = tf.paragraphs[0]
    p.alignment = PP_ALIGN.LEFT
    for r in p.runs:
        r.font.name, r.font.size, r.font.bold, r.font.color.rgb = HEAD, Pt(30), True, INK
    if sub:
        text(slide, 0.6, 1.0, 12.1, 0.4, [sub], size=16, color=MUTED, name="Subtitle")


def box(slide, x, y, w, h, fill, line=None, shape=MSO_SHAPE.ROUNDED_RECTANGLE, name=None, adj=0.08):
    s = slide.shapes.add_shape(shape, Inches(x), Inches(y), Inches(w), Inches(h))
    if shape == MSO_SHAPE.ROUNDED_RECTANGLE:
        s.adjustments[0] = adj
    s.fill.solid()
    s.fill.fore_color.rgb = fill
    if line is None:
        s.line.fill.background()
    else:
        s.line.color.rgb = line
        s.line.width = Pt(1)
    s.shadow.inherit = False
    if name:
        s.name = name
    return s


def badge(slide, x, y, label, d=0.42, fill=INK, size=14):
    c = box(slide, x, y, d, d, fill, shape=MSO_SHAPE.OVAL)
    tf = c.text_frame
    for side in ("left", "right", "top", "bottom"):
        setattr(tf, f"margin_{side}", 0)
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    p = tf.paragraphs[0]
    p.alignment = PP_ALIGN.CENTER
    r = p.add_run()
    r.text = label
    r.font.name, r.font.size, r.font.bold, r.font.color.rgb = BODY, Pt(size), True, WHITE
    return c


def style_axis(ax, title_text, lo=None, hi=None, major=None, fmt=None, log=False):
    ax.has_major_gridlines = True
    ax.major_gridlines.format.line.color.rgb = GRID
    ax.major_gridlines.format.line.width = Pt(0.75)
    ax.format.line.color.rgb = MUTED
    ax.tick_labels.font.size = Pt(12)
    ax.tick_labels.font.name = BODY
    ax.tick_labels.font.color.rgb = MUTED
    if fmt:
        ax.tick_labels.number_format = fmt
        ax.tick_labels.number_format_is_linked = False
    if lo is not None:
        ax.minimum_scale = lo
    if hi is not None:
        ax.maximum_scale = hi
    if major is not None:
        ax.major_unit = major
    ax.has_title = True
    tf = ax.axis_title.text_frame
    tf.text = title_text
    for r in tf.paragraphs[0].runs:
        r.font.size, r.font.name, r.font.bold, r.font.color.rgb = Pt(13), BODY, False, INK


def style_series(s, color, marker=None, size=8, line=None, dash=None, hollow=False, width=2.25):
    if marker is None:
        s.marker.style = XL_MARKER_STYLE.NONE
    else:
        s.marker.style = marker
        s.marker.size = size
        s.marker.format.fill.solid()
        s.marker.format.fill.fore_color.rgb = WHITE if hollow else color
        s.marker.format.line.color.rgb = color
        s.marker.format.line.width = Pt(1.5)
    if line:
        s.format.line.color.rgb = color
        s.format.line.width = Pt(width)
        if dash:
            s.format.line.dash_style = dash
    else:
        s.format.line.fill.background()
    s.smooth = False


def legend(chart, pos=XL_LEGEND_POSITION.TOP, size=12):
    chart.has_legend = True
    chart.legend.position = pos
    chart.legend.include_in_layout = False
    chart.legend.font.size = Pt(size)
    chart.legend.font.name = BODY
    chart.legend.font.color.rgb = INK


xn = data["x_needed"]
dur = data["durations"]
trend = data["x_trend"]
Ps = sorted({r["P"] for r in xn})
pct = lambda v: f"{100 * v:g}%"


def mean_x(p):
    return mean(r["X"] for r in xn if r["P"] == p and r["X"] is not None)


def grid_x(p):
    return max(r["X_grid"] for r in xn if r["P"] == p)


# ----------------------------------------------------------------------------------- slide 1
s = prs.slides.add_slide(TITLE_ONLY)
title(s, "Model set-up: a 10 km × 10 km patch landscape",
      "Occupied and release patches are drawn at random; adults move between neighbouring patches")
IMG_W = 11.6
IMG_H = IMG_W * 1075 / 3075
IMG_X = (13.333 - IMG_W) / 2
pic = s.shapes.add_picture(landscape_png, Inches(IMG_X), Inches(1.6), Inches(IMG_W), Inches(IMG_H))
pic.name = "Landscape panels"
panel_w = 0.3017 * IMG_W
cap_y = 1.6 + IMG_H + 0.12
caps = [
    ("Landscape", [[("101 × 101 grid of ~100 m patches. Each day, adults can move to one of the "
                     "8 neighbouring patches (zoom).", {})]]),
    ("Occupied patches: P%", [[("A random P% of patches have breeding habitat; the rest are empty. "
                                "Example: P = 20%.", {})],
                              [("■ ", {"color": HIGH}), ("high  ", {}),
                               ("■ ", {"color": LOW}), ("low  ", {}),
                               ("■ ", {"color": EMPTY}), ("empty", {})]]),
    ("Release patches: X%", [[("A random X% of all patches, occupied or not, receive infected "
                               "males. Example: X = 2% (204 patches).", {})],
                             [("● ", {"color": REL}), ("occupied (47)   ", {}),
                              ("○ ", {"color": REL}), ("empty (157)", {})]]),
]
for i, (head, body) in enumerate(caps):
    x = IMG_X + (0.01 + i * 1.08 * 0.3017) * IMG_W
    badge(s, x, cap_y, str(i + 1), d=0.38, size=13)
    text(s, x + 0.5, cap_y + 0.02, panel_w - 0.5, 0.4, [[(head, {"bold": True})]], size=15,
         name=f"Step {i + 1} heading")
    text(s, x, cap_y + 0.48, panel_w, 1.0, body, size=13, color=MUTED, space_after=3,
         name=f"Step {i + 1} text")
s.notes_slide.notes_text_frame.text = (
    "The landscape is a 101 × 101 grid of patches covering 10 km × 10 km, so each patch is about "
    "100 m across. Adult mosquitoes move to one of the 8 neighbouring patches with a fixed daily "
    "probability.\n"
    "Step 2: a random P% of patches are occupied, i.e. have breeding habitat, split high:low quality "
    "about 1:4 as in the original patch probabilities (0.9 and 0.45). Only occupied patches start "
    "with adults; the rest are empty.\n"
    "Step 3: release patches are a random X% of all patches, chosen independently of occupancy, so "
    "at low P most released males start in empty patches. The example shown is one model landscape "
    "with P = 20% and X = 2%.")

# ----------------------------------------------------------------------------------- slide 2
s = prs.slides.add_slide(TITLE_ONLY)
title(s, "Analysis: coverage needed for ≥90% suppression",
      "For each occupancy P: the share of patches X needing releases, and how long suppression lasts")
steps = [
    ("Vary occupancy P", "10, 20, 25, 50, 75 and 100% of patches. At P = 5% the population dies "
                         "out without releases."),
    ("Vary release coverage X", "12 levels from 0.25% to 50% of all patches; 3 random landscapes "
                                "(seeds) for every P and X."),
    ("Measure suppression daily", "1 − adult females with releases ÷ adult females in the "
                                  "no-release control on the same landscape."),
    ("Read off X and duration", "X: lowest coverage whose peak suppression reaches 90%. Duration: "
                                "days at ≥90%, from runs to day 600."),
]
y = 1.75
for i, (h, b) in enumerate(steps):
    badge(s, 0.6, y + 0.02, str(i + 1))
    text(s, 1.2, y, 5.3, 0.35, [[(h, {"bold": True})]], size=16, name=f"Design {i + 1} heading")
    text(s, 1.2, y + 0.38, 5.3, 0.75, [b], size=14, color=MUTED, name=f"Design {i + 1} text")
    y += 1.27

# Release schedule card
CX, CY, CW, CH = 7.0, 1.75, 5.73, 3.3
box(s, CX, CY, CW, CH, TINT, name="Schedule card")
text(s, CX + 0.3, CY + 0.2, CW - 0.6, 0.35, [[("Release schedule", {"bold": True})]], size=16)
# timeline: day 0 .. 300 across the card
TL_X0, TL_X1, TL_Y = CX + 0.45, CX + CW - 0.45, CY + 1.7
day_x = lambda d: TL_X0 + (TL_X1 - TL_X0) * d / 300
ln = s.shapes.add_connector(MSO_CONNECTOR.STRAIGHT, Inches(TL_X0), Inches(TL_Y), Inches(TL_X1), Inches(TL_Y))
ln.line.color.rgb = MUTED
ln.line.width = Pt(1.5)
for d in (0, 100, 200, 300):
    tick = s.shapes.add_connector(MSO_CONNECTOR.STRAIGHT, Inches(day_x(d)), Inches(TL_Y),
                                  Inches(day_x(d)), Inches(TL_Y + 0.1))
    tick.line.color.rgb = MUTED
    tick.line.width = Pt(1)
    text(s, day_x(d) - 0.4, TL_Y + 0.13, 0.8, 0.3, [f"day {d}"], size=12, color=MUTED,
         align=PP_ALIGN.CENTER)
for k in range(6):
    d = 100 + 7 * k
    m = box(s, day_x(d) - 0.035, TL_Y - 0.42, 0.07, 0.42, REL, shape=MSO_SHAPE.RECTANGLE,
            name=f"Release day {d}")
text(s, day_x(100) - 0.05, TL_Y - 0.78, 3.6, 0.3,
     [[("6 weekly releases, days 100–135", {"bold": True, "color": REL_DARK})]], size=13)
text(s, CX + 0.3, CY + 0.55, CW - 0.6, 0.3,
     ["Day 0: one adult female and male per occupied patch"], size=12, color=MUTED)
stats = [("500", "infected males per release patch, each week"),
         ("3,000", "males per release patch in total")]
for i, (big, small) in enumerate(stats):
    sx = CX + 0.3 + i * 2.65
    text(s, sx, CY + 2.2, 2.5, 0.5, [[(big, {"bold": True, "font": HEAD})]], size=28, color=INK)
    text(s, sx, CY + 2.7, 2.5, 0.5, [small], size=12, color=MUTED)

# Other schedules card
OY = CY + CH + 0.3
box(s, CX, OY, CW, 6.95 - OY, WHITE, line=GRID, name="Other schedules card")
text(s, CX + 0.3, OY + 0.15, CW - 0.6, 0.35, [[("Other schedules tested (P = 20–100%)",
                                                 {"bold": True})]], size=14)
text(s, CX + 0.3, OY + 0.5, CW - 0.6, 6.95 - OY - 0.6, [
    [("1,000 males per release: ", {"bold": True, "color": INK}),
     ("0.6–0.7× the patches of 500, but more males in total.", {})],
    [("Releases from day 400 (settled population): ", {"bold": True, "color": INK}),
     ("about 2× the patches of day 100 (both at 1,000 males).", {})],
], size=13, color=MUTED, space_after=4)
s.notes_slide.notes_text_frame.text = (
    "Each scenario combines an occupancy P with a release coverage X. X is a share of all 10,201 "
    "patches, not of occupied ones. Every combination is run on 3 random landscapes, and each "
    "landscape also has a no-release control run, so suppression compares like with like.\n"
    "Releases: 500 infected males per release patch, weekly for 6 weeks from day 100 (days 100, "
    "107, ..., 135). Suppression comes from cytoplasmic incompatibility: 99% of matings between "
    "infected males and uninfected females produce no offspring.\n"
    "Populations are still growing at day 100. Releasing into the settled population at day 400 "
    "needs roughly twice the coverage. With 1,000 males per release, fewer patches are needed, but "
    "spreading 500 males over more patches uses fewer males in total.")

# ----------------------------------------------------------------------------------- slide 3
s = prs.slides.add_slide(TITLE_ONLY)
title(s, "Coverage needed rises steeply with occupancy",
      "Release coverage X giving ≥90% peak suppression of adult females (500 males weekly from day 100)")
cd = XyChartData()
declining = [r for r in xn if r["P"] == min(Ps) and r["X"] is not None]
others = [r for r in xn if r["P"] != min(Ps) and r["X"] is not None]
# Series in order of decreasing length: LibreOffice drops a scatter series followed by a longer one.
st = cd.add_series("Quadratic trend (fitted to P ≥ 20%)")
q0, q1, q2 = trend["quad"]
for k in range(0, 101):
    p = 0.15 + (1.02 - 0.15) * k / 100
    st.add_data_point(100 * p, 100 * (q0 + q1 * p + q2 * p * p))
se = cd.add_series("One landscape (seed)")
for r in others:
    se.add_data_point(100 * r["P"], 100 * r["X"])
sd = cd.add_series("P = 10%: declining without releases")
for r in declining:
    sd.add_data_point(100 * r["P"], 100 * r["X"])
gf = s.shapes.add_chart(XL_CHART_TYPE.XY_SCATTER, Inches(0.5), Inches(1.65), Inches(8.3), Inches(5.4), cd)
gf.name = "X vs P chart"
ch = gf.chart
ch.font.name = BODY
style_series(ch.series[0], REL, None, line=True, width=2.25)
style_series(ch.series[1], INK, XL_MARKER_STYLE.CIRCLE, 9)
style_series(ch.series[2], REL, XL_MARKER_STYLE.DIAMOND, 10)
style_axis(ch.category_axis, "Occupied patches, P (% of all patches)", 0, 105, 20, '0"%"')
style_axis(ch.value_axis, "Release patches needed, X (% of all patches)", 0, 16, 4, '0"%"')
legend(ch)
# Commentary
rows = [("P", "X needed", "Patches")]
for p in Ps:
    x = mean_x(p)
    rows.append((f"{100 * p:g}%", f"{100 * x:.1f}%", f"{round(x * 10201):,}"))
tx, ty = 9.25, 1.75
text(s, tx, ty, 3.5, 0.35, [[("Mean of 3 landscapes", {"bold": True})]], size=15)
tbl = s.shapes.add_table(len(rows), 3, Inches(tx), Inches(ty + 0.45), Inches(3.5),
                         Inches(0.36 * len(rows))).table
tbl.columns[0].width, tbl.columns[1].width, tbl.columns[2].width = Inches(0.9), Inches(1.3), Inches(1.3)
for i, row in enumerate(rows):
    for j, v in enumerate(row):
        c = tbl.cell(i, j)
        c.fill.solid()
        c.fill.fore_color.rgb = INK if i == 0 else (TINT if i % 2 else WHITE)
        c.margin_left = c.margin_right = Inches(0.08)
        c.margin_top = c.margin_bottom = Inches(0.03)
        p = c.text_frame.paragraphs[0]
        p.alignment = PP_ALIGN.LEFT if j == 0 else PP_ALIGN.RIGHT
        r = p.add_run()
        r.text = v
        r.font.size, r.font.name = Pt(13), BODY
        r.font.bold = i == 0
        r.font.color.rgb = WHITE if i == 0 else INK
ny = ty + 0.45 + 0.36 * len(rows) + 0.3
text(s, tx, ny, 3.5, 2.0, [
    [("From 50% to 100% occupancy the coverage needed rises about ", {}),
     (f"{mean_x(1.0) / mean_x(0.5):.0f}×", {"bold": True, "color": INK}), (".", {})],
    "Points are interpolated between the 12 tested X levels.",
], size=13, color=MUTED, space_after=6)
s.notes_slide.notes_text_frame.text = (
    "Each point is one random landscape: the release coverage X at which peak suppression of adult "
    "females reaches 90%, interpolated linearly between the tested X levels. The line is a "
    f"least-squares quadratic fitted to the P ≥ 20% points (R² = {trend['r2_quad']:.3f}); a "
    f"power law fits less well (X ∝ P^{trend['b']:.2f}).\n"
    "At P = 10% the no-release population itself declines, from about 170 females on day 50 to "
    "about 30 on day 300, so releases there speed up a decline already under way.\n"
    "Patches column: X × 10,201 patches.")

# ----------------------------------------------------------------------------------- slide 4
s = prs.slides.add_slide(TITLE_ONLY)
title(s, "Suppression lasts longer in sparse landscapes",
      "Days with ≥90% suppression of adult females, at the coverage X each landscape needs")
cd = XyChartData()
dec = [r for r in dur if r["P"] == min(Ps)]
done = [r for r in dur if r["P"] != min(Ps) and not r["still_at_end"]]
cens = [r for r in dur if r["P"] != min(Ps) and r["still_at_end"]]
# Series in order of decreasing length (see slide 3).
d1 = cd.add_series("One landscape (seed)")
for r in done:
    d1.add_data_point(100 * r["P"], r["days"])
d3 = cd.add_series("Mean of 3 landscapes")
for p in Ps:
    if p == min(Ps):
        continue
    d3.add_data_point(100 * p, mean(r["days"] for r in dur if r["P"] == p))
d2 = cd.add_series("P = 10%: declining without releases")
for r in dec:
    d2.add_data_point(100 * r["P"], r["days"])
d1b = cd.add_series("Still ≥90% at day 600 (lower bound)")
for r in cens:
    d1b.add_data_point(100 * r["P"], r["days"])
gf = s.shapes.add_chart(XL_CHART_TYPE.XY_SCATTER, Inches(0.5), Inches(1.65), Inches(8.3), Inches(5.4), cd)
gf.name = "Duration vs P chart"
ch = gf.chart
ch.font.name = BODY
style_series(ch.series[0], INK, XL_MARKER_STYLE.CIRCLE, 9)
style_series(ch.series[1], REL, None, line=True, width=2.25)
style_series(ch.series[2], REL, XL_MARKER_STYLE.DIAMOND, 10)
style_series(ch.series[3], INK, XL_MARKER_STYLE.TRIANGLE, 11)
max_days = max(r["days"] for r in dur)
style_axis(ch.category_axis, "Occupied patches, P (% of all patches)", 0, 105, 20, '0"%"')
style_axis(ch.value_axis, "Days at ≥90% suppression", 0, 100 * math.ceil(max_days / 100), 100)
legend(ch)
rows = [("P", "X used", "Days ≥90%")]
for p in Ps:
    ds = [r["days"] for r in dur if r["P"] == p]
    xs = sorted({r["X"] for r in dur if r["P"] == p})
    rows.append((f"{100 * p:g}%", " / ".join(pct(x) for x in xs), f"{min(ds)}–{max(ds)}"
                 if min(ds) != max(ds) else f"{ds[0]}"))
text(s, tx, ty, 3.5, 0.35, [[("By occupancy (3 landscapes)", {"bold": True})]], size=15)
tbl = s.shapes.add_table(len(rows), 3, Inches(tx), Inches(ty + 0.45), Inches(3.5),
                         Inches(0.36 * len(rows))).table
tbl.columns[0].width, tbl.columns[1].width, tbl.columns[2].width = Inches(0.9), Inches(1.3), Inches(1.3)
for i, row in enumerate(rows):
    for j, v in enumerate(row):
        c = tbl.cell(i, j)
        c.fill.solid()
        c.fill.fore_color.rgb = INK if i == 0 else (TINT if i % 2 else WHITE)
        c.margin_left = c.margin_right = Inches(0.08)
        c.margin_top = c.margin_bottom = Inches(0.03)
        p_ = c.text_frame.paragraphs[0]
        p_.alignment = PP_ALIGN.LEFT if j == 0 else PP_ALIGN.RIGHT
        r = p_.add_run()
        r.text = v
        r.font.size, r.font.name = Pt(13), BODY
        r.font.bold = i == 0
        r.font.color.rgb = WHITE if i == 0 else INK
text(s, tx, ny, 3.5, 2.0, [
    "X used: lowest tested coverage reaching 90% in that landscape.",
    "Mean line excludes P = 10%, whose control population declines towards extinction.",
], size=13, color=MUTED, space_after=6)
s.notes_slide.notes_text_frame.text = (
    "Duration is the number of days on which adult females are at least 90% below the no-release "
    "control on the same landscape. Runs here go to day 600, so recovery after the last release "
    "(day 135) is seen in full.\n"
    "Each landscape uses the lowest of the 12 tested X levels that reaches 90% peak suppression "
    "for that landscape, so the release effort differs between P values (see table).\n"
    "One P = 20% landscape is still at ≥90% on day 600, so its 464 days is a lower bound ("
    "triangle), and the P = 20% mean is too.\n"
    "At P = 10% the no-release population declines to about 10–20 adult females by day 600. In "
    "one landscape the released population dies out, and in another it stays ≥90% below the "
    "control to day 600; the third holds 90% for 50 days.")

# ----------------------------------------------------------------------------------- slide 5
s = prs.slides.add_slide(TITLE_ONLY)
title(s, "Example trajectories: area-wide adult females",
      "One landscape (seed 1) per occupancy; 500 males per release patch weekly on days 100–135")
panel_P = ["0.2", "0.5", "0.75", "1.0"]
shades = [REL_LIGHT, REL, REL_DARK]
pw, phh = 6.0, 2.72
for i, P in enumerate(panel_P):
    runs = data["panels"][P]
    xs = sorted((float(x) for x in runs), key=float)
    col, row = i % 2, i // 2
    x0, y0 = 0.6 + col * (pw + 0.3), 1.65 + row * (phh + 0.1)
    cd = XyChartData()
    for x in xs:
        key = next(k for k in runs if float(k) == x)
        name = "No releases" if x == 0 else f"X = {pct(x)}"
        ser = cd.add_series(name)
        for d, f in zip(runs[key]["days"], runs[key]["females"]):
            ser.add_data_point(d, f / 1000)
    gf = s.shapes.add_chart(XL_CHART_TYPE.XY_SCATTER_LINES_NO_MARKERS, Inches(x0), Inches(y0),
                            Inches(pw), Inches(phh), cd)
    gf.name = f"Trajectory P={float(P):g}"
    ch = gf.chart
    ch.font.name = BODY
    ch.has_title = True
    ch.chart_title.text_frame.text = f"P = {100 * float(P):g}% occupied"
    for r in ch.chart_title.text_frame.paragraphs[0].runs:
        r.font.size, r.font.bold, r.font.name, r.font.color.rgb = Pt(14), True, BODY, INK
    for k, ser in enumerate(ch.series):
        if k == 0:
            style_series(ser, MUTED, None, line=True, width=2)
        else:
            style_series(ser, shades[k - 1], None, line=True, width=2)
    ymax = max(f for v in runs.values() for f in v["females"]) / 1000
    mag = 10 ** math.floor(math.log10(ymax))
    step = next(m * mag for m in (0.5, 1, 2, 2.5, 5, 10) if ymax / (m * mag) <= 5)
    style_axis(ch.category_axis, "Day", 0, 600, 100)
    style_axis(ch.value_axis, "Females (000s)", 0, step * math.ceil(ymax / step), step,
               "0" if step >= 1 else "0.0")
    for ax in (ch.category_axis, ch.value_axis):
        ax.tick_labels.font.size = Pt(11)
        for r in ax.axis_title.text_frame.paragraphs[0].runs:
            r.font.size = Pt(11)
    legend(ch, XL_LEGEND_POSITION.RIGHT, 11)
s.notes_slide.notes_text_frame.text = (
    "Total adult females (uninfected plus infected) across the 10,201 patches, in thousands, for "
    "one landscape at each occupancy. Grey: no releases. Orange shades: release coverage X below, "
    "near and above the level needed for 90% suppression.\n"
    "Releases are on days 100–135. At day 100 every population is still growing towards its "
    "settled size. At high occupancy suppression is deepest around day 150, about 7 weeks after "
    "the first release, and the population recovers within a few months. At P = 20% it is "
    "deepest around day 200 and recovery takes much longer.")

prs.save(out)
print("saved", out)
