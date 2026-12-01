"""Manuscript figures. One layout pixel prints at 0.5 pt, so 16 px fonts print at 8 pt and 960 px at 169 mm.
Colour = meaning in every figure: antigen 8-mers shared with >= 2 genes red, >= 1 gene orange, paralogues without a
shared 8-mer blue, reversed-antigen decoy purple, target mRNA (positive control) green.
Figure 1: study flow. Figure 2: primary test. Figure 3: western blot. Figure 4: dose response. Figure 5: examples.
Figure 6: catalogue.
Every number is read from results/. Writes figures/figure<k>.{pdf,png}."""
import csv
import math
import os
import re

import plotly.graph_objects as go
import plotly.io as pio
from plotly.subplots import make_subplots

pio.kaleido.scope.mathjax = None
HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
C = pio.templates["plotly_white"].layout.colorway
FS = 16
INK, TGREY, GREY, DIV = "#2A3F5F", "#5A6478", "#8C96A8", "#DCE1EA"
GE2, GE1, PAR, DEC, CTRL = C[1], C[4], C[0], C[3], C[2]
STAIN, STAIN_L, TISSUE, NUC = "#8B5A2B", "#E9D3BC", "#F6ECF5", "#9FA8DA"
SETS = [("shared_ge2", "≥ 2 shared 8-mers", GE2), ("shared_ge1", "≥ 1 shared 8-mer", GE1),
        ("paralog_no_shared", "Paralogues, no shared 8-mer", PAR), ("reversed_antigen", "Reversed antigen (decoy)", DEC)]


def rgba(h, a):
    return f"rgba({int(h[1:3], 16)},{int(h[3:5], 16)},{int(h[5:7], 16)},{a})"


def read(name):
    with open(os.path.join(RES, name)) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def save(fig, k, w, h, margin):
    fig.update_layout(template="plotly_white", width=w, height=h, font=dict(size=FS, color=INK), margin=margin)
    fig.update_annotations(font_size=FS)
    fig.update_xaxes(showgrid=False, zeroline=False)
    fig.update_yaxes(showgrid=False, zeroline=False)
    if k != 1:
        fig.update_xaxes(showline=True, linecolor=INK, linewidth=1.2, ticks="outside", tickcolor=INK, ticklen=5)
    fig.write_image(os.path.join(HERE, f"figure{k}.pdf"))
    fig.write_image(os.path.join(HERE, f"figure{k}.png"), scale=600 / 144)


# ------------------------------------------------------------------ numbers
desc = {r["measure"]: int(r["value"]) for r in read("descriptives.tsv")}
klog = open(os.path.join(RES, "kmers_k8.log")).read()
m = re.search(r"antigen: (\d+) antibodies, (\d+) with a shared 8-mer", klog)
n_ab, n_shared = int(m.group(1)), int(m.group(2))
tlog = open(os.path.join(RES, "test.log")).read()
n_disc = int(re.search(r"discovery: (\d+) antibodies", tlog).group(1))
n_conf = int(re.search(r"confirmation: (\d+) antibodies", tlog).group(1))
cat = read("catalogue.tsv")
cat_ab = len({r["antibody"] for r in cat})
lay = read("layers.tsv")
n_wb = max(int(r["n_antibodies"]) for r in lay if r["layer"].startswith("wb_"))

# ------------------------------------------------------------------ Figure 1: study flow
W_, H_ = 960, 560
fig = go.Figure()
fig.update_xaxes(range=[0, W_], visible=False)
fig.update_yaxes(range=[H_, 0], visible=False)


def text(x, y, t, size=FS, bold=False, col=INK, anchor="center"):
    fig.add_annotation(x=x, y=y, text=f"<b>{t}</b>" if bold else t, showarrow=False, xanchor=anchor, yanchor="middle",
                       font=dict(size=size, color=col))


def line(x0, y0, x1, y1, col, width=2, dash=None):
    fig.add_shape(type="line", x0=x0, y0=y0, x1=x1, y1=y1, line=dict(color=col, width=width, dash=dash))


def rect(x0, y0, x1, y1, fill, line_col=None, width=0):
    fig.add_shape(type="rect", x0=x0, x1=x1, y0=y0, y1=y1, fillcolor=fill, line=dict(color=line_col or fill, width=width))


def circle(x, y, r, line_col, fill=None, width=2):
    fig.add_shape(type="circle", x0=x - r, x1=x + r, y0=y - r, y1=y + r, line=dict(color=line_col, width=width),
                  fillcolor=fill or "rgba(0,0,0,0)")


def path(d, col, width=2, fill=None):
    fig.add_shape(type="path", path=d, line=dict(color=col, width=width), fillcolor=fill or "rgba(0,0,0,0)")


def chevron(x, y):
    path(f"M{x},{y - 15} L{x + 18},{y} L{x},{y + 15}", GREY, 3)


def antibody(cx, cy, s, col):
    """IgG: two arms and a stem, each a thick rounded stroke, with paler light chains."""
    w = 7 * s
    for (x0, y0, x1, y1) in ((0, 0, 0, 26), (0, 0, -16, -18), (0, 0, 16, -18)):
        fig.add_shape(type="line", x0=cx + x0 * s, y0=cy + y0 * s, x1=cx + x1 * s, y1=cy + y1 * s,
                      line=dict(color=col, width=w))
    for sx in (-1, 1):
        fig.add_shape(type="line", x0=cx + sx * 9 * s, y0=cy - 2 * s, x1=cx + sx * 21 * s, y1=cy - 15 * s,
                      line=dict(color=rgba(col, 0.45), width=w * 0.8))


def tissue(x0, y0, w, h, stained):
    """Tissue section: pale field with nuclei, stained cells brown."""
    fig.add_shape(type="rect", x0=x0, x1=x0 + w, y0=y0, y1=y0 + h, fillcolor=TISSUE, line=dict(color="#D7C4D6", width=1.5))
    k = 0
    for j in range(3):
        for i in range(4):
            cx, cy = x0 + 12 + i * (w - 24) / 3 + (6 if j % 2 else 0), y0 + 11 + j * (h - 22) / 2
            st = k in stained
            circle(cx, cy, 8, STAIN if st else "#C9B6C8", STAIN_L if not st else rgba(STAIN, 0.75), 1)
            circle(cx, cy, 3, NUC, NUC, 0)
            k += 1


def blot(x0, y0, bands):
    """Western blot strip: lanes with bands (y offset, colour)."""
    rect(x0, y0, x0 + 70, y0 + 64, "#F3F4F7", "#C8CEDA", 1)
    for li in range(3):
        lx = x0 + 8 + li * 21
        for dy, col in bands[li]:
            rect(lx, y0 + dy, lx + 15, y0 + dy + 5, col)


# column 1: antibodies
text(12, 22, "HPA antibodies", 18, True, anchor="left")
antibody(52, 88, 1.15, PAR)
rect(28, 128, 76, 137, GE2)  # antigen fragment
text(52, 150, "antigen", 13, col=TGREY)
text(100, 66, f"{n_ab:,} antibodies", FS, True, anchor="left")
text(100, 90, "raised against", col=TGREY, anchor="left")
text(100, 112, "PrEST fragments", col=TGREY, anchor="left")
line(20, 172, 300, 172, DIV, 1.5)
tissue(24, 192, 66, 52, {1, 6, 9})
text(100, 205, f"{desc['hpa_antibodies_with_tissue_staining']:,} with raw", FS, True, anchor="left")
text(100, 229, f"staining in {desc['ihc_tissues_matched_to_rna_excluding_placenta']} tissues", FS, True, anchor="left")
text(100, 253, "before gene-level curation", col=TGREY, anchor="left")
line(20, 280, 300, 280, DIV, 1.5)
text(160, 312, "Target mRNA absent", FS, True)
text(160, 336, "nTPM < 0.5 in the tissue", col=TGREY)
text(160, 378, "Discovery set", FS, True, CTRL)
text(160, 400, f"odd chromosomes and X, {n_disc:,}", col=TGREY)
text(160, 432, "Confirmation set", FS, True, GE2)
text(160, 454, f"even chromosomes, {n_conf:,}", col=TGREY)

# column 2: shared 8-mers
chevron(318, 300)
text(345, 22, "Shared antigen 8-mers", 18, True, anchor="left")
ax0, ay = 360, 70
rect(ax0, ay, ax0 + 150, ay + 14, rgba(PAR, 0.35))
text(ax0 + 160, ay + 7, "antigen", 14, col=TGREY, anchor="left")
for x in (ax0 + 30, ax0 + 96):
    rect(x, ay, x + 22, ay + 14, GE2)
oy = ay + 58
rect(ax0 - 25, oy, ax0 + 185, oy + 14, "#E4E7EE")
text(ax0 + 195, oy + 7, "other protein", 14, col=TGREY, anchor="left")
for x, xo in ((ax0 + 30, ax0 + 5), (ax0 + 96, ax0 + 140)):
    rect(xo, oy, xo + 22, oy + 14, GE2)
    line(x + 11, ay + 16, xo + 11, oy - 2, GE2, 1.5, "dot")
text(490, 175, f"{n_shared:,} antibodies share an 8-mer", FS, True)
text(490, 199, "with a protein of another gene", col=TGREY)
line(335, 226, 645, 226, DIV, 1.5)
text(345, 252, "Off-target gene sets", FS, True, anchor="left")
for i, (_, lab, col) in enumerate(SETS):
    y = 282 + 28 * i
    rect(350, y - 8, 366, y + 8, col)
    text(378, y, lab, anchor="left")
line(335, 404, 645, 404, DIV, 1.5)
text(490, 432, "Exposure of a tissue", FS, True)
text(490, 456, "highest nTPM of the set: ≥ 10 vs < 1", col=TGREY)

# column 3: analyses
chevron(658, 300)
text(690, 22, "Analyses", 18, True, anchor="left")
tissue(690, 50, 66, 52, {0, 5, 7})
text(770, 62, "Tissue staining", FS, True, anchor="left")
text(770, 86, "where an off-target", col=TGREY, anchor="left")
text(770, 108, "is expressed", col=TGREY, anchor="left")
line(690, 140, 955, 140, DIV, 1.5)
blot(688, 160, [[(14, INK), (40, GE2)], [(14, INK)], [(30, GE2)]])
text(770, 172, "Western blot", FS, True, anchor="left")
text(770, 196, "additional bands or", col=TGREY, anchor="left")
text(770, 218, "a band of wrong size", col=TGREY, anchor="left")
line(690, 248, 955, 248, DIV, 1.5)
for i, col in enumerate((GE2, GE2, GE1, GE2)):
    y = 272 + 16 * i
    rect(692, y, 702, y + 10, col)
    rect(708, y + 2, 708 + (52 - 9 * i), y + 8, DIV)
text(770, 282, "Catalogue", FS, True, anchor="left")
text(770, 306, "off-target proteins", col=TGREY, anchor="left")
text(770, 328, "and expected tissues", col=TGREY, anchor="left")
text(770, 352, f"{cat_ab:,} antibodies", anchor="left")
line(690, 384, 955, 384, DIV, 1.5)
text(822, 412, "Controls", FS, True)
text(822, 436, "target mRNA, paralogues,", col=TGREY)
text(822, 458, "reversed antigen, permutation", col=TGREY)

line(10, 500, 950, 500, DIV, 1.5)
text(480, 530, "Mantel-Haenszel odds ratio within antibodies, criterion fixed before the confirmation set was analysed",
     FS, True)
fig.update_layout(showlegend=False, plot_bgcolor="white")
save(fig, 1, W_ + 4, H_ + 4, dict(l=2, r=2, t=2, b=2))

# ------------------------------------------------------------------ forest helper
LOGX = dict(type="log", range=[math.log10(0.25), math.log10(30)], tickvals=[0.3, 1, 3, 10, 30],
            ticktext=["0.3", "1", "3", "10", "30"], zeroline=False)


def forest(fig, r, c, items, legend=False):
    """items: (y, colour, OR, lo, hi, null_hi, filled)."""
    for y, col, o, lo, hi, nh, filled in items:
        if o is None or not math.isfinite(o) or o <= 0:
            continue
        fig.add_trace(go.Scatter(x=[max(lo, 0.26), min(hi, 29.5)], y=[y, y], mode="lines", line=dict(color=col, width=2.5),
                                 showlegend=False, hoverinfo="skip"), r, c)
        fig.add_trace(go.Scatter(x=[o], y=[y], mode="markers", showlegend=False, hoverinfo="skip",
                                 marker=dict(symbol="diamond", size=13, color=col if filled else "white",
                                             line=dict(color=col, width=2.5))), r, c)
        if nh is not None:
            fig.add_trace(go.Scatter(x=[nh], y=[y], mode="markers", showlegend=False, hoverinfo="skip",
                                     marker=dict(symbol="line-ns-open", size=18, color="#555555", line=dict(color="#555555", width=2.5))), r, c)
    fig.add_vline(x=1, line=dict(color="grey", dash="dot", width=1), row=r, col=c)
    fig.update_xaxes(**LOGX, title_text="Odds ratio", row=r, col=c)


def null_legend(fig, y=-0.3):
    fig.add_trace(go.Scatter(x=[None], y=[None], mode="markers", name="Odds ratio and 95% CI",
                             marker=dict(symbol="diamond", size=12, color=INK)))
    fig.add_trace(go.Scatter(x=[None], y=[None], mode="markers", name="97.5th percentile of permutation null",
                             marker=dict(symbol="line-ns-open", size=16, color="#555555", line=dict(color="#555555", width=2.5))))
    fig.update_layout(showlegend=True, legend=dict(orientation="h", x=0.5, xanchor="center", y=y))


# ------------------------------------------------------------------ Figure 2: primary test
prim = read("primary.tsv")
fig = make_subplots(1, 3, shared_yaxes=False, horizontal_spacing=0.05,
                    subplot_titles=["<b>a</b>  Discovery set", "<b>b</b>  Confirmation set", "<b>c</b>  Confirmation set, sensitivity"])
ylab = [s[1] for s in SETS] + ["Target mRNA (control)"]
for j, split in enumerate(["discovery", "confirmation"], 1):
    R = {r["set"]: r for r in prim if r["split"] == split}
    items = [(i, col, num(R[k]["OR"]), num(R[k]["ci_lo"]), num(R[k]["ci_hi"]), num(R[k]["null_hi"]), True)
             for i, (k, _, col) in enumerate(SETS)]
    t = R["target_mrna"]
    items.append((4.4, CTRL, num(t["OR"]), num(t["ci_lo"]), num(t["ci_hi"]), None, True))
    forest(fig, 1, j, items)
    fig.update_yaxes(range=[5.0, -0.6], tickvals=[0, 1, 2, 3, 4.4],
                     ticktext=ylab, showticklabels=(j == 1), row=1, col=j)
    for y, n in [(i, R[k]["n_antibodies"]) for i, (k, _, _) in enumerate(SETS)] + [(4.4, t["n_antibodies"])]:
        fig.add_annotation(x=math.log10(28), y=y, text=f"n = {int(n):,}", showarrow=False, xanchor="right", yanchor="bottom",
                           yshift=4, font=dict(color=TGREY, size=13), row=1, col=j)
sens = [("primary.tsv", "8-mers"), ("sens_k7.tsv", "7-mers"), ("sens_k9.tsv", "9-mers"), ("sens_no_testis.tsv", "Without testis")]
items = []
for i, (f, _) in enumerate(sens):
    R = {r["set"]: r for r in read(f) if r["split"] == "confirmation"}
    for d, (k, col) in ((-0.17, ("shared_ge2", GE2)), (0.17, ("paralog_no_shared", PAR))):
        items.append((i + d, col, num(R[k]["OR"]), num(R[k]["ci_lo"]), num(R[k]["ci_hi"]), num(R[k]["null_hi"]), True))
forest(fig, 1, 3, items)
fig.update_yaxes(range=[3.6, -0.6], tickvals=list(range(4)), ticktext=[s[1] for s in sens], side="right", row=1, col=3)
null_legend(fig, -0.22)
save(fig, 2, 1060, 470, dict(l=240, r=130, t=50, b=120))

# ------------------------------------------------------------------ Figure 3: western blot
L = {(r["layer"], r["set"]): r for r in lay}
fig = make_subplots(1, 2, horizontal_spacing=0.06, subplot_titles=["<b>a</b>  Additional bands", "<b>b</b>  Single band of wrong size"])
for j, (ld, ls) in enumerate([("wb_extra_band", "wb_extra_band_similar_mass"), ("wb_wrong_size", "wb_wrong_size_similar_mass")], 1):
    items = []
    for i, (k, _, col) in enumerate(SETS):
        for d, ln, filled in ((-0.17, ld, True), (0.17, ls, False)):
            r = L[(ln, k)]
            items.append((i + d, col, num(r["OR"]), num(r["ci_lo"]), num(r["ci_hi"]), num(r["null_hi"]), filled))
    forest(fig, 1, j, items)
    fig.update_yaxes(range=[3.6, -0.6], tickvals=list(range(4)), ticktext=[s[1] for s in SETS], showticklabels=(j == 1), row=1, col=j)
fig.add_trace(go.Scatter(x=[None], y=[None], mode="markers", name="Off-target mass differs > 20%",
                         marker=dict(symbol="diamond", size=12, color=INK)))
fig.add_trace(go.Scatter(x=[None], y=[None], mode="markers", name="Similar mass (internal control)",
                         marker=dict(symbol="diamond", size=12, color="white", line=dict(color=INK, width=2.5))))
fig.add_trace(go.Scatter(x=[None], y=[None], mode="markers", name="97.5th percentile of permutation null",
                         marker=dict(symbol="line-ns-open", size=16, color="#555555", line=dict(color="#555555", width=2.5))))
fig.update_layout(showlegend=True, legend=dict(orientation="h", x=0.5, xanchor="center", y=-0.25))
save(fig, 3, 960, 440, dict(l=230, r=20, t=50, b=120))

# ------------------------------------------------------------------ Figure 6: catalogue
cs = {r["measure"]: int(r["value"]) for r in read("catalogue_summary.tsv")}
cd = {r["measure"]: int(r["value"]) for r in read("catalogue_summary_decoy.tsv")}
meas = [("antibodies_with_offtarget_expressed_where_target_absent", "Antibodies with an off-target<br>expressed where target absent"),
        ("antibodies_raw_positive_in_such_tissue", "Antibodies positive in<br>such a tissue"),
        ("of_which_coincide_with_offtarget_explained_raw_positive", "Curated calls without target<br>mRNA at such a tissue")]
fig = make_subplots(1, 2, horizontal_spacing=0.12, column_widths=[0.52, 0.48],
                    subplot_titles=["<b>a</b>  Antigen against reversed antigen", "<b>b</b>  Catalogued antibodies by reliability"])
labs = [l for _, l in meas]
fig.add_trace(go.Bar(y=labs, x=[cs[k] for k, _ in meas], orientation="h", name="Antigen 8-mers", marker_color=GE2,
                     text=[f"{cs[k]:,}" for k, _ in meas], textposition="outside", cliponaxis=False), 1, 1)
fig.add_trace(go.Bar(y=labs, x=[cd[k] for k, _ in meas], orientation="h", name="Reversed antigen 8-mers (chance)",
                     marker=dict(color="white", line=dict(color=DEC, width=2.5)), text=[f"{cd[k]:,}" for k, _ in meas],
                     textposition="outside", cliponaxis=False), 1, 1)
fig.update_yaxes(autorange="reversed", row=1, col=1)
fig.update_xaxes(title_text="Count", range=[0, 1150], row=1, col=1)
seen = {}
for r in cat:
    s = seen.setdefault(r["antibody"], [r["validation"], False])
    s[1] |= bool(r["tissues_predicted_positive"])
order = ["enhanced", "supported", "approved", "uncertain"]
tot = [sum(1 for v in seen.values() if v[0] == o) for o in order]
pos = [sum(1 for v in seen.values() if v[0] == o and v[1]) for o in order]
fig.add_trace(go.Bar(x=[o.capitalize() for o in order], y=tot, offsetgroup="b", showlegend=False, width=0.6,
                     marker=dict(color="white", line=dict(color=GE2, width=2.5)),
                     text=[f"{p}/{t}" for p, t in zip(pos, tot)], textposition="outside", cliponaxis=False), 1, 2)
fig.add_trace(go.Bar(x=[o.capitalize() for o in order], y=pos, offsetgroup="b", showlegend=False, width=0.6,
                     marker_color=GE2), 1, 2)
fig.update_yaxes(title_text="Antibodies", range=[0, 480], dtick=100, row=1, col=2)
fig.update_xaxes(title_text="HPA reliability score", tickangle=0, tickfont_size=14, row=1, col=2)
fig.update_layout(barmode="group", legend=dict(orientation="h", x=0.0, xanchor="left", y=-0.3))
fig.update_traces(textfont_size=14, selector=dict(type="bar"))
fig.update_layout(uniformtext=dict(minsize=14, mode="show"))
save(fig, 6, 1060, 450, dict(l=250, r=20, t=50, b=130))
print("figures written", n_ab, n_shared, n_disc, n_conf, cat_ab, n_wb)

# ------------------------------------------------------------------ Figure 4: dose response (exploratory)
gr = read("figdata_gradient.tsv")
kd = read("figdata_kmer_dose.tsv")
fig = make_subplots(1, 2, horizontal_spacing=0.14, column_widths=[0.55, 0.45],
                    subplot_titles=["<b>a</b>  Off-target mRNA in the tissue", "<b>b</b>  Number of shared 8-mers"])
bins = ["1-10", "10-50", ">=50"]
binlab = ["1 to 10", "10 to 50", "≥ 50"]
for k, lab, col in [SETS[0], SETS[2], SETS[3]]:
    R = {r["bin"]: r for r in gr if r["set"] == k}
    off = {"shared_ge2": -0.12, "paralog_no_shared": 0.0, "reversed_antigen": 0.12}[k]
    xs = [i + off for i in range(3)]
    ors = [num(R[b]["OR"]) for b in bins]
    lo = [num(R[b]["ci_lo"]) for b in bins]
    hi = [num(R[b]["ci_hi"]) for b in bins]
    fig.add_trace(go.Scatter(x=xs, y=ors, mode="lines+markers", name=lab, line=dict(color=col, width=2.5),
                             marker=dict(symbol="diamond", size=13, color=col),
                             error_y=dict(type="data", symmetric=False, array=[h - o for h, o in zip(hi, ors)],
                                          arrayminus=[o - l for o, l in zip(ors, lo)], color=col, thickness=2, width=0)), 1, 1)
fig.add_hline(y=1, line=dict(color="grey", dash="dot", width=1), row=1, col=1)
fig.update_xaxes(tickvals=[0, 1, 2], ticktext=binlab, range=[-0.4, 2.4], title_text="nTPM, against < 1", row=1, col=1)
fig.update_yaxes(type="log", range=[math.log10(0.6), math.log10(16)], tickvals=[1, 2, 4, 8, 16], title_text="Odds ratio of staining",
                 row=1, col=1)
labs = list(range(len(kd)))
ors = [num(r["OR"]) for r in kd]
lo = [num(r["ci_lo"]) for r in kd]
hi = [num(r["ci_hi"]) for r in kd]
cols = [GE1] + [GE2] * (len(kd) - 1)
fig.add_trace(go.Scatter(x=labs, y=ors, mode="markers", showlegend=False, marker=dict(symbol="diamond", size=14, color=cols),
                         error_y=dict(type="data", symmetric=False, array=[h - o for h, o in zip(hi, ors)],
                                      arrayminus=[o - l for o, l in zip(ors, lo)], color=GREY, thickness=2, width=0)), 1, 2)
for x, r in zip(labs, kd):
    fig.add_annotation(x=x, y=math.log10(0.75), text=f"n = {r['n_antibodies']}", showarrow=False, font=dict(color=TGREY, size=13),
                       row=1, col=2)
fig.add_hline(y=1, line=dict(color="grey", dash="dot", width=1), row=1, col=2)
fig.update_xaxes(title_text="Shared 8-mers", tickvals=labs, ticktext=[r["shared_8mers"] for r in kd], range=[-0.5, len(kd) - 0.5], row=1, col=2)
fig.update_yaxes(type="log", range=[math.log10(0.6), math.log10(16)], tickvals=[1, 2, 4, 8, 16], row=1, col=2)
fig.update_yaxes(showline=True, linecolor=INK, linewidth=1.2, ticks="outside", tickcolor=INK, ticklen=5)
fig.update_layout(legend=dict(orientation="h", x=0.0, xanchor="left", y=-0.28))
save(fig, 4, 960, 440, dict(l=80, r=20, t=50, b=120))

# ------------------------------------------------------------------ Figure 5: examples
ex_t = read("figdata_examples_tissues.tsv")
ex_k = read("figdata_examples_kmers.tsv")
names = {}
for r in cat:
    names[(r["antibody"], r["off_target"])] = (r["target_name"], r["off_target_name"])
pairs = []
for r in ex_k:
    p = (r["antibody"], r["off_target"])
    if p not in pairs:
        pairs.append(p)
nr = len(pairs)
fig = make_subplots(nr, 2, column_widths=[0.34, 0.66], horizontal_spacing=0.13, vertical_spacing=0.11)
SCALE = [[0, "#F4F6FA"], [1, PAR]]
STAINS = [[0, "#F4F6FA"], [0.33, "#E9D3BC"], [0.66, "#C08A5B"], [1, STAIN]]
lg = lambda v: math.log10(float(v) + 1)
for i, (ab, og) in enumerate(pairs, 1):
    tg, on = names[(ab, og)]
    K = [r for r in ex_k if (r["antibody"], r["off_target"]) == (ab, og)]
    seq = K[0]["antigen"]
    L, P = len(seq), int(K[0]["protein_length"])
    xr, yr = ("x", "y") if i == 1 else (f"x{2 * i - 1}", f"y{2 * i - 1}")
    a0 = min(max(0, int(K[0]["protein_start"]) - int(K[0]["antigen_start"])), P - L) if L < P else 0
    fig.add_shape(type="rect", xref=xr, yref=yr, x0=a0, x1=a0 + L, y0=1.7, y1=2.3, fillcolor=rgba(PAR, 0.3), line_width=0)
    fig.add_shape(type="rect", xref=xr, yref=yr, x0=0, x1=P, y0=0.0, y1=0.6, fillcolor="#E4E7EE", line_width=0)
    for r in K:
        s0, j = int(r["antigen_start"]) - 1, int(r["protein_start"]) - 1
        fig.add_shape(type="rect", xref=xr, yref=yr, x0=a0 + s0, x1=a0 + s0 + 8, y0=1.7, y1=2.3, fillcolor=GE2, line_width=0)
        fig.add_shape(type="rect", xref=xr, yref=yr, x0=j, x1=j + 8, y0=0.0, y1=0.6, fillcolor=GE2, line_width=0)
    st = sorted(int(r["antigen_start"]) - 1 for r in K)
    js = sorted(int(r["protein_start"]) - 1 for r in K)
    fig.add_shape(type="path", xref=xr, yref=yr, line_width=0, fillcolor=rgba(GE2, 0.18),
                  path=f"M{a0 + st[0]},1.68 L{a0 + st[-1] + 8},1.68 L{js[-1] + 8},0.62 L{js[0]},0.62 Z")
    runs, cur = [], [st[0], st[0] + 8]
    for s1 in st[1:]:
        if s1 <= cur[1]:
            cur[1] = s1 + 8
        else:
            runs.append(cur)
            cur = [s1, s1 + 8]
    runs.append(cur)
    shared = "  ".join(seq[a:b] for a, b in runs)
    fig.add_annotation(xref=f"{xr} domain", yref=f"{yr} domain", x=0, y=1.32, xanchor="left", showarrow=False,
                       text=f"<b>{ab}</b>  <i>{tg}</i> antigen and <i>{on}</i>", font=dict(size=15))
    fig.add_annotation(xref=f"{xr} domain", yref=yr, x=0, y=2.75, xanchor="left", showarrow=False,
                       text=f"<i>{tg}</i> antigen, {L} aa", font=dict(size=13, color=TGREY))
    fig.add_annotation(xref=f"{xr} domain", yref=yr, x=0, y=-0.5, xanchor="left", showarrow=False,
                       text=f"<i>{on}</i>, {P} aa   <span style='font-family:Courier New;color:{GE2}'>{shared}</span>",
                       font=dict(size=13, color=TGREY))
    fig.update_xaxes(range=[-0.02 * P, 1.02 * P], visible=False, row=i, col=1)
    fig.update_yaxes(range=[-1.0, 3.1], visible=False, row=i, col=1)
    # Right: tissues without target mRNA, ordered by off-target mRNA.
    T = sorted([r for r in ex_t if (r["antibody"], r["off_target"]) == (ab, og) and float(r["target_nTPM"]) < 0.5
                and r["tissue"] != "placenta"],
               key=lambda r: -float(r["off_target_nTPM"]))
    vmax = max(lg(r["off_target_nTPM"]) for r in T)
    for row, key, scale, zmax in ((2, "target_nTPM", SCALE, vmax), (1, "off_target_nTPM", SCALE, vmax), (0, "staining", STAINS, 3)):
        z = [[lg(r[key]) if key != "staining" else int(r[key]) for r in T]]
        fig.add_trace(go.Heatmap(z=z, x=list(range(len(T))), y=[row], colorscale=scale, zmin=0, zmax=zmax, showscale=False,
                                 xgap=1.5, ygap=3, hoverinfo="skip"), i, 2)
    hi_ = [k for k, r in enumerate(T) if float(r["off_target_nTPM"]) >= 10]
    lo_ = [k for k, r in enumerate(T) if float(r["off_target_nTPM"]) < 1]
    xr2 = f"x{2 * i}"
    yr2 = f"y{2 * i}"
    for grp, lab, anc in ((hi_, "≥ 10 nTPM", "left"), (lo_, "< 1 nTPM", "right")):
        if not grp:
            continue
        pos = sum(1 for k in grp if int(T[k]["staining"]) >= 2)
        fig.add_shape(type="line", xref=xr2, yref=yr2, x0=min(grp) - 0.4, x1=max(grp) + 0.4, y0=2.75, y1=2.75, line=dict(color=INK, width=1.5))
        fig.add_annotation(xref=xr2, yref=yr2, x=min(grp) - 0.4 if anc == "left" else max(grp) + 0.4, y=2.75, yanchor="bottom", xanchor=anc, showarrow=False,
                           text=f"{lab}: {pos}/{len(grp)} positive", font=dict(size=13))
    fig.update_yaxes(tickvals=[2, 1, 0], ticktext=[f"<i>{tg}</i> mRNA", f"<i>{on}</i> mRNA", "Staining"], range=[-0.6, 3.3],
                     tickfont_size=13, row=i, col=2)
    fig.update_xaxes(visible=False, range=[-0.6, len(T) - 0.4], row=i, col=2)
fig.add_annotation(xref="x2 domain", yref="paper", x=0.5, y=1.045, showarrow=False,
                   text="Tissues without target mRNA, ordered by off-target mRNA", font=dict(size=14, color=TGREY))
fig.add_trace(go.Scatter(x=[None], y=[None], mode="markers", name="mRNA, log nTPM (low to high)",
                         marker=dict(symbol="square", size=14, color=PAR)))
for lvl, colr in (("Low", "#E9D3BC"), ("Medium", "#C08A5B"), ("High staining", STAIN)):
    fig.add_trace(go.Scatter(x=[None], y=[None], mode="markers", name=lvl, marker=dict(symbol="square", size=14, color=colr)))
fig.add_trace(go.Scatter(x=[None], y=[None], mode="markers", name="Shared 8-mer", marker=dict(symbol="square", size=14, color=GE2)))
fig.update_layout(showlegend=True, legend=dict(orientation="h", x=0.5, xanchor="center", y=-0.05))
save(fig, 5, 960, 820, dict(l=20, r=20, t=50, b=60))
print("figures 3 to 6 written")
