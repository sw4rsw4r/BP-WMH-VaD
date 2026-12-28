"""Compose Figures 1-2 and the graphical abstract as native, editable PowerPoint slides from the saved estimates.

Every label, line and marker is a PowerPoint object. No picture is embedded.

Inputs (analysis_history/): 20261215_bp_wmh_mvmr/results/figure1.tsv and figure2.tsv,
20261216_reviewer_analyses/results/G_cohort_estimates.tsv, 20261217_panukb_map_pp/results/main.tsv,
20261221_ldsc_sensitivity/results/indirect.tsv.
Outputs (figures/): Figure 1.pptx, Figure 2.pptx and Graphical Abstract.pptx.
With --export (Windows with PowerPoint) also PDF, 600 dpi TIFF and PNG previews.

Run from any folder: python scripts/make_figures.py [--export]
"""
from datetime import datetime, timezone
from pathlib import Path
import csv, math, sys
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.dml import MSO_LINE
from pptx.enum.shapes import MSO_CONNECTOR, MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.oxml.ns import qn
from pptx.util import Pt

args = [a for a in sys.argv[1:] if not a.startswith('--')]
ROOT = Path(args[0]) if args else Path(__file__).resolve().parents[1]
OUT = Path(args[1]) if len(args) > 1 else ROOT / 'figures'
HIST = ROOT / 'analysis_history'
WIDTH = 6.8 * 72                                   # journal maximum width, in points
BLACK, GREY, RULE, NULL = '141414', '484848', '303030', '787878'


def load(path):
    with (HIST / path).open(encoding='utf8', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def ci(z):
    b, lo, hi = z
    s = f'{b:.3f} ({lo:.3f} to {hi:.3f})' if lo < 0 else f'{b:.3f} ({lo:.3f}–{hi:.3f})'
    return s.replace('-', '−')


class Slide:
    def __init__(self, height, title):
        self.p = Presentation()
        self.p.slide_width, self.p.slide_height = Pt(WIDTH), Pt(height)
        c = self.p.core_properties
        c.author = c.last_modified_by = 'Seongwon Hwang'
        c.title, c.created = title, datetime.now(timezone.utc).replace(tzinfo=None)
        c.modified = c.created
        self.s = self.p.slides.add_slide(self.p.slide_layouts[6])
        self.w, self.h, self.texts = WIDTH, height, []

    def text(self, x, y, s, size=10, bold=False, color='181818', ha='left', name=None):
        """One line of Arial text with its vertical centre at y and its left edge, centre or right edge at x."""
        w, h = 300, size * 1.3
        left = {'left': x, 'center': x - w / 2, 'right': x - w}[ha]
        t = self.s.shapes.add_textbox(Pt(left), Pt(y - h / 2), Pt(w), Pt(h))
        f = t.text_frame
        f.margin_left = f.margin_right = f.margin_top = f.margin_bottom = 0
        f.word_wrap, f.vertical_anchor = False, MSO_ANCHOR.MIDDLE
        g = f.paragraphs[0]
        g.alignment = {'left': PP_ALIGN.LEFT, 'center': PP_ALIGN.CENTER, 'right': PP_ALIGN.RIGHT}[ha]
        r = g.add_run()
        r.text, r.font.size, r.font.bold, r.font.name = s, Pt(size), bold, 'Arial'
        r.font.color.rgb = RGBColor.from_string(color)
        t.name = name or s[:40]
        self.texts.append(s)
        return t

    def line(self, x0, y0, x1, y1, color=RULE, width=1, dash=False, to=None, name='Line'):
        c = (to or self.s).shapes.add_connector(MSO_CONNECTOR.STRAIGHT, Pt(x0), Pt(y0), Pt(x1), Pt(y1))
        self.plain(c)
        c.line.color.rgb, c.line.width = RGBColor.from_string(color), Pt(width)
        if dash: c.line.dash_style = MSO_LINE.DASH
        c.name = name
        return c

    @staticmethod
    def plain(shape):
        """Drop the theme style so that no effect is inherited."""
        for e in shape._element.findall(qn('p:style')):
            shape._element.remove(e)

    def marker(self, x, y, kind, color, filled, size=6.4, to=None):
        k = {'o': MSO_SHAPE.OVAL, 's': MSO_SHAPE.RECTANGLE, '^': MSO_SHAPE.ISOSCELES_TRIANGLE, 'D': MSO_SHAPE.DIAMOND}[kind]
        d = size * (1.25 if kind == 'D' else 0.95 if kind == 's' else 1)
        m = (to or self.s).shapes.add_shape(k, Pt(x - d / 2), Pt(y - d / 2), Pt(d), Pt(d))
        self.plain(m)
        m.fill.solid()
        m.fill.fore_color.rgb = RGBColor.from_string(color if filled else 'FFFFFF')
        m.line.color.rgb, m.line.width = RGBColor.from_string(color), Pt(1.2)
        m.name = 'Estimate'

    def interval(self, x, y, z, kind, color, filled, label, cap=2.6):
        """Confidence interval with end caps and marker, grouped so that a row moves as one object."""
        g = self.s.shapes.add_group_shape()
        b, lo, hi = (x(v) for v in z)
        self.line(lo, y, hi, y, color, 1.25, to=g, name='95% CI')
        for e in (lo, hi): self.line(e, y - cap, e, y + cap, color, 1.25, to=g, name='95% CI limit')
        self.marker(b, y, kind, color, filled, to=g)
        g.name = label
        g._element.nvGrpSpPr.cNvPr.set('descr', f'{label}: {ci(z)}')

    def save(self, name):
        OUT.mkdir(parents=True, exist_ok=True)
        self.p.save(OUT / f'{name}.pptx')
        print(f'{name}.pptx  {self.w / 72:.2f} x {self.h / 72:.2f} in')


def axis(lo, hi, left, right, linear=False):
    fn = (lambda v: v) if linear else math.log
    return lambda v: left + (right - left) * (fn(v) - fn(lo)) / (fn(hi) - fn(lo))


def triple(r):
    return tuple(float(r[k]) for k in (['OR', 'lower', 'upper'] if 'OR' in r else ['estimate', 'lower', 'upper']))


def panel(sl, y, key, label, rows, lim, ticks, first, second, n, gap, linear=False):
    """Forest plot panel. rows = (group, tag, record); n rows per group."""
    left, right, edge = 192, 352, WIDTH - 6
    x = axis(*lim, left, right, linear)
    sl.text(6, y, key, 13, True)
    sl.text(27, y, label, 12, True)
    y += 21
    col = 66 if linear else 138
    sl.text(7, y, first, 9.6, True)
    sl.text(col, y, second, 9.6, True)
    sl.text(edge, y, 'Coefficient (95% CI)' if linear else 'Odds ratio (95% CI)', 9.6, True, ha='right')
    sl.line(6, y + 10, edge, y + 10, name='Header rule')
    y += 20
    last = y + gap * (len(rows) - 1) + 5 * (len(rows) // n - 1)
    zero = x(0 if linear else 1)
    sl.line(zero, y - 9, zero, last + 10, NULL, 1, dash=True, name='Null value')
    for i, (group, tag, r) in enumerate(rows):
        if i % n == 0:
            if i: y += 5
            sl.text(7, y + (n - 1) * gap / 2, group, 9.9, True)
        sl.text(col, y, tag, 9.6)
        z = triple(r)
        assert lim[0] < z[1] < z[0] < z[2] < lim[1], z
        sl.interval(x, y, z, 'os^'[i % n], GREY if i % n == 2 else BLACK, i % n == 1, f'{key} {group}, {tag}')
        sl.text(edge, y, ci(z), 9.8, ha='right')
        y += gap
    sl.line(left, last + 10, right, last + 10, name='Axis')
    for t in ticks:
        sl.line(x(t), last + 10, x(t), last + 13, name='Tick')
        sl.text(x(t), last + 20, str(t).replace('-', '−'), 9, ha='center')
    return last + 48


def figure1():
    data = load('20261215_bp_wmh_mvmr/results/figure1.tsv')
    sl = Slide(566, 'Figure 1')
    y = 13
    for key, src, title, lim, ticks in (
            ('A', 'A', 'Blood pressure and white matter hyperintensities', (-.1, .36), (-.1, 0, .1, .2, .3)),
            ('B', 'C', 'Total association with vascular dementia', (.8, 1.66), (.8, 1, 1.2, 1.4, 1.6)),
            ('C', 'D', 'Indirect association through white matter hyperintensities', (.97, 1.2), (1, 1.05, 1.1, 1.15, 1.2))):
        rows = [(r['trait'], r['method_or_release'].replace('FinnGen ', ''), r) for r in data if r['panel'].startswith(src)]
        first = src == 'A'
        y = panel(sl, y, key, title, rows, lim, ticks, 'Trait', 'Method' if first else 'Release', 3 if first else 2, 15, first)
    sl.save('Figure 1')


def figure2():
    data = load('20261215_bp_wmh_mvmr/results/figure2.tsv')
    adj = {'Adjusted for DBP': 'DBP', 'Adjusted for SBP': 'SBP', 'Adjusted for both': 'DBP and SBP'}
    con = {'one BP term': 'single pressure', 'both BP terms': 'both pressures', 'difference': 'difference'}
    def contrast(s):
        trait, q = s.split(', ')
        return f'{trait}, {con[q]}'
    sl = Slide(486, 'Figure 2')
    y = panel(sl, 13, 'A', 'White matter hyperintensities and vascular dementia',
              [(adj[r['label']], r['release'], r) for r in data[:6]], (.9, 2.65), (1, 1.25, 1.5, 2, 2.5), 'Adjusted for', 'Release', 2, 17)
    panel(sl, y, 'B', 'Indirect estimates per 10 mm\u00a0Hg higher blood pressure',
          [(contrast(r['label']), r['release'], r) for r in data[6:]], (.9, 1.30), (.9, 1, 1.1, 1.2, 1.3), 'Contrast', 'Release', 2, 17)
    sl.save('Figure 2')


def graphical_abstract():
    g = {(r['analysis'], r['exposure']): r for r in load('20261216_reviewer_analyses/results/G_cohort_estimates.tsv')}
    m = {r['cohort']: r for r in load('20261217_panukb_map_pp/results/main.tsv')}
    ld = next(r for r in load('20261221_ldsc_sensitivity/results/indirect.tsv')
              if (r['release'], r['scenario'], r['model'], r['trait']) == ('R13', 'LDSC', 'DBP', 'DBP'))
    def cohort(key): return [tuple(float(g[key][f'{c}_{k}']) for k in ('OR', 'lo', 'hi')) for c in ('R13', 'UKB')]
    maps = [tuple(float(m[c][k]) for k in ('indirect_MAP', 'indirect_MAP_lo', 'indirect_MAP_hi')) for c in ('R13', 'UKB')]
    ink, soft, teal, rust, pale = '132E48', '425569', '00695F', 'B0441F', 'C6D8DD'
    sl = Slide(388, 'Graphical abstract')
    L, R = 8, WIDTH - 8
    sl.text(L, 17, 'Do white matter hyperintensities (WMH) link', 18, True, ink)
    sl.text(L, 39, 'higher blood pressure to vascular dementia?', 18, True, ink)
    sl.text(L, 60, 'Two-step and multivariable Mendelian randomization', 12, False, soft)
    sl.text(R, 60, 'Seongwon Hwang', 11, False, soft, 'right')
    sl.line(L, 74, R, 74, ink, 1.5, name='Rule')
    sl.text(L, 89, 'Indirect odds ratios through WMH per 10 mm\u00a0Hg higher genetically predicted BP', 11.6, True, ink)
    left, right = 146, 258
    x = axis(.9, 1.2, left, right)
    c1, c2 = 372, R                                 # right edges of the two estimate columns
    sl.text(L, 115, 'Blood pressure (BP)', 11, True, soft)
    sl.text((left + right) / 2, 115, 'Odds ratio (95% CI)', 11, True, soft, 'center')
    for edge, mark, head, cases, col in ((c1, 'o', 'FinnGen R13', '4,254 cases', teal), (c2, 'D', 'UK Biobank', '2,074 cases', rust)):
        mid = edge - 53
        sl.text(mid + 6, 109, head, 11.4, True, col, 'center')
        sl.marker(mid - (38 if mark == 'o' else 35), 109, mark, col, True, 5.4)
        sl.text(mid, 123, cases, 11, False, soft, 'center')
    top, rows = 133, [
        (('Diastolic BP (DBP)',), cohort(('B_indirect_single', 'DBP')), True), (('Systolic BP (SBP)',), cohort(('B_indirect_single', 'SBP')), False),
        (('DBP at fixed SBP',), cohort(('B_indirect_joint', 'DBP')), False), (('SBP at fixed DBP',), cohort(('B_indirect_joint', 'SBP')), False),
        (('Mean arterial pressure', 'at fixed pulse pressure*'), maps, False)]
    ys = [146, 169, 196, 219, 249]
    bottom = 266
    for v in (.9, 1.1, 1.2): sl.line(x(v), top, x(v), bottom, pale, .75, name='Grid line')
    sl.line(x(1), top, x(1), bottom, soft, 1, dash=True, name='Null value')
    for y in (top, 182.5, 232.5): sl.line(L, y, R, y, pale, .75, name='Rule')
    for (names, est, bold), y in zip(rows, ys):
        for k, s in enumerate(names): sl.text(L, y + (k - (len(names) - 1) / 2) * 13, s, 11, bold, ink)
        for z, mark, col, dy, edge in zip(est, 'oD', (teal, rust), (-4.2, 4.2), (c1, c2)):
            assert .9 < z[1] < z[0] < z[2] < 1.2, z
            sl.interval(x, y + dy, z, mark, col, True, f"{names[0]}, {'FinnGen R13' if mark == 'o' else 'UK Biobank'}", 2.2)
            sl.text(edge, y, ci(z), 11, bold, ink, 'right')
    sl.line(left, bottom, right, bottom, soft, name='Axis')
    for v in (.9, 1, 1.1, 1.2):
        sl.line(x(v), bottom, x(v), bottom + 3, soft, name='Tick')
        sl.text(x(v), bottom + 10, f'{v:.1f}', 10.4, v == 1, soft if v != 1 else ink, 'center')
    sl.text(L, 291, '* Exploratory estimates varied with the choice of genetic instruments.', 10.6, False, soft)
    a, b = cohort(('B_indirect_single', 'DBP'))[0][0], tuple(float(ld[k]) for k in ('indirect_OR', 'indirect_OR_lo', 'indirect_OR_hi'))
    sl.text(L, 307, 'Using LD score regression (LDSC) to estimate error correlations changed the FinnGen', 10.6, False, soft)
    sl.text(L, 320, f'DBP odds ratio from {a:.3f} to {b[0]:.3f} (95% CI {b[1]:.3f}–{b[2]:.3f}).', 10.6, False, soft)
    sl.line(L, 331, R, 331, pale, .75, name='Rule')
    sl.text(L, 344, 'WMH may partly mediate the association.', 13.4, True, teal)
    sl.text(L, 361, 'After mutual adjustment of DBP and SBP, both 95% confidence intervals included 1.', 11, False, ink)
    sl.text(L, 375, 'Weak genetic instruments for WMH limit causal interpretation.', 11, False, ink)
    sl.save('Graphical Abstract')


def export(names):
    """PDF from PowerPoint, then TIFF and PNG from the PDF. Leaves any other open presentation alone."""
    import win32com.client, fitz
    from PIL import Image
    app = win32com.client.Dispatch('PowerPoint.Application')
    was_open = app.Presentations.Count
    for n in names:
        p = app.Presentations.Open(str((OUT / f'{n}.pptx').resolve()), True, False, False)
        try: p.SaveAs(str((OUT / f'{n}.pdf').resolve()), 32)
        finally: p.Close()
        with fitz.open(OUT / f'{n}.pdf') as d:
            page = d[0]
            assert d.page_count == 1 and not page.get_images() and page.rect.width <= WIDTH + .5 and page.rect.height <= 8.5 * 72
            for w in page.get_text('words'): assert w[0] >= 0 and w[1] >= 0 and w[2] <= page.rect.width and w[3] <= page.rect.height, w
            for dpi, ext in ((600, 'tif'), (150, 'png')):
                px = page.get_pixmap(dpi=dpi, alpha=False)
                im = Image.frombytes('RGB', (px.width, px.height), px.samples)
                im.save(OUT / f'{n}.{ext}', dpi=(dpi, dpi), **({'compression': 'tiff_lzw'} if ext == 'tif' else {}))
            print(n, [round(v / 72, 2) for v in page.rect[2:]], 'in')
    if was_open == 0 and app.Presentations.Count == 0 and not app.Visible: app.Quit()


if __name__ == '__main__':
    figure1(); figure2(); graphical_abstract()
    if '--export' in sys.argv: export(['Figure 1', 'Figure 2', 'Graphical Abstract'])
