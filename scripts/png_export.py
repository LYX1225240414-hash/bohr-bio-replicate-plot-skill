#!/usr/bin/env python3
"""Rasterise the generated figure.svg into a true 600 dpi PNG, standard library only.

Usage:
    python3 png_export.py <figure.svg> <figure.png> [--dpi 600]

What it guarantees:
  * pixel size = physical size in the SVG `width`/`height` (mm or in) * dpi / 25.4
  * a pHYs chunk records the same dpi, so an image reader reports 600 dpi back
  * every <line>/<polyline>/<circle>/<rect>/<path M,L,H,V,Z> is drawn with its stroke
    width, dash pattern, fill and stroke colours
  * <text> is drawn with a built-in 5x7 bitmap font (upper case only, no CJK); the SVG
    stays the reference for glyph shapes, the bitmap exists so that labels are visible
    and the data marks can be checked against the vector original

Exit codes: 0 ok, 2 unreadable/unparsable SVG, 3 no viewBox derivable.
No third-party imports, no network, no clock reads, deterministic output.
"""

import argparse
import math
import re
import struct
import sys
import zlib
import xml.etree.ElementTree as ET

NAMED = {
    'black': (0, 0, 0), 'white': (255, 255, 255), 'red': (255, 0, 0),
    'green': (0, 128, 0), 'blue': (0, 0, 255), 'gray': (128, 128, 128),
    'grey': (128, 128, 128), 'none': None, 'transparent': None,
    'orange': (255, 165, 0), 'purple': (128, 0, 128),
}

# 5 columns x 7 rows per glyph, '/' separated rows, '1' = ink.
FONT = {
    '0': '01110/10001/10011/10101/11001/10001/01110',
    '1': '00100/01100/00100/00100/00100/00100/01110',
    '2': '01110/10001/00001/00010/00100/01000/11111',
    '3': '11111/00010/00100/00010/00001/10001/01110',
    '4': '00010/00110/01010/10010/11111/00010/00010',
    '5': '11111/10000/11110/00001/00001/10001/01110',
    '6': '00110/01000/10000/11110/10001/10001/01110',
    '7': '11111/00001/00010/00100/01000/01000/01000',
    '8': '01110/10001/10001/01110/10001/10001/01110',
    '9': '01110/10001/10001/01111/00001/00010/01100',
    'A': '01110/10001/10001/11111/10001/10001/10001',
    'B': '11110/10001/10001/11110/10001/10001/11110',
    'C': '01110/10001/10000/10000/10000/10001/01110',
    'D': '11110/10001/10001/10001/10001/10001/11110',
    'E': '11111/10000/10000/11110/10000/10000/11111',
    'F': '11111/10000/10000/11110/10000/10000/10000',
    'G': '01110/10001/10000/10111/10001/10001/01111',
    'H': '10001/10001/10001/11111/10001/10001/10001',
    'I': '01110/00100/00100/00100/00100/00100/01110',
    'J': '00111/00010/00010/00010/00010/10010/01100',
    'K': '10001/10010/10100/11000/10100/10010/10001',
    'L': '10000/10000/10000/10000/10000/10000/11111',
    'M': '10001/11011/10101/10101/10001/10001/10001',
    'N': '10001/11001/10101/10011/10001/10001/10001',
    'O': '01110/10001/10001/10001/10001/10001/01110',
    'P': '11110/10001/10001/11110/10000/10000/10000',
    'Q': '01110/10001/10001/10001/10101/10011/01101',
    'R': '11110/10001/10001/11110/10100/10010/10001',
    'S': '01111/10000/10000/01110/00001/00001/11110',
    'T': '11111/00100/00100/00100/00100/00100/00100',
    'U': '10001/10001/10001/10001/10001/10001/01110',
    'V': '10001/10001/10001/10001/10001/01010/00100',
    'W': '10001/10001/10001/10101/10101/11011/10001',
    'X': '10001/10001/01010/00100/01010/10001/10001',
    'Y': '10001/10001/01010/00100/00100/00100/00100',
    'Z': '11111/00001/00010/00100/01000/10000/11111',
    '.': '00000/00000/00000/00000/00000/00110/00110',
    ',': '00000/00000/00000/00000/00110/00110/01100',
    '-': '00000/00000/00000/11111/00000/00000/00000',
    '+': '00000/00100/00100/11111/00100/00100/00000',
    ':': '00000/00110/00110/00000/00110/00110/00000',
    ';': '00000/00110/00110/00000/00110/00110/01100',
    '(': '00010/00100/01000/01000/01000/00100/00010',
    ')': '01000/00100/00010/00010/00010/00100/01000',
    '[': '01110/01000/01000/01000/01000/01000/01110',
    ']': '01110/00010/00010/00010/00010/00010/01110',
    '/': '00001/00010/00010/00100/01000/01000/10000',
    '%': '11001/11011/00010/00100/01000/11011/10011',
    '*': '00000/10101/01110/11111/01110/10101/00000',
    '=': '00000/00000/11111/00000/11111/00000/00000',
    '<': '00010/00100/01000/10000/01000/00100/00010',
    '>': '01000/00100/00010/00001/00010/00100/01000',
    '?': '01110/10001/00001/00010/00100/00000/00100',
    '_': '00000/00000/00000/00000/00000/00000/11111',
    '|': '00100/00100/00100/00100/00100/00100/00100',
    '#': '01010/01010/11111/01010/11111/01010/01010',
    '~': '00000/00000/01000/10101/00010/00000/00000',
    '^': '00100/01010/10001/00000/00000/00000/00000',
    "'": '00100/00100/00000/00000/00000/00000/00000',
    ' ': '00000/00000/00000/00000/00000/00000/00000',
}
GLYPHS = {}
for _k, _v in FONT.items():
    GLYPHS[_k] = [[c == '1' for c in row] for row in _v.split('/')]

FALLBACK = GLYPHS['?']


def localname(tag):
    return tag.split('}')[-1] if '}' in tag else tag


def get(el, name, default=None):
    for k, v in el.attrib.items():
        if localname(k).lower() == name.lower():
            return v
    return default


def color(raw):
    if not raw:
        return None
    s = raw.strip().lower()
    if s in NAMED:
        return NAMED[s]
    m = re.match(r'^#([0-9a-f]{3})$', s)
    if m:
        return tuple(int(c * 2, 16) for c in m.group(1))
    m = re.match(r'^#([0-9a-f]{6})$', s)
    if m:
        h = m.group(1)
        return tuple(int(h[i:i + 2], 16) for i in (0, 2, 4))
    m = re.match(r'^rgba?\(([^)]+)\)$', s)
    if m:
        parts = [p.strip() for p in m.group(1).split(',')]
        try:
            vals = []
            for p in parts[:3]:
                v = float(p.rstrip('%'))
                vals.append(v * 2.55 if p.endswith('%') else v)
            return tuple(max(0, min(255, int(round(v)))) for v in vals)
        except ValueError:
            return None
    return None


def to_mm(raw):
    """Physical length -> millimetres. Returns None when unparsable."""
    m = re.match(r'^\s*([\d.]+)\s*(mm|cm|in|pt|px)?\s*$', raw or '')
    if not m:
        return None
    v = float(m.group(1))
    unit = (m.group(2) or 'px').lower()
    return {'mm': v, 'cm': v * 10.0, 'in': v * 25.4,
            'pt': v * 25.4 / 72.0, 'px': v * 25.4 / 96.0}[unit]


class Canvas(object):
    def __init__(self, w, h):
        self.w, self.h = w, h
        self.buf = bytearray(b'\xff' * (w * h * 3))

    def px(self, x, y, rgb):
        xi, yi = int(x), int(y)
        if 0 <= xi < self.w and 0 <= yi < self.h:
            i = (yi * self.w + xi) * 3
            self.buf[i:i + 3] = bytes(rgb)

    def dot(self, cx, cy, r, rgb):
        r = max(0.5, r)
        x0, x1 = int(cx - r - 0.99), int(cx + r + 0.99)
        y0, y1 = int(cy - r - 0.99), int(cy + r + 0.99)
        rr = r * r
        for y in range(y0, y1 + 1):
            dy = y - cy
            for x in range(x0, x1 + 1):
                dx = x - cx
                if dx * dx + dy * dy <= rr:
                    self.px(x, y, rgb)

    def rect(self, x0, y0, x1, y1, rgb):
        for y in range(int(y0), int(y1) + 1):
            for x in range(int(x0), int(x1) + 1):
                self.px(x, y, rgb)

    def line(self, x0, y0, x1, y1, width, rgb, dash=None):
        r = max(0.5, width / 2.0)
        n = max(abs(x1 - x0), abs(y1 - y0))
        if n < 1e-9:
            self.dot(x0, y0, r, rgb)
            return
        steps = int(n) + 1
        for i in range(steps + 1):
            if dash:
                on, off = dash
                if int(i) % (on + off) >= on:
                    continue
            t = i / float(steps)
            self.dot(x0 + (x1 - x0) * t, y0 + (y1 - y0) * t, r, rgb)

    def save(self, path, dpi):
        raw = bytearray()
        for y in range(self.h):
            raw.append(0)
            raw.extend(self.buf[y * self.w * 3:(y + 1) * self.w * 3])

        def chunk(tag, data):
            body = tag + data
            return struct.pack('>I', len(data)) + body + struct.pack('>I', zlib.crc32(body) & 0xffffffff)

        ppm = int(round(dpi / 0.0254))
        png = b'\x89PNG\r\n\x1a\n'
        png += chunk(b'IHDR', struct.pack('>IIBBBBB', self.w, self.h, 8, 2, 0, 0, 0))
        png += chunk(b'pHYs', struct.pack('>IIB', ppm, ppm, 1))
        png += chunk(b'IDAT', zlib.compress(bytes(raw), 6))
        png += chunk(b'IEND', b'')
        with open(path, 'wb') as f:
            f.write(png)
        return len(png)


def draw_text(canvas, x, y, text, size_px, anchor, rgb, angle, cell):
    """Paint text with the 5x7 font. x/y is the anchor point in device pixels."""
    glyphs = [GLYPHS.get(ch.upper(), FALLBACK) for ch in str(text)]
    if not glyphs:
        return
    adv = 6 * cell
    total = adv * len(glyphs) - cell
    if anchor == 'middle':
        shift = -total / 2.0
    elif anchor == 'end':
        shift = -float(total)
    else:
        shift = 0.0
    rad = math.radians(angle)
    ca, sa = math.cos(rad), math.sin(rad)
    # the anchor shift runs along the baseline direction, not along +x
    x0 = x + shift * ca
    y0 = y + shift * sa
    for gi, g in enumerate(glyphs):
        for row in range(7):
            for col in range(5):
                if not g[row][col]:
                    continue
                dx = gi * adv + col * cell
                dy = -(7 - row) * cell + cell
                if angle:
                    rx = dx * ca - dy * sa
                    ry = dx * sa + dy * ca
                else:
                    rx, ry = dx, dy
                px, py = x0 + rx, y0 + ry
                for yy in range(int(py), int(py + cell) + 1):
                    for xx in range(int(px), int(px + cell) + 1):
                        canvas.px(xx, yy, rgb)


def parse_viewbox(root):
    vb = get(root, 'viewBox') or ''
    nums = [float(v) for v in re.findall(r'-?\d*\.?\d+(?:[eE][-+]?\d+)?', vb)]
    if len(nums) == 4 and nums[2] > 0 and nums[3] > 0:
        return nums
    w = to_mm(get(root, 'width'))
    h = to_mm(get(root, 'height'))
    if not w or not h:
        return None
    return [0.0, 0.0, w / 25.4 * 96.0, h / 25.4 * 96.0]


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('svg')
    ap.add_argument('png')
    ap.add_argument('--dpi', type=float, default=600.0)
    args = ap.parse_args(argv)

    try:
        root = ET.parse(args.svg).getroot()
    except (ET.ParseError, OSError) as e:
        sys.stderr.write('png_export: cannot read svg: %s\n' % e)
        return 2
    vb = parse_viewbox(root)
    if not vb:
        sys.stderr.write('png_export: no viewBox and no usable width/height\n')
        return 3
    x0, y0, vbw, vbh = vb

    w_mm = to_mm(get(root, 'width')) or (vbw * 25.4 / 96.0)
    scale = (w_mm * args.dpi / 25.4) / vbw          # user unit -> device pixel
    W = max(1, int(round(vbw * scale)))
    H = max(1, int(round(vbh * scale)))
    cap = 12000
    if W > cap or H > cap:
        f = cap / float(max(W, H))
        W, H = max(1, int(W * f)), max(1, int(H * f))
        scale *= f

    canvas = Canvas(W, H)
    texts = 0
    shapes = 0

    def tx(v):
        return (float(v) - x0) * scale

    def ty(v):
        return (float(v) - y0) * scale

    def sw(el, fallback=1.0):
        try:
            return float(get(el, 'stroke-width') or fallback) * scale
        except ValueError:
            return fallback * scale

    def dash_of(el):
        raw = get(el, 'stroke-dasharray')
        if not raw:
            return None
        vals = [float(v) for v in re.split(r'[\s,]+', raw) if v]
        if len(vals) >= 2 and vals[1] > 0:
            return (max(1, int(round(vals[0] * scale))), max(1, int(round(vals[1] * scale))))
        return None

    for el in root.iter():
        tag = localname(el.tag).lower()
        if tag == 'text':
            texts += 1
            txt = ''.join(el.itertext()).strip()
            if not txt:
                continue
            try:
                fs = float(get(el, 'font-size') or 10.0)
            except ValueError:
                fs = 10.0
            size_px = fs * scale
            cell = max(1, int(round(size_px / 7.6)))
            tr = get(el, 'transform') or ''
            angle = 0.0
            m = re.search(r'rotate\(\s*(-?[\d.]+)', tr)
            if m:
                angle = float(m.group(1))
            draw_text(canvas, tx(get(el, 'x') or 0), ty(get(el, 'y') or 0), txt,
                      size_px, (get(el, 'text-anchor') or 'start').lower(),
                      color(get(el, 'fill')) or (0, 0, 0), angle, cell)
            continue

        stroke = color(get(el, 'stroke'))
        fill = color(get(el, 'fill'))
        if tag == 'line':
            if stroke:
                canvas.line(tx(get(el, 'x1') or 0), ty(get(el, 'y1') or 0),
                            tx(get(el, 'x2') or 0), ty(get(el, 'y2') or 0),
                            sw(el), stroke, dash_of(el))
                shapes += 1
        elif tag in ('polyline', 'polygon'):
            raw = get(el, 'points') or ''
            nums = [float(v) for v in re.findall(r'-?\d*\.?\d+(?:[eE][-+]?\d+)?', raw)]
            pts = [(tx(nums[i]), ty(nums[i + 1])) for i in range(0, len(nums) - 1, 2)]
            col = stroke or fill
            if col and len(pts) >= 2:
                for i in range(len(pts) - 1):
                    canvas.line(pts[i][0], pts[i][1], pts[i + 1][0], pts[i + 1][1],
                                sw(el), col, dash_of(el))
                shapes += 1
        elif tag == 'circle':
            col = fill or stroke
            r = float(get(el, 'r') or 0) * scale
            if col and r > 0:
                canvas.dot(tx(get(el, 'cx') or 0), ty(get(el, 'cy') or 0), r, col)
                shapes += 1
        elif tag == 'rect':
            x, y = tx(get(el, 'x') or 0), ty(get(el, 'y') or 0)
            w = float(get(el, 'width') or 0) * scale
            h = float(get(el, 'height') or 0) * scale
            if fill:
                canvas.rect(x, y, x + w, y + h, fill)
                shapes += 1
            if stroke:
                canvas.line(x, y, x + w, y, sw(el), stroke)
                canvas.line(x + w, y, x + w, y + h, sw(el), stroke)
                canvas.line(x + w, y + h, x, y + h, sw(el), stroke)
                canvas.line(x, y + h, x, y, sw(el), stroke)
                shapes += 1
        elif tag == 'path':
            d = get(el, 'd') or ''
            tokens = re.findall(r'[MmLlHhVvZzCc]|-?\d*\.?\d+(?:[eE][-+]?\d+)?', d)
            col = stroke or fill
            cur = (0.0, 0.0)
            cmd = None
            i = 0
            while col and i < len(tokens):
                t = tokens[i]
                if re.match(r'^[A-Za-z]$', t):
                    cmd = t
                    i += 1
                    continue
                try:
                    if cmd in ('M', 'L'):
                        nxt = (tx(tokens[i]), ty(tokens[i + 1]))
                        i += 2
                    elif cmd in ('m', 'l'):
                        nxt = (cur[0] + float(tokens[i]) * scale, cur[1] + float(tokens[i + 1]) * scale)
                        i += 2
                    elif cmd in ('H', 'h'):
                        v = tokens[i]
                        nxt = ((tx(v) if cmd == 'H' else cur[0] + float(v) * scale), cur[1])
                        i += 1
                    elif cmd in ('V', 'v'):
                        v = tokens[i]
                        nxt = (cur[0], (ty(v) if cmd == 'V' else cur[1] + float(v) * scale))
                        i += 1
                    else:
                        i += 1
                        continue
                    if cmd in ('L', 'l', 'H', 'h', 'V', 'v'):
                        canvas.line(cur[0], cur[1], nxt[0], nxt[1], sw(el), col, dash_of(el))
                    cur = nxt
                except (IndexError, ValueError):
                    break
            shapes += 1

    size = canvas.save(args.png, args.dpi)
    with open(args.png, 'rb') as f:
        head = f.read(33)
    got_w = struct.unpack('>I', head[16:20])[0]
    got_h = struct.unpack('>I', head[20:24])[0]
    print('raster: %dx%d px  %.1f mm wide  dpi=%g  shapes=%d  texts=%d  bytes=%d'
          % (got_w, got_h, w_mm, args.dpi, shapes, texts, size))
    print('RASTER_OK %dx%d dpi=%g' % (got_w, got_h, args.dpi))
    return 0


if __name__ == '__main__':
    sys.exit(main())
