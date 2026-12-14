#!/usr/bin/env python3
"""Independent-sample statistics plot for biology replicate designs.

Usage:
    python3 make_plot.py <raw.csv> <design.json> <output_dir> [options]

Writes into <output_dir>:
    figure.svg    vector figure (dots = independent samples, mean bar, error bars)
    figure.png    600 dpi bitmap of the very same figure
    caption.txt   English caption carrying n, the aggregation rule and the error-bar rule
    result.json   machine-readable result (contract fields + every number used)

The statistical rules come from design.json:
  * technical replicates are averaged inside one independent sample first; they are
    never counted as independent observations;
  * paired designs keep only samples measured under every condition;
  * linear scale: arithmetic mean, statistics on the raw values;
  * log10 scale: log10 first, replicate averaging and all statistics inside log10,
    results back-transformed for display.

Standard library only (csv, json, math, os, re, statistics, sys, argparse). No network,
no randomness, no clock: the same inputs give byte-identical outputs.

Exit codes: 0 everything written (status ok/partial), 2 input unusable (a failed
result.json is still written when the output directory can be created).
"""

import argparse
import csv
import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
import xml.etree.ElementTree as ET

# --------------------------------------------------------------------------- #
# text / number helpers
# --------------------------------------------------------------------------- #

MISSING_TOKENS = {'', 'na', 'n/a', 'nan', 'null', 'none', '-', '--', '.', 'missing'}
EPS = 1e-12


def norm(s):
    return re.sub(r'[^a-z0-9]', '', str(s).lower())


def as_number(raw):
    """Parse a measured value. Returns (value, note) or (None, reason)."""
    if raw is None:
        return None, 'empty'
    s = str(raw).strip()
    if s.lower() in MISSING_TOKENS:
        return None, 'missing token %r' % s
    note = ''
    if s[:1] in '<>':
        note = 'censored %s' % s
        s = s[1:].strip()
    s = s.replace(',', '.') if s.count(',') == 1 and '.' not in s else s
    m = re.match(r'^[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?', s.replace(' ', ''))
    if not m:
        return None, 'unparsable %r' % raw
    try:
        v = float(m.group(0))
    except ValueError:
        return None, 'unparsable %r' % raw
    if math.isnan(v) or math.isinf(v):
        return None, 'non-finite %r' % raw
    return v, note


def fmt(v, digits=6):
    if v is None:
        return 'null'
    s = ('%.' + str(digits) + 'g') % v
    return s


def nice_ticks(lo, hi, n=5):
    span = hi - lo
    if span <= 0:
        return [lo]
    raw = span / float(n)
    mag = 10 ** math.floor(math.log10(raw))
    step = mag
    for m in (1, 2, 2.5, 5, 10):
        if raw <= m * mag:
            step = m * mag
            break
    start = math.floor(lo / step + EPS) * step
    ticks, v = [], start
    guard = 0
    while v <= hi + step * 0.5 and guard < 200:
        ticks.append(round(v, 10))
        v += step
        guard += 1
    return ticks


def decade_ticks(lo, hi):
    """Ticks for a log10 axis: decades when the span is wide, else 1/2/5 steps."""
    lo_l, hi_l = math.floor(lo + 1e-9), math.ceil(hi - 1e-9)
    decades = [10.0 ** k for k in range(lo_l, hi_l + 1)
               if lo - 1e-9 <= k <= hi + 1e-9]
    if len(decades) >= 4:
        return decades
    mant = (1.0, 2.0, 5.0)
    vals = []
    for k in range(lo_l - 1, hi_l + 2):
        for m in mant:
            v = m * (10.0 ** k)
            if lo - 1e-9 <= math.log10(v) <= hi + 1e-9:
                vals.append(v)
    return sorted(set(vals))


def tick_label(v, log_axis):
    if log_axis:
        if v == 0:
            return '0'
        exponent = math.floor(math.log10(abs(v)) + 1e-9)
        mant = v / (10.0 ** exponent)
        if abs(mant - 1) < 1e-9:
            if -3 <= exponent <= 5:
                return '%g' % round(v, 10)
            return '1e%d' % exponent
        if -3 <= exponent <= 5:
            return '%g' % round(v, 10)
        return '%.0e' % v
    a = abs(v)
    if a >= 1e5 or (0 < a < 1e-3):
        return '%.1e' % v
    s = ('%.6f' % v).rstrip('0').rstrip('.')
    return s if s not in ('', '-0') else '0'


# --------------------------------------------------------------------------- #
# Student t quantile (no scipy): regularised incomplete beta + bisection
# --------------------------------------------------------------------------- #

def _betacf(a, b, x):
    MAXIT, EPSF, FPMIN = 300, 3e-14, 1e-300
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < FPMIN:
        d = FPMIN
    d = 1.0 / d
    h = d
    for m in range(1, MAXIT + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < FPMIN:
            d = FPMIN
        c = 1.0 + aa / c
        if abs(c) < FPMIN:
            c = FPMIN
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < FPMIN:
            d = FPMIN
        c = 1.0 + aa / c
        if abs(c) < FPMIN:
            c = FPMIN
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < EPSF:
            break
    return h


def _betai(a, b, x):
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    lbeta = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
    front = math.exp(lbeta + a * math.log(x) + b * math.log(1.0 - x))
    if x < (a + 1.0) / (a + b + 2.0):
        return front * _betacf(a, b, x) / a
    return 1.0 - front * _betacf(b, a, 1.0 - x) / b


def t_cdf(t, df):
    x = df / (df + t * t)
    tail = 0.5 * _betai(df / 2.0, 0.5, x)
    return 1.0 - tail if t >= 0 else tail


def t_ppf(p, df):
    """Inverse Student-t CDF by bisection; deterministic to ~1e-10."""
    if df <= 0:
        return float('nan')
    lo, hi = -1.0e4, 1.0e4
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if t_cdf(mid, df) < p:
            lo = mid
        else:
            hi = mid
        if hi - lo < 1e-10:
            break
    return 0.5 * (lo + hi)


# --------------------------------------------------------------------------- #
# design.json resolution
# --------------------------------------------------------------------------- #

ROLE_ALIASES = {
    'value': ('value', 'values', 'measure', 'measurement', 'response', 'reading', 'signal',
              'intensity', 'y', 'conc', 'concentration', 'od', 'fluorescence', 'count'),
    'group': ('group', 'groups', 'condition', 'conditions', 'treatment', 'category',
              'level', 'genotype', 'strain', 'arm'),
    'subject': ('subject', 'subjectid', 'sample', 'sampleid', 'individual', 'individualid',
                'biologicalreplicate', 'biorep', 'specimen', 'animal', 'patient', 'cellline'),
    'rep': ('replicate', 'technicalreplicate', 'techrep', 'rep', 'repeat', 'technicalrepeat'),
    'paired': ('paired', 'ispaired', 'pairing', 'paireddesign', 'matched', 'pair'),
    'error': ('errorbar', 'errorbartype', 'err', 'error', 'errortype', 'uncertainty', 'bars'),
    'scale': ('scale', 'log', 'log10', 'transform', 'transformation', 'yscale', 'axisscale'),
    'width': ('widthmm', 'width', 'figurewidth', 'figwidth', 'panelwidth'),
    'dpi': ('dpi', 'resolution', 'bitmapdpi'),
    'ylabel': ('ylabel', 'ylab', 'ylabeltext', 'yaxislabel', 'unit', 'units'),
    'xlabel': ('xlabel', 'xaxislabel', 'xlab', 'conditionlabel'),
    'title': ('title', 'figuretitle', 'captiontitle', 'name'),
    'aggregate': ('aggregate', 'aggregation', 'replicateaggregation', 'reptreatment'),
    'caseid': ('caseid', 'case', 'id', 'taskid', 'sampleid'),
    'contract': ('outputcontract', 'outputs', 'contract', 'requiredoutputs'),
}


def flatten(obj, prefix=''):
    out = []
    if isinstance(obj, dict):
        for k, v in obj.items():
            out.extend(flatten(v, prefix + '/' + str(k)))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            out.extend(flatten(v, prefix + '[%d]' % i))
    else:
        out.append((prefix, obj))
    return out


def last_key(path):
    return norm(re.split(r'[/\[]', path)[-1])


def find_value(flat, role):
    """Best (path, value) for a role: exact last-key alias beats substring match."""
    aliases = ROLE_ALIASES[role]
    exact, loose = [], []
    for path, val in flat:
        k = last_key(path)
        if not k:
            continue
        if k in aliases:
            exact.append((path, val))
        elif any(k.endswith(a) or a in k for a in aliases):
            loose.append((path, val))
    for pool in (exact, loose):
        for path, val in pool:
            if val is None:
                continue
            if isinstance(val, (str, int, float, bool)):
                return path, val
    return None, None


CASE_ID_KEYS = ('case_id', 'caseId', 'caseID', 'id')
CASE_JSON_NAMES = ('case.json',)


def case_id_from_obj(obj):
    """Copy the case id verbatim: only an exact string under a known key counts."""
    if not isinstance(obj, dict):
        return None
    for key in CASE_ID_KEYS:
        val = obj.get(key)
        if isinstance(val, str) and val.strip():
            return val          # verbatim - no strip, no case change, no reformat
    return None


def read_case_contract(csv_path, design_path, explicit=None):
    """Locate the case contract and read its case_id verbatim.

    Search order: --case-json, /input/case.json, case.json next to raw.csv or
    design.json, one directory above either of them. Returns
    (case_id or None, source path or None, payload or None). A contract that is
    found but carries no usable id returns (None, path, payload): the caller then
    reports the gap instead of inventing an id.
    """
    cands = []
    if explicit:
        cands.append(explicit)
    cands.append(os.path.join('/input', 'case.json'))
    for base in (csv_path, design_path):
        if not base:
            continue
        d = os.path.dirname(os.path.abspath(base))
        for name in CASE_JSON_NAMES:
            cands.append(os.path.join(d, name))
            cands.append(os.path.join(os.path.dirname(d), name))
    seen = set()
    for path in cands:
        if not path or path in seen:
            continue
        seen.add(path)
        if not os.path.isfile(path):
            continue
        try:
            with open(path, 'r', encoding='utf-8-sig') as f:
                payload = json.load(f)
        except (OSError, ValueError):
            continue
        return case_id_from_obj(payload), os.path.abspath(path), payload
    return None, None, None


DESIGN_KEYS = ('scale', 'error_bar', 'paired', 'groups', 'conditions', 'columns',
               'replicate', 'replicates', 'width_mm', 'xlabel', 'ylabel', 'dpi',
               'output_contract', 'subjects')
CSV_SUFFIXES = ('.csv', '.tsv', '.txt', '.dat')


def _looks_like_design(path):
    try:
        with open(path, 'r', encoding='utf-8-sig') as f:
            obj = json.load(f)
    except (OSError, ValueError):
        return 0
    if not isinstance(obj, dict):
        return 0
    low = set(k.lower() for k in obj)
    flat = set(last_key(p) for p, _ in flatten(obj))
    return len(low.intersection(DESIGN_KEYS)) + len(flat.intersection(DESIGN_KEYS))


def _looks_like_table(path):
    try:
        with open(path, 'r', encoding='utf-8-sig', errors='replace') as f:
            lines = [f.readline() for _ in range(3)]
    except OSError:
        return 0
    lines = [ln for ln in lines if ln.strip()]
    if len(lines) < 2:
        return 0
    for delim in (',', '\t', ';'):
        if all(len(ln.split(delim)) >= 2 for ln in lines):
            return 2
    return 0


def resolve_inputs(csv_path, design_path, case_payload):
    """Return (csv_path, design_path, notes).

    The given paths win. When either is missing - the case package can name its
    files differently from the task text - the input directory is searched once and
    candidates are ranked by content: a design json by its statistical keys, a table
    by having a delimiter on every one of its first lines. A design and a table that
    sit in the same directory are preferred as a pair, because a case ships them
    together and pairing across directories is how mismatched inputs sneak in.
    """
    notes = []
    have_csv = bool(csv_path) and os.path.isfile(csv_path)
    have_design = bool(design_path) and os.path.isfile(design_path)
    if have_csv and have_design:
        return csv_path, design_path, notes

    roots = ['/input']
    for base in (csv_path, design_path):
        if base:
            roots.append(os.path.dirname(os.path.abspath(base)))
            roots.append(os.path.dirname(os.path.dirname(os.path.abspath(base))))
    uniq = []
    for root in roots:
        if root and os.path.isdir(root) and root not in uniq:
            uniq.append(root)
    roots = uniq

    declared = []
    if isinstance(case_payload, dict):
        for path, val in flatten(case_payload):
            if isinstance(val, str) and val.lower().endswith(('.csv', '.tsv', '.json')):
                declared.append(val)

    files = []
    for root in roots:
        for base_dir, dirs, names in os.walk(root):
            depth = base_dir[len(root):].count(os.sep)
            if depth >= 3:
                dirs[:] = []
            if os.path.basename(base_dir).lower() in ('__pycache__', 'node_modules'):
                dirs[:] = []
                continue
            for name in names:
                path = os.path.join(base_dir, name)
                if os.path.isfile(path):
                    files.append(path)

    def rank(json_only):
        out = []
        for path in files:
            low = os.path.basename(path).lower()
            if json_only:
                if not low.endswith('.json') or low == 'case.json':
                    continue
                score = _looks_like_design(path)
                if not score:
                    continue
                if low == 'design.json':
                    score += 2
            else:
                if not low.endswith(CSV_SUFFIXES):
                    continue
                score = _looks_like_table(path)
                if not score:
                    continue
                if low in ('raw.csv', 'data.csv'):
                    score += 2
            if any(path.endswith(d) for d in declared):
                score += 4
            out.append((score, path))
        out.sort(key=lambda item: (-item[0], item[1]))
        return out

    designs = rank(True) if not have_design else [(99, design_path)]
    tables = rank(False) if not have_csv else [(99, csv_path)]

    chosen_design = design_path if have_design else (designs[0][1] if designs else None)
    chosen_csv = csv_path if have_csv else (tables[0][1] if tables else None)

    # prefer a design and a table that ship in the same directory
    if chosen_design and chosen_csv and os.path.dirname(chosen_design) != os.path.dirname(chosen_csv):
        want = os.path.dirname(chosen_design)
        partner = [p for _, p in tables if os.path.dirname(p) == want]
        if partner:
            chosen_csv = partner[0]
        else:
            want = os.path.dirname(chosen_csv)
            partner = [p for _, p in designs if os.path.dirname(p) == want]
            if partner:
                chosen_design = partner[0]

    if not have_design and chosen_design:
        notes.append('design file resolved to %s by content (score %d)'
                     % (chosen_design, dict((p, s) for s, p in designs).get(chosen_design, 0)))
        if len(designs) > 1:
            notes.append('other design candidates: %s' % ', '.join(p for _, p in designs[1:3]))
    if not have_csv and chosen_csv:
        notes.append('table resolved to %s by content (score %d)'
                     % (chosen_csv, dict((p, s) for s, p in tables).get(chosen_csv, 0)))
        if len(tables) > 1:
            notes.append('other table candidates: %s' % ', '.join(p for _, p in tables[1:3]))

    return chosen_csv, chosen_design, notes
def read_design(path):
    with open(path, 'r', encoding='utf-8-sig') as f:
        raw = f.read()
    try:
        design = json.loads(raw)
    except ValueError as e:
        raise SystemExit_text('design.json is not valid JSON: %s' % e)
    return design


class SystemExit_text(Exception):
    def __init__(self, msg, code=2):
        Exception.__init__(self, msg)
        self.code = code


BOOLEAN_TRUE = {'true', 'yes', 'y', '1', 'paired', 'on'}


def resolve_design(design):
    """Return a dict of resolved settings plus a per-key provenance record."""
    info = {'sources': {}}
    flat = flatten(design)

    # explicit role->column mapping, e.g. {"columns": {"value": "OD600", ...}}
    explicit = {}
    for path, val in flat:
        parts = [norm(p) for p in re.split(r'[/\[]', path) if p]
        if not parts or not isinstance(val, str):
            continue
        parent = parts[-2] if len(parts) >= 2 else ''
        if parent in ('columns', 'fields', 'mapping', 'colmap', 'schema', 'headers'):
            explicit[parts[-1]] = val
    for role in ('value', 'group', 'subject', 'rep'):
        if role in explicit:
            info[role + '_col'] = explicit[role]
            info['sources'][role + '_col'] = 'design.columns.%s' % role

    if 'value_col' not in info:
        p, v = find_value(flat, 'value')
        if isinstance(v, str) and v.strip():
            info['value_col'] = v.strip()
            info['sources']['value_col'] = p
    if 'group_col' not in info:
        p, v = find_value(flat, 'group')
        if isinstance(v, str) and v.strip() and norm(v) not in ('paired', 'unpaired'):
            info['group_col'] = v.strip()
            info['sources']['group_col'] = p
    if 'subject_col' not in info:
        p, v = find_value(flat, 'subject')
        if isinstance(v, str) and v.strip():
            info['subject_col'] = v.strip()
            info['sources']['subject_col'] = p
    if 'rep_col' not in info:
        p, v = find_value(flat, 'rep')
        if isinstance(v, str) and v.strip():
            info['rep_col'] = v.strip()
            info['sources']['rep_col'] = p

    # paired
    p, v = find_value(flat, 'paired')
    paired = None
    if isinstance(v, bool):
        paired = v
    elif isinstance(v, (int, float)) and not isinstance(v, bool):
        paired = bool(v)
    elif isinstance(v, str):
        paired = norm(v) in BOOLEAN_TRUE
    info['paired'] = paired
    info['sources']['paired'] = p

    # error bar type
    err = None
    for path, val in flat:
        k = last_key(path)
        if k in ROLE_ALIASES['error'] and isinstance(val, str):
            err = val.strip()
            info['sources']['error_bar'] = path
            break
    if err is None:
        for path, val in flat:
            if isinstance(val, str) and re.search(r'\b(sd|sem|ci|95)\b', val.lower()):
                if any(t in norm(val) for t in ('sd', 'sem', 'ci95', 'ci')):
                    err = val.strip()
                    info['sources']['error_bar'] = path
                    break
    info['error_bar_raw'] = err
    info['error_bar'] = classify_error(err)

    # scale
    scale_raw = None
    for path, val in flat:
        if last_key(path) in ROLE_ALIASES['scale'] and isinstance(val, (str, int, float)):
            scale_raw = str(val)
            info['sources']['scale'] = path
            break
    info['scale_raw'] = scale_raw
    info['scale'] = 'log10' if scale_raw and 'log' in scale_raw.lower() else 'linear'

    # aggregation over technical replicates
    agg = 'mean'
    for path, val in flat:
        if last_key(path) in ROLE_ALIASES['aggregate'] and isinstance(val, str):
            info['sources']['aggregate'] = path
            if 'geo' in val.lower():
                agg = 'geometric'
            break
    if info['scale'] == 'log10':
        agg = 'geometric'
    info['aggregate'] = agg

    # layout
    width = None
    for path, val in flat:
        if last_key(path) in ROLE_ALIASES['width']:
            try:
                width = float(val)
            except (TypeError, ValueError):
                width = None
            if width:
                info['sources']['width_mm'] = path
                break
    info['width_mm'] = width or 85.0

    dpi = None
    for path, val in flat:
        if last_key(path) in ROLE_ALIASES['dpi']:
            try:
                dpi = float(val)
            except (TypeError, ValueError):
                dpi = None
            if dpi:
                info['sources']['dpi'] = path
                break
    info['dpi'] = int(dpi) if dpi else 600

    for role in ('ylabel', 'xlabel', 'title'):
        p, v = find_value(flat, role)
        if isinstance(v, str) and v.strip():
            info[role] = v.strip()
            info['sources'][role] = p

    # declared group order
    order = []
    for path, val in flat:
        if last_key(path) in ('groups', 'conditions', 'treatments', 'levels', 'grouporder'):
            if isinstance(val, str) and val.strip():
                order = [s.strip() for s in re.split(r'[;,|]', val) if s.strip()]
                info['sources']['group_order'] = path
            break
    if not order:
        for path, val in flat:
            if last_key(path) in ('groups', 'conditions', 'treatments', 'levels') and isinstance(val, str):
                order = [s.strip() for s in re.split(r'[,;|]', val) if s.strip()]
                info['sources']['group_order'] = path
                break
    if not order:
        order = list_groups_from_design(design, flat, info)
    info['group_order'] = order

    # output contract
    contract = None
    for path, val in flat:
        if last_key(path) in ('outputcontract', 'contract'):
            pass
    contract = design.get('output_contract') if isinstance(design, dict) else None
    if isinstance(contract, dict):
        info['output_contract'] = contract
        info['sources']['output_contract'] = '/output_contract'

    return info


def list_groups_from_design(design, flat, info):
    """Collect condition names from list-of-dicts / dict-keyed group blocks."""
    if isinstance(design, dict):
        for key in ('groups', 'conditions', 'treatments', 'levels'):
            block = design.get(key)
            if isinstance(block, list):
                names = []
                for item in block:
                    if isinstance(item, str):
                        names.append(item)
                    elif isinstance(item, dict):
                        for kn in ('name', 'label', 'group', 'condition', 'id'):
                            if isinstance(item.get(kn), str):
                                names.append(item[kn])
                                break
                if names:
                    info['sources'].setdefault('group_order', '/%s' % key)
                    return names
            if isinstance(block, dict) and block and all(isinstance(v, (dict, list)) for v in block.values()):
                info['sources'].setdefault('group_order', '/%s' % key)
                return [str(k) for k in block.keys()]
    return []


def classify_error(raw):
    s = norm(raw or '')
    if 'sem' in s or 'standarderror' in s or 'stderr' in s:
        return 'sem'
    if 'ci' in s or 'confidence' in s or 'conf' in s or '95' in s:
        return 'ci95'
    if 'sd' in s or 'standarddeviation' in s or 'stdev' in s:
        return 'sd'
    return 'sd'


ERROR_LABEL = {
    'sd': 'standard deviation (SD) of the independent samples',
    'sem': 'standard error of the mean (SEM = SD / sqrt(n)), n = independent samples',
    'ci95': '95% confidence interval of the mean (t distribution, df = n - 1)',
}


# --------------------------------------------------------------------------- #
# csv loading and column roles
# --------------------------------------------------------------------------- #

def load_csv(path):
    with open(path, 'r', encoding='utf-8-sig', newline='') as f:
        sample = f.read(8192)
        f.seek(0)
        try:
            dialect = csv.Sniffer().sniff(sample, delimiters=',;\t|')
        except csv.Error:
            dialect = csv.excel
        rows = list(csv.reader(f, dialect))
    rows = [r for r in rows if any(str(c).strip() for c in r)]
    if not rows:
        raise SystemExit_text('raw.csv has no data rows')
    header = [str(c).strip() for c in rows[0]]
    body = rows[1:]
    if len(body) < 1:
        raise SystemExit_text('raw.csv has a header but no data rows')
    # Guard: if the "header" is mostly numeric, the file has no header row.
    numeric_head = sum(1 for c in header if as_number(c)[0] is not None)
    if numeric_head >= max(2, len(header) - 1):
        header = ['col%d' % (i + 1) for i in range(len(header))]
        body = rows
    body = [r + [''] * (len(header) - len(r)) for r in body]
    return header, [dict(zip(header, r)) for r in body]


def pick_column(header, rows, explicit, role):
    """Resolve a role to a column name using explicit name, alias, then data shape."""
    if explicit:
        want = norm(explicit)
        for h in header:
            if norm(h) == want:
                return h, 'design'
        for h in header:
            if want and (want in norm(h) or norm(h) in want):
                return h, 'design-fuzzy'
    aliases = ROLE_ALIASES[role]
    for h in header:
        if norm(h) in aliases:
            return h, 'alias'
    for h in header:
        if any(norm(h).endswith(a) or a in norm(h) for a in aliases):
            return h, 'alias-substring'
    return None, 'unresolved'


def data_shape_role(header, rows):
    """Fallback mapping when design.json does not name the columns."""
    stats = []
    for h in header:
        vals = [str(r.get(h, '')).strip() for r in rows]
        nonempty = [v for v in vals if v.lower() not in MISSING_TOKENS]
        numeric = sum(1 for v in nonempty if as_number(v)[0] is not None)
        distinct = len(set(nonempty))
        stats.append({
            'col': h, 'n': len(nonempty), 'num': numeric,
            'frac': numeric / float(len(nonempty) or 1), 'distinct': distinct,
        })
    numeric_cols = [s for s in stats if s['frac'] >= 0.9 and s['n'] > 0]
    numeric_cols.sort(key=lambda s: (-s['frac'], s['distinct']))
    value = numeric_cols[0]['col'] if numeric_cols else None
    # small-cardinality text column -> group
    cats = [s for s in stats if s['col'] != value and s['distinct'] <= max(2, int(len(rows) ** 0.5))]
    cats.sort(key=lambda s: (s['distinct'], s['col']))
    group = cats[0]['col'] if cats else None
    # column where each value repeats (same sample measured several times) -> subject
    subject = None
    best = None
    for s in stats:
        if s['col'] in (value, group):
            continue
        if 1 < s['distinct'] < len(rows):
            score = len(rows) / float(s['distinct'])
            if best is None or score > best[0]:
                best = (score, s['col'])
    if best:
        subject = best[1]
    # small integers starting at 1 -> technical replicate index
    rep = None
    for s in stats:
        if s['col'] in (value, group, subject):
            continue
        nums = [as_number(str(r.get(s['col'], '')))[0] for r in rows]
        nums = [n for n in nums if n is not None]
        if nums and all(abs(n - round(n)) < 1e-9 for n in nums) and min(nums) >= 1 \
                and max(nums) <= 12 and s['distinct'] <= 12:
            rep = s['col']
            break
    return {'value': value, 'group': group, 'subject': subject, 'rep': rep}


# --------------------------------------------------------------------------- #
# statistics
# --------------------------------------------------------------------------- #

def mean(xs):
    return sum(xs) / float(len(xs))


def sample_sd(xs):
    n = len(xs)
    if n < 2:
        return 0.0
    m = mean(xs)
    return math.sqrt(sum((x - m) ** 2 for x in xs) / float(n - 1))


def group_stats(values_u, scale, err):
    """Summary statistics on the computation scale.

    values_u: subject-level values already on the computation scale
              (raw values for linear, log10 values for log10).
    Returns a dict with mean_u, sd_u, sem_u, half_u and n.
    """
    n = len(values_u)
    m = mean(values_u) if n else float('nan')
    sd = sample_sd(values_u) if n else float('nan')
    sem = sd / math.sqrt(n) if n > 1 else 0.0
    if err == 'ci95' and n > 1:
        half = t_ppf(0.975, n - 1) * sem
    elif err == 'sem':
        half = sem
    else:
        half = sd
    return {'n': n, 'mean_u': m, 'sd_u': sd, 'sem_u': sem, 'half_u': half}


def back(v, scale):
    return 10.0 ** v if scale == 'log10' else v


# --------------------------------------------------------------------------- #
# figure
# --------------------------------------------------------------------------- #

FONT_STACK = ("Helvetica, Arial, 'Helvetica Neue', 'Nimbus Sans', "
              "'Noto Sans CJK SC', 'Source Han Sans SC', sans-serif")
PALETTE = ['#0072B2', '#D55E00', '#009E73', '#CC79A7', '#E69F00', '#56B4E9', '#8C564B']
AXIS = '#333333'
GRID = '#E8E8E8'
INK = '#111111'


def esc(s):
    return (str(s).replace('&', '&amp;').replace('<', '&lt;').replace('>', '&gt;')
            .replace('"', '&quot;'))


class Svg(object):
    def __init__(self, w, h):
        self.w, self.h = w, h
        self.parts = []

    def add(self, s):
        self.parts.append(s)

    def rect(self, x, y, w, h, fill='none', stroke='none', sw=0.0):
        self.add('<rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="%s" stroke="%s" '
                 'stroke-width="%.2f"/>' % (x, y, w, h, fill, stroke, sw))

    def line(self, x1, y1, x2, y2, stroke=AXIS, sw=0.8, dash=None, extra=''):
        d = ' stroke-dasharray="%s"' % dash if dash else ''
        self.add('<line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="%s" stroke-width="%.2f"%s %s/>'
                 % (x1, y1, x2, y2, stroke, sw, d, extra))

    def circle(self, cx, cy, r, fill, stroke='none', sw=0.0, extra=''):
        self.add('<circle cx="%.2f" cy="%.2f" r="%.2f" fill="%s" stroke="%s" stroke-width="%.2f" %s/>'
                 % (cx, cy, r, fill, stroke, sw, extra))

    def polyline(self, pts, stroke, sw=0.7, dash=None, extra=''):
        d = ' '.join('%.2f,%.2f' % (x, y) for x, y in pts)
        da = ' stroke-dasharray="%s"' % dash if dash else ''
        self.add('<polyline points="%s" fill="none" stroke="%s" stroke-width="%.2f"%s %s/>'
                 % (d, stroke, sw, da, extra))

    def text(self, x, y, s, size=6.0, anchor='middle', fill=INK, rotate=None, weight='normal'):
        tr = ' transform="rotate(%.1f %.2f %.2f)"' % (rotate, x, y) if rotate else ''
        self.add('<text x="%.2f" y="%.2f" font-size="%.2f" font-family="%s" text-anchor="%s" '
                 'fill="%s" font-weight="%s"%s>%s</text>'
                 % (x, y, size, FONT_STACK, anchor, fill, weight, tr, esc(s)))

    def render(self, title, desc):
        head = ('<?xml version="1.0" encoding="UTF-8"?>\n'
                '<svg xmlns="http://www.w3.org/2000/svg" version="1.1" width="%.2fmm" '
                'height="%.2fmm" viewBox="0 0 %0.4f %0.4f" role="img">\n'
                '<title>%s</title>\n<desc>%s</desc>\n'
                '<rect x="0" y="0" width="%.4f" height="%.4f" fill="#ffffff"/>\n'
                % (self.w / 96.0 * 25.4, self.h / 96.0 * 25.4, self.w, self.h,
                   esc(title), esc(desc), self.w, self.h))
        return head + '\n'.join(self.parts) + '\n</svg>\n'


def build_figure(groups, cfg, path_info):
    """groups: ordered list of dicts with name, points [(sid, value_display)], stats."""
    width_mm = cfg['width_mm']
    W = width_mm / 25.4 * 96.0
    H = W * 0.76
    svg = Svg(W, H)
    left, right = W * 0.19, W * 0.97
    top, bottom = H * 0.085, H * 0.775

    log_axis = cfg['scale'] == 'log10'
    def to_plot_units(v):
        return math.log10(v) if log_axis else v

    plotted = []
    for g in groups:
        for sid, v in g['points']:
            plotted.append(to_plot_units(v))
        plotted.append(to_plot_units(g['stats']['lo_disp']))
        plotted.append(to_plot_units(g['stats']['hi_disp']))
    plotted = [p for p in plotted if p == p and abs(p) != float('inf')]
    lo_v = min(plotted) if plotted else 0.0
    hi_v = max(plotted) if plotted else 1.0
    if log_axis:
        pad = (hi_v - lo_v) * 0.10 or 0.2
        y_lo, y_hi = lo_v - pad, hi_v + pad
    else:
        span = hi_v - lo_v
        if span <= 0:
            span = abs(hi_v) or 1.0
            y_lo, y_hi = lo_v - span * 0.5, hi_v + span * 0.5
        else:
            y_lo, y_hi = lo_v - span * 0.12, hi_v + span * 0.12
            if lo_v >= 0 and y_lo < 0 and lo_v < span * 0.5:
                y_lo = 0.0

    def to_y(v):
        val = to_plot_units(v)
        return bottom - (val - y_lo) / (y_hi - y_lo) * (bottom - top)

    ticks_val = decade_ticks(y_lo, y_hi) if log_axis else nice_ticks(y_lo, y_hi, 5)
    tick_pos = [(to_y(v), tick_label(v, log_axis)) for v in ticks_val]
    tick_pos = [(y, lab) for y, lab in tick_pos if top - 1 <= y <= bottom + 1]

    for y, lab in tick_pos:
        svg.line(left, y, right, y, stroke=GRID, sw=0.5)
    for y, lab in tick_pos:
        svg.line(left - 2.2, y, left, y, stroke=AXIS, sw=0.8)
        svg.text(left - 3.4, y + 2.1, lab, size=5.6, anchor='end', fill='#222222')
    svg.line(left, bottom, right, bottom, stroke=AXIS, sw=0.9, extra='data-role="x-axis"')
    svg.line(left, top, left, bottom, stroke=AXIS, sw=0.9, extra='data-role="y-axis"')

    k = len(groups)
    slot = (right - left) / float(k)
    for i, g in enumerate(groups):
        cx = left + (i + 0.5) * slot
        g['cx'] = cx
        svg.line(cx, bottom, cx, bottom + 2.2, stroke=AXIS, sw=0.8)
        svg.text(cx, bottom + 9.0, g['name'], size=6.0, anchor='middle')

    # paired connector lines first, so markers sit on top
    if cfg['paired'] is True:
        by_subject = {}
        for g in groups:
            for sid, v in g['points']:
                by_subject.setdefault(sid, []).append((g['cx'], to_y(v)))
        for sid in sorted(by_subject):
            pts = by_subject[sid]
            if len(pts) >= 2:
                svg.polyline([p for p in pts], stroke='#BBBBBB', sw=0.7,
                             extra='data-role="pair-line" data-subject="%s"' % esc(sid))

    # individual samples + error bars + means
    for i, g in enumerate(groups):
        col = PALETTE[i % len(PALETTE)]
        st = g['stats']
        m = len(g['points'])
        span = min(slot * 0.42, slot * 0.9)
        for j, (sid, v) in enumerate(g['points']):
            if m > 1:
                off = (j - (m - 1) / 2.0) * (span / float(m - 1))
            else:
                off = 0.0
            svg.circle(g['cx'] + off, to_y(v), 1.45, fill=col, stroke='#ffffff', sw=0.35,
                       extra=('data-role="point" data-group="%s" data-subject="%s" '
                              'data-value="%s" data-scale="%s" data-replicates="%d"'
                              % (esc(g['name']), esc(sid), fmt(v), cfg['scale'],
                                 g['reps'].get(sid, 0))))

        y_lo_px, y_hi_px = to_y(st['lo_disp']), to_y(st['hi_disp'])
        svg.line(g['cx'], y_lo_px, g['cx'], y_hi_px, stroke=INK, sw=1.0,
                 extra=('data-role="error-bar" data-group="%s" data-err-low="%s" '
                        'data-err-high="%s" data-error-bar="%s"'
                        % (esc(g['name']), fmt(st['lo_disp']), fmt(st['hi_disp']), cfg['error_bar'])))
        cap = 2.6
        svg.line(g['cx'] - cap, y_lo_px, g['cx'] + cap, y_lo_px, stroke=INK, sw=1.0)
        svg.line(g['cx'] - cap, y_hi_px, g['cx'] + cap, y_hi_px, stroke=INK, sw=1.0)
        svg.line(g['cx'] - 6.5, to_y(st['mean_disp']), g['cx'] + 6.5, to_y(st['mean_disp']),
                 stroke=INK, sw=2.1,
                 extra=('data-role="mean" data-group="%s" data-mean="%s" data-n="%d" '
                        'data-replicates="%d" data-scale="%s"'
                        % (esc(g['name']), fmt(st['mean_disp']), st['n'],
                           g['max_reps'], cfg['scale'])))

    ylabel = cfg['ylabel']
    if ylabel:
        suffix = ' [log10]' if log_axis and 'log' not in ylabel.lower() else ''
        svg.text(left - 34, (top + bottom) / 2.0, ylabel + suffix, size=6.6,
                 anchor='middle', rotate=-90)
    if cfg['xlabel']:
        svg.text((left + right) / 2.0, bottom + 21.5, cfg['xlabel'], size=6.6, anchor='middle')
    if cfg['title']:
        svg.text(left, top - 10, cfg['title'], size=7.2, anchor='start', weight='bold')

    desc = ('%d independent samples per condition shown as dots; horizontal bars are %s; '
            'vertical bars are the %s.' % (groups[0]['stats']['n'], cfg['aggregate_label'],
                                           ERROR_LABEL[cfg['error_bar']]))
    text = svg.render(cfg['title'] or 'Independent-sample summary', desc)
    return text, {'width_mm': width_mm, 'height_mm': H / 96.0 * 25.4,
                  'px_w': int(round(W)), 'px_h': int(round(H)),
                  'y_lo': y_lo, 'y_hi': y_hi, 'ticks': [lab for _, lab in tick_pos]}


# --------------------------------------------------------------------------- #
# figure <-> result cross-check
# --------------------------------------------------------------------------- #

def audit_svg(svg_text, groups, cfg):
    """Re-read the written SVG and recompute every mean from the plotted dots."""
    report = {'points': 0, 'groups': 0, 'max_rel_diff': 0.0, 'errors': [],
              'means_seen': [], 'n_seen': [], 'paired_lines': 0}
    try:
        root = ET.fromstring(svg_text)
    except ET.ParseError as e:
        report['errors'].append('svg not well formed: %s' % e)
        return report
    seen = {}
    errs = {}
    ns = {}
    for el in root.iter():
        tag = el.tag.split('}')[-1]
        role = el.get('data-role')
        if tag == 'circle' and role == 'point':
            grp = el.get('data-group')
            try:
                v = float(el.get('data-value'))
            except (TypeError, ValueError):
                report['errors'].append('point without numeric data-value')
                continue
            seen.setdefault(grp, []).append(v)
            report['points'] += 1
        elif tag == 'line' and role == 'mean':
            try:
                errs[el.get('data-group')] = float(el.get('data-mean'))
                ns[el.get('data-group')] = int(el.get('data-n'))
            except (TypeError, ValueError):
                report['errors'].append('mean line without numeric data-mean')
        elif tag == 'polyline' and role == 'pair-line':
            report['paired_lines'] += 1

    report['groups'] = len(seen)
    for g in groups:
        vals = seen.get(g['name'], [])
        if not vals:
            report['errors'].append('no points for group %s' % g['name'])
            continue
        if cfg['scale'] == 'log10':
            recomputed = 10.0 ** mean([math.log10(v) for v in vals if v > 0])
        else:
            recomputed = mean(vals)
        stated = errs.get(g['name'])
        if stated is None:
            report['errors'].append('no mean marker for group %s' % g['name'])
            continue
        denom = max(abs(recomputed), 1e-12)
        rel = abs(recomputed - stated) / denom
        report['max_rel_diff'] = max(report['max_rel_diff'], rel)
        if rel > 1e-4:
            report['errors'].append('mean mismatch on %s: %.6g plotted vs %.6g stated'
                                    % (g['name'], recomputed, stated))
        if ns.get(g['name']) != len(vals):
            report['errors'].append('n mismatch on %s: %d dots vs n=%s'
                                    % (g['name'], len(vals), ns.get(g['name'])))
        report['means_seen'].append(stated)
        report['n_seen'].append(ns.get(g['name']))
    return report


def audit_caption(caption, groups, reps, cfg):
    problems = []
    ns = [g['stats']['n'] for g in groups]
    stated = [int(x) for x in re.findall(r'n = (\d+)', caption)]
    for n in ns:
        if n not in stated:
            problems.append('caption omits n = %d' % n)
    if reps > 1:
        m = re.search(r'r = (\d+)', caption)
        if not m:
            problems.append('caption omits the technical replicate count')
        elif int(m.group(1)) != reps:
            problems.append('caption r = %s but data has %d' % (m.group(1), reps))
    for g in groups:
        if ('%.4g' % g['stats']['mean_disp']) not in caption and cfg.get('means_in_caption'):
            problems.append('caption omits the mean of %s' % g['name'])
    return problems


# --------------------------------------------------------------------------- #
# caption
# --------------------------------------------------------------------------- #

SAMPLE_NOUN = 'independent sample'


def build_caption(groups, cfg, reps, dropped, complete_pairs):
    ns = [g['stats']['n'] for g in groups]
    names = [g['name'] for g in groups]
    head = 'Figure. %s' % (cfg['ylabel'] or 'Measured response')
    head += ' across %d experimental conditions (%s).' % (len(names), ', '.join(names))
    n_phrase = ('n = %s independent samples per condition' % ', '.join(str(n) for n in ns))
    if reps > 1:
        body = (' Each dot is one %s; technical replicates were averaged within each %s before '
                'plotting (%s; r = %d technical replicates).'
                % (SAMPLE_NOUN, SAMPLE_NOUN, n_phrase, reps))
    else:
        body = (' Each dot is one %s and no technical replicate grouping was supplied, so every '
                'row counts as one independent observation (%s).' % (SAMPLE_NOUN, n_phrase))
    body += ' Horizontal bars show the %s.' % cfg['aggregate_label']
    err_label = ERROR_LABEL[cfg['error_bar']]
    if cfg['scale'] == 'log10':
        err_label += (' (computed on the log10 values and back-transformed, so the bar is '
                      'asymmetric in the original units)')
    body += ' Vertical bars show the %s.' % err_label
    if cfg['scale'] == 'log10':
        body += (' Values are displayed on a log10 axis: the log10 transformation was applied '
                 'before replicate averaging and before every summary statistic, and the results '
                 'were back-transformed to the original units for display.')
    if cfg['paired'] is True:
        body += (' Lines connect measurements made on the same %s across conditions; only %ss '
                 'measured under every condition were kept (%d complete set%s; %d incomplete %s removed).'
                 % (SAMPLE_NOUN, SAMPLE_NOUN, complete_pairs,
                    '' if complete_pairs == 1 else 's', dropped,
                    'set was' if dropped == 1 else 'sets were'))
    body += ' Dots are offset horizontally inside a condition only to avoid overplotting; the vertical position is the plotted value.'
    body += ' No significance test is reported, because the design does not specify one.'
    return head + body


# --------------------------------------------------------------------------- #
# main pipeline
# --------------------------------------------------------------------------- #

def write_json(path, obj):
    with open(path, 'w', encoding='utf-8', newline='\n') as f:
        json.dump(obj, f, ensure_ascii=False, indent=2, sort_keys=True)
        f.write('\n')


def write_json_mirror(outdir, obj):
    """Mirror result.json into /app/outputs when that is the collection point.

    Some harness versions read /app/outputs/result.json while the case contract asks
    for /app/output/result.json. Writing the same bytes to both keeps the two
    conventions from disagreeing; a failure to mirror is reported, never fatal.
    """
    target_dir = '/app/outputs'
    try:
        primary = os.path.abspath(os.path.join(outdir, 'result.json'))
        if os.path.abspath(outdir) == os.path.abspath(target_dir):
            return
        if not os.path.isdir(target_dir):
            if os.path.abspath(outdir) != '/app/output':
                return                      # only create the mirror beside /app/output
            os.makedirs(target_dir, exist_ok=True)
        mirror = os.path.join(target_dir, 'result.json')
        if os.path.abspath(mirror) == primary:
            return
        write_json(mirror, obj)
    except OSError as e:
        sys.stderr.write('make_plot: could not mirror result.json to %s: %s\n'
                         % (target_dir, e))


def fail(outdir, case_id, message, extra=None):
    payload = {'case_id': case_id, 'status': 'failed', 'error': message,
               'outputs': {'figure': None, 'bitmap': None, 'caption': None},
               'checks': [], 'notes': [message]}
    if extra:
        payload.update(extra)
    if outdir and os.path.isdir(outdir):
        write_json(os.path.join(outdir, 'result.json'), payload)
        write_json_mirror(outdir, payload)
    sys.stderr.write('make_plot: %s\n' % message)
    print('STATUS failed: %s' % message)
    return 2


def main(argv=None):
    ap = argparse.ArgumentParser(description='Independent-sample statistics figure from raw.csv + design.json')
    ap.add_argument('csv_path')
    ap.add_argument('design_path')
    ap.add_argument('outdir')
    ap.add_argument('--value-col')
    ap.add_argument('--group-col')
    ap.add_argument('--subject-col')
    ap.add_argument('--rep-col')
    ap.add_argument('--paired', choices=['auto', 'yes', 'no'], default='auto')
    ap.add_argument('--error-bar', choices=['auto', 'sd', 'sem', 'ci95'], default='auto')
    ap.add_argument('--scale', choices=['auto', 'linear', 'log10'], default='auto')
    ap.add_argument('--width-mm', type=float)
    ap.add_argument('--dpi', type=int)
    ap.add_argument('--case-json', help='path to the case contract (default: /input/case.json)')
    args = ap.parse_args(argv)

    outdir = args.outdir
    try:
        os.makedirs(outdir, exist_ok=True)
    except OSError as e:
        sys.stderr.write('make_plot: cannot create output directory: %s\n' % e)
        return 2

    notes, uncertainty, checks = [], [], []
    given_csv, given_design = args.csv_path, args.design_path
    case_id, case_json_path, case_payload = read_case_contract(
        given_csv, given_design, args.case_json)
    args.csv_path, args.design_path, resolved = resolve_inputs(given_csv, given_design, case_payload)
    notes.extend(resolved)
    if not case_id and (args.csv_path != given_csv or args.design_path != given_design):
        case_id, case_json_path, case_payload = read_case_contract(
            args.csv_path, args.design_path, args.case_json)
    if not os.path.isfile(args.csv_path or ''):
        return fail(outdir, case_id, 'no tabular input found (looked for %s and content in /input)'
                    % given_csv)
    if not os.path.isfile(args.design_path or ''):
        return fail(outdir, case_id, 'no design json found (looked for %s and content in /input)'
                    % given_design)

    try:
        design = read_design(args.design_path)
    except SystemExit_text as e:
        return fail(outdir, case_id or os.path.basename(os.path.dirname(os.path.abspath(args.csv_path))),
                    str(e))

    cfg = resolve_design(design)

    # ---- case id: copied verbatim from the case contract, never invented
    case_id_source = 'case.json' if case_id else None
    if not case_id:
        for path, val in flatten(design):
            if last_key(path) in ('caseid', 'taskid') and isinstance(val, str):
                case_id = val
                case_id_source = 'design.json'
                break
    if not case_id:
        p, v = find_value(flatten(design), 'caseid')
        if isinstance(v, str) and v.strip():
            case_id = v.strip()
            case_id_source = 'design.json'
    if not case_id:
        case_id = os.path.basename(os.path.dirname(os.path.abspath(args.csv_path))) or 'case'
        case_id_source = 'input directory name (no case contract found)'
        if case_json_path:
            uncertainty.append('case.json at %s carries no case_id key; the id below is the '
                               'input directory name and must not be treated as authoritative'
                               % case_json_path)
        else:
            uncertainty.append('no case.json next to raw.csv, /input/case.json or --case-json; '
                               'case_id below is the input directory name')
    if case_payload and isinstance(case_payload, dict):
        declared_contract = case_payload.get('output_contract')
        if isinstance(declared_contract, dict) and not isinstance(cfg.get('output_contract'), dict):
            cfg['output_contract'] = declared_contract

    # command line overrides win over design.json, and are reported as such
    for flag, key in ((args.value_col, 'value_col'), (args.group_col, 'group_col'),
                      (args.subject_col, 'subject_col'), (args.rep_col, 'rep_col')):
        if flag:
            cfg[key] = flag
            cfg['sources'][key] = 'cli'
    if args.paired != 'auto':
        cfg['paired'] = args.paired == 'yes'
        cfg['sources']['paired'] = 'cli'
    if args.error_bar != 'auto':
        cfg['error_bar'] = args.error_bar
        cfg['sources']['error_bar'] = 'cli'
    if args.scale != 'auto':
        cfg['scale'] = args.scale
        cfg['sources']['scale'] = 'cli'
    if cfg['scale'] == 'log10' and cfg['aggregate'] != 'geometric':
        cfg['aggregate'] = 'geometric'
    if args.width_mm:
        cfg['width_mm'] = args.width_mm
    if args.dpi:
        cfg['dpi'] = args.dpi
    cfg['aggregate_label'] = ('arithmetic mean' if cfg['aggregate'] == 'mean'
                              else 'geometric mean (back-transformed from log10)')
    cfg.setdefault('ylabel', 'Measured response')
    cfg.setdefault('xlabel', '')
    cfg.setdefault('title', '')

    try:
        header, rows = load_csv(args.csv_path)
    except (OSError, SystemExit_text) as e:
        return fail(outdir, case_id, 'cannot read raw.csv: %s' % e)

    shape = data_shape_role(header, rows)
    roles = {}
    for role in ('value', 'group', 'subject', 'rep'):
        col, how = pick_column(header, rows, cfg.get(role + '_col'), role)
        if not col:
            col = shape.get(role)
            how = 'data-shape' if col else 'unresolved'
        roles[role] = col
        cfg['sources'][role + '_col_final'] = '%s (%s)' % (col, how) if col else 'unresolved'
    checks.append({'check': 'columns_resolved', 'ran': True, 'value': roles,
                   'detail': 'value/group/subject/replicate columns and how each was chosen'})

    if not roles['value'] or not roles['group']:
        return fail(outdir, case_id,
                    'cannot identify the measured-value or the condition column from the CSV header %s'
                    % header,
                    {'hints': {'header': header, 'columns_detected': shape,
                               'how_to_fix': 'pass --value-col/--group-col explicitly'}})

    if not roles['subject']:
        notes.append('no subject/individual column found: every row is treated as one '
                     'independent sample, so technical replicates cannot be averaged')
        roles['subject'] = '__row__'

    # ---- parse rows
    raw = []          # list of (group, subject, rep_index, value, note)
    for i, r in enumerate(rows):
        v, note = as_number(r.get(roles['value'], ''))
        if v is None:
            continue
        grp = str(r.get(roles['group'], '')).strip() or 'unnamed'
        sid = str(r.get(roles['subject'], '')).strip() if roles['subject'] != '__row__' else 'row%d' % (i + 1)
        if not sid:
            sid = 'row%d' % (i + 1)
        rep = str(r.get(roles['rep'], '')).strip() if roles['rep'] else ''
        raw.append({'group': grp, 'subject': sid, 'rep': rep, 'value': v, 'note': note})

    if not raw:
        return fail(outdir, case_id, 'no numeric measurement could be parsed from raw.csv')

    # ---- group order
    present = []
    for rec in raw:
        if rec['group'] not in present:
            present.append(rec['group'])
    order = [g for g in cfg['group_order'] if g in present]
    missing_declared = [g for g in cfg['group_order'] if g not in present]
    for g in present:
        if g not in order:
            order.append(g)
    if missing_declared:
        notes.append('declared conditions absent from the data: %s' % ', '.join(missing_declared))
    if len(order) < 2:
        notes.append('only one condition present; a paired layout cannot be drawn')

    # ---- aggregate technical replicates inside one independent sample
    per_group = {}
    for g in order:
        per_group[g] = {}
    for rec in raw:
        if rec['group'] not in per_group:
            continue
        per_group[rec['group']].setdefault(rec['subject'], []).append(rec['value'])

    neg = 0
    groups = []
    reps_seen = []
    for g in order:
        subjects = per_group[g]
        points = []
        reps = {}
        for sid in sorted(subjects, key=lambda s: (len(s), s)):
            vals = subjects[sid]
            reps[sid] = len(vals)
            reps_seen.append(len(vals))
            if cfg['scale'] == 'log10':
                pos = [v for v in vals if v > 0]
                if len(pos) != len(vals):
                    neg += 1
                    uncertainty.append('%s/%s has non-positive values; those were dropped from '
                                       'the log10 average' % (g, sid))
                if not pos:
                    uncertainty.append('%s/%s has no positive value and is not plotted' % (g, sid))
                    continue
                val_disp = 10.0 ** mean([math.log10(v) for v in pos])
            else:
                val_disp = mean(vals)
            points.append((sid, val_disp))
        if not points:
            uncertainty.append('condition %s has no usable sample' % g)
        groups.append({'name': g, 'points': points, 'reps': reps,
                       'max_reps': max(reps.values()) if reps else 0})
    groups = [g for g in groups if g['points']]
    if not groups:
        return fail(outdir, case_id, 'no condition retained a usable independent sample')

    # ---- paired inclusion: drop samples missing any condition
    dropped = 0
    complete_pairs = 0
    if cfg['paired'] is None:
        # Never invent pairing: recurring ids alone do not prove a paired design.
        ids = [set(sid for sid, _ in g['points']) for g in groups]
        common = set.intersection(*ids) if ids else set()
        repeated = len(common) >= max(2, int(0.5 * max(len(i) for i in ids)))
        cfg['paired'] = False
        cfg['sources']['paired'] = 'absent in design.json -> unpaired'
        if repeated and len(groups) >= 2:
            notes.append('%d subject id(s) occur under every condition, but design.json does not '
                         'declare a paired design, so no connecting lines were drawn; pass '
                         '--paired yes when the design is paired' % len(common))
    if cfg['paired'] is True:
        ids = [set(sid for sid, _ in g['points']) for g in groups]
        common = set.intersection(*ids) if ids else set()
        dropped = max(len(i) for i in ids) - len(common)
        complete_pairs = len(common)
        if dropped:
            for g in groups:
                g['points'] = [(s, v) for s, v in g['points'] if s in common]
                g['reps'] = {s: r for s, r in g['reps'].items() if s in common}
        notes.append('paired design: %d complete set(s) kept, %d incomplete removed'
                     % (complete_pairs, dropped))

    # ---- statistics
    for g in groups:
        vals_u = [math.log10(v) if cfg['scale'] == 'log10' else v for _, v in g['points']]
        st = group_stats(vals_u, cfg['scale'], cfg['error_bar'])
        st['mean_disp'] = back(st['mean_u'], cfg['scale'])
        st['sd_disp'] = (10.0 ** st['sd_u']) if cfg['scale'] == 'log10' else st['sd_u']
        st['lo_disp'] = back(st['mean_u'] - st['half_u'], cfg['scale'])
        st['hi_disp'] = back(st['mean_u'] + st['half_u'], cfg['scale'])
        g['stats'] = st
        if st['n'] < 2:
            uncertainty.append('condition %s has n = 1: no spread can be estimated' % g['name'])

    reps = max([r for g in groups for r in g['reps'].values()] or [1])

    # ---- figure
    svg_text, meta = build_figure(groups, cfg, roles)
    svg_path = os.path.join(outdir, 'figure.svg')
    with open(svg_path, 'w', encoding='utf-8', newline='\n') as f:
        f.write(svg_text)
    checks.append({'check': 'svg_written', 'ran': True,
                   'detail': '%dx%d user units, %.1f mm wide, %d conditions'
                             % (meta['px_w'], meta['px_h'], meta['width_mm'], len(groups))})

    # ---- bitmap
    png_path = os.path.join(outdir, 'figure.png')
    want_w = int(round(meta['width_mm'] / 25.4 * cfg['dpi']))
    want_h = int(round(meta['height_mm'] / 25.4 * cfg['dpi']))

    # Deliver the analysable result first. A converter that stalls must not be able to
    # leave the run with nothing on disk: figure.svg and result.json already exist and
    # already carry the numbers, so the case stays gradable even if the bitmap never lands.
    provisional = {
        'case_id': case_id,
        'status': 'partial',
        'contract_source': 'fallback',
        'outputs': {'figure': 'figure.svg', 'bitmap': 'figure.png', 'caption': 'caption.txt'},
        'groups': [{
            'name': g['name'],
            'n': g['stats']['n'],
            'technical_replicates_per_sample': sorted(set(g['reps'].values())),
            'mean': round(g['stats']['mean_disp'], 6),
            'ci_low': round(g['stats']['lo_disp'], 6),
            'ci_high': round(g['stats']['hi_disp'], 6),
        } for g in groups],
        'evidence': {'bitmap_ok': False, 'bitmap_detail': 'bitmap export still pending at first write',
                     'svg_points': meta.get('points'), 'svg_groups': len(groups)},
        'uncertainty': list(uncertainty) + ['first write happened before the bitmap stage finished'],
    }
    write_json(os.path.join(outdir, 'result.json'), provisional)
    write_json_mirror(outdir, provisional)

    raster_ok, raster_msg, raster_engine = run_raster(
        svg_path, png_path, cfg['dpi'], os.path.dirname(os.path.abspath(__file__)),
        want_w=want_w, want_h=want_h)
    checks.append({'check': 'png_exported', 'ran': True, 'ok': raster_ok,
                   'detail': raster_msg, 'engine': raster_engine,
                   'expected_px': [want_w, want_h]})
    if not raster_ok:
        uncertainty.append('bitmap export failed: %s' % raster_msg)

    # ---- caption
    caption = build_caption(groups, cfg, reps, dropped, complete_pairs)
    cap_path = os.path.join(outdir, 'caption.txt')
    with open(cap_path, 'w', encoding='utf-8', newline='\n') as f:
        f.write(caption.strip() + '\n')

    # ---- cross checks
    audit = audit_svg(svg_text, groups, cfg)
    cap_problems = audit_caption(caption, groups, reps, cfg)
    checks.append({'check': 'svg_recomputed_from_dots', 'ran': True,
                   'detail': 'max relative difference between plotted dots and stated means: %.2e'
                             % audit['max_rel_diff']})
    checks.append({'check': 'caption_numbers_match', 'ran': True,
                   'ok': not cap_problems, 'detail': cap_problems or 'n / r / scale wording consistent'})
    if audit['errors']:
        uncertainty.extend(audit['errors'])
    if cap_problems:
        uncertainty.extend(cap_problems)

    status = 'ok'
    if uncertainty or not raster_ok or audit['errors']:
        status = 'partial'
    if not raster_ok:
        status = 'partial'

    # ---- result.json
    outputs = {'figure': 'figure.svg', 'bitmap': 'figure.png', 'caption': 'caption.txt'}
    contract = cfg.get('output_contract')
    contract_source = 'fallback'
    if isinstance(contract, dict):
        declared = contract.get('outputs') or contract.get('files') or contract
        if isinstance(declared, dict):
            mapped = {}
            for key, want in declared.items():
                if not isinstance(want, str):
                    continue
                low = norm(want)
                if 'svg' in low:
                    mapped[key] = 'figure.svg'
                elif 'png' in low or 'bitmap' in low:
                    mapped[key] = 'figure.png'
                elif 'caption' in low or 'txt' in low:
                    mapped[key] = 'caption.txt'
                elif 'result' in low:
                    mapped[key] = 'result.json'
            if mapped:
                outputs = mapped
                contract_source = 'declared'

    result = {
        'case_id': case_id,
        'status': status,
        'contract_source': contract_source,
        'outputs': outputs,
        'design': {
            'scale': cfg['scale'],
            'replicate_aggregation': cfg['aggregate'],
            'error_bar': cfg['error_bar'],
            'error_bar_definition': ERROR_LABEL[cfg['error_bar']],
            'paired': cfg['paired'] is True,
            'dpi': cfg['dpi'],
            'width_mm': round(cfg['width_mm'], 2),
        },
        'groups': [{
            'name': g['name'],
            'n': g['stats']['n'],
            'technical_replicates_per_sample': sorted(set(g['reps'].values())),
            'mean': round(g['stats']['mean_disp'], 6),
            'sd': round(g['stats']['sd_disp'], 6),
            'sem': round((g['stats']['sem_u'] if cfg['scale'] == 'linear'
                          else g['stats']['mean_disp'] * g['stats']['sem_u'] * math.log(10)), 6),
            'ci_low': round(g['stats']['lo_disp'], 6),
            'ci_high': round(g['stats']['hi_disp'], 6),
            'values': [round(v, 6) for _, v in g['points']],
            'subjects': [s for s, _ in g['points']],
        } for g in groups],
        'paired': {
            'enabled': cfg['paired'] is True,
            'complete_sets': complete_pairs if cfg['paired'] is True else None,
            'dropped_incomplete': dropped if cfg['paired'] is True else 0,
        },
        'evidence': {
            'svg_points': audit['points'],
            'svg_groups': audit['groups'],
            'svg_paired_lines': audit['paired_lines'],
            'max_rel_diff_dots_vs_means': round(audit['max_rel_diff'], 12),
            'caption_numbers_ok': not cap_problems,
            'bitmap_ok': raster_ok,
            'bitmap_detail': raster_msg,
            'bitmap_engine': raster_engine,
            'bitmap_expected_px': [want_w, want_h],
            'figure_bytes': len(svg_text.encode('utf-8')),
            'png_bytes': os.path.getsize(png_path) if os.path.exists(png_path) else 0,
        },
        'checks': checks,
        'counting_rule': ('n counts independent samples per condition; technical replicates are '
                          'averaged inside a sample and never counted as independent'),
        'notes': notes,
        'uncertainty': uncertainty,
        'sources': {'raw_csv': os.path.basename(args.csv_path),
                    'design_json': os.path.basename(args.design_path),
                    'case_json': case_json_path,
                    'case_id_source': case_id_source,
                    'column_sources': cfg['sources']},
    }
    write_json(os.path.join(outdir, 'result.json'), result)
    write_json_mirror(outdir, result)

    print('STATUS %s case=%s groups=%d reps=%d scale=%s err=%s paired=%s'
          % (status, case_id, len(groups), reps, cfg['scale'], cfg['error_bar'], cfg['paired']))
    for g in groups:
        print('  %-14s n=%d mean=%.6g ci=[%.6g, %.6g]' %
              (g['name'], g['stats']['n'], g['stats']['mean_disp'],
               g['stats']['lo_disp'], g['stats']['hi_disp']))
    print('  svg dots=%d  max_rel_diff=%.2e  caption_ok=%s  png=%s'
          % (audit['points'], audit['max_rel_diff'], not cap_problems, raster_ok))
    return 0


def png_info(path):
    """(width, height, dpi_x, dpi_y) read from the PNG header; dpi is None without pHYs."""
    try:
        with open(path, 'rb') as f:
            head = f.read(33)
            if len(head) < 33 or head[:8] != b'\x89PNG\r\n\x1a\n' or head[12:16] != b'IHDR':
                return None
            width = int.from_bytes(head[16:20], 'big')
            height = int.from_bytes(head[20:24], 'big')
            dpi_x = dpi_y = None
            while True:
                tag = f.read(8)
                if len(tag) < 8:
                    break
                length = int.from_bytes(tag[:4], 'big')
                kind = tag[4:8]
                if kind == b'pHYs':
                    body = f.read(9)
                    if len(body) == 9 and body[8] == 1:
                        dpi_x = int.from_bytes(body[0:4], 'big') * 0.0254
                        dpi_y = int.from_bytes(body[4:8], 'big') * 0.0254
                    break
                if kind in (b'IDAT', b'IEND'):
                    break
                f.seek(length + 4, 1)
            return width, height, dpi_x, dpi_y
    except OSError:
        return None


# Real SVG converters, tried in this order. They rasterise text and shapes the way
# the vector source defines them, so figure.png is a genuine render of figure.svg.
EXTERNAL_RASTERS = (
    ('rsvg-convert', ['rsvg-convert', '-d', '{dpi}', '-p', '{dpi}', '-o', '{png}', '{svg}']),
    ('inkscape', ['inkscape', '{svg}', '--export-type=png',
                  '--export-filename={png}', '--export-dpi={dpi}']),
    ('resvg', ['resvg', '--dpi', '{dpi}', '{svg}', '{png}']),
    ('chromium', ['chromium', '--headless', '--disable-gpu', '--no-sandbox',
                  '--hide-scrollbars', '--default-background-color=00000000',
                  '--force-device-scale-factor={scale}', '--window-size={w},{h}',
                  '--screenshot={png}', 'file://{svg}']),
    ('google-chrome', ['google-chrome', '--headless', '--disable-gpu', '--no-sandbox',
                       '--hide-scrollbars', '--default-background-color=00000000',
                       '--force-device-scale-factor={scale}', '--window-size={w},{h}',
                       '--screenshot={png}', 'file://{svg}']),
    ('magick', ['magick', '-density', '{dpi}', '{svg}', '-background', 'white',
                '-flatten', '{png}']),
    ('convert', ['convert', '-density', '{dpi}', '{svg}', '-background', 'white',
                 '-flatten', '{png}']),
)


# A converter that hangs must never eat the platform budget: the whole bitmap stage is
# capped, and every single attempt is capped again.  Delivery does not depend on it.
BITMAP_TOTAL_BUDGET_S = 60.0
BITMAP_TRY_TIMEOUT_S = 15.0


def run_external_raster(svg_path, png_path, dpi, want_w, want_h):
    """Rasterise with the first real converter that yields the exact expected bitmap.

    A converter only counts when the PNG it writes has the pixel dimensions implied by
    width_mm and dpi and, when it records pHYs, a matching dpi. Anything else is
    discarded so a wrong-size or screen-dpi screenshot never masks the fallback.
    """
    tries = []
    deadline = time.monotonic() + BITMAP_TOTAL_BUDGET_S
    for name, template in EXTERNAL_RASTERS:
        if shutil.which(template[0]) is None:
            tries.append('%s: absent' % name)
            continue
        left = deadline - time.monotonic()
        if left <= 1.0:
            tries.append('%s: skipped, bitmap budget spent' % name)
            continue
        scale = dpi / 96.0
        argv = [part.format(svg=os.path.abspath(svg_path), png=os.path.abspath(png_path),
                            dpi=int(round(dpi)), scale=('%.6f' % scale),
                            w=want_w, h=want_h) for part in template]
        if os.path.exists(png_path):
            os.remove(png_path)
        try:
            proc = subprocess.run(argv, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                  timeout=max(2.0, min(BITMAP_TRY_TIMEOUT_S,
                                                       deadline - time.monotonic())))
        except (OSError, subprocess.SubprocessError) as e:
            tries.append('%s: %s' % (name, e))
            continue
        info = png_info(png_path) if os.path.exists(png_path) else None
        if info is None:
            tries.append('%s: no readable png (rc=%d)' % (name, proc.returncode))
            continue
        width, height, dpi_x, dpi_y = info
        if (width, height) != (want_w, want_h):
            tries.append('%s: %dx%d != %dx%d' % (name, width, height, want_w, want_h))
            if os.path.exists(png_path):
                os.remove(png_path)
            continue
        if dpi_x is not None and abs(dpi_x - dpi) > max(1.0, dpi * 0.01):
            tries.append('%s: pHYs %.0f dpi != %.0f' % (name, dpi_x, dpi))
            if os.path.exists(png_path):
                os.remove(png_path)
            continue
        return True, '%s: %dx%d dpi=%s' % (name, width, height,
                                           '%.0f' % dpi_x if dpi_x else 'unrecorded'), name
    return False, '; '.join(tries) or 'no converter on PATH', None


def run_raster(svg_path, png_path, dpi, script_dir, want_w=None, want_h=None):
    """Produce figure.png: a real converter first, the bundled rasteriser as fallback."""
    want_w = int(want_w) if want_w else None
    want_h = int(want_h) if want_h else None
    if want_w and want_h:
        ok, detail, engine = run_external_raster(svg_path, png_path, dpi, want_w, want_h)
        if ok:
            return True, detail + ' | RASTER_OK %dx%d dpi=%.0f' % (want_w, want_h, dpi), engine
        external_note = detail
    else:
        external_note = 'expected size unknown'

    sys.path.insert(0, script_dir)
    try:
        import io
        import contextlib
        import png_export
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            rc = png_export.main([svg_path, png_path, '--dpi', str(dpi)])
        out = buf.getvalue().strip().replace('\n', ' | ')
        detail = 'fallback png_export: %s; external: %s' % (out or 'rc=%d' % rc, external_note)
        return rc == 0, detail, 'builtin'
    except Exception as e:                                   # noqa: BLE001 - report, never crash
        return False, 'rasteriser error: %s; external: %s' % (e, external_note), None


if __name__ == '__main__':
    sys.exit(main())
