"""Extract the printed certificate (Appendix C) of the draft into JSON."""
import json, re, sys
from bbox_lines import page_lines

MINUS = '−'


def toint(s):
    return int(s.replace(MINUS, '-'))


def parse_token(tok):
    tok = tok.strip()
    if '^' in tok:
        r, t = tok.split('^')
        return [int(r), int(t)]
    return [int(tok), 0]


def main(html, out):
    pages = page_lines(html)
    lines = []
    for pi, ls in pages:
        if 14 <= pi <= 41:
            lines += ls
    # split into sections
    secs = {}
    cur = None
    for ln in lines:
        m = re.match(r'C\.(\d+)\.(\d) ', ln)
        if m:
            cur = (int(m.group(1)), int(m.group(2)))
            secs[cur] = []
            continue
        if re.match(r'C\.(\d+) ', ln):
            cur = None
            continue
        if cur:
            secs[cur].append(ln)
    Dmap = {5: -551, 6: -759, 7: -899, 8: -935}
    data = {}
    for sec, D in Dmap.items():
        # forms
        forms = []
        for ln in secs[(sec, 1)]:
            m = re.match(r'^(\d+) (\d+) (-?\d+) (\d+) (.*)$', ln)
            if not m:
                continue
            i, a, b, c = map(int, m.groups()[:4])
            reps = [tuple(map(int, x)) for x in re.findall(r'\((\d+), (\d+)\)', m.group(5))]
            forms.append({'i': i, 'form': [a, b, c], 'reps': reps})
        h = len(forms)
        # map
        rows = {}
        curi = None
        buf = ''
        for ln in secs[(sec, 2)]:
            if ln.startswith('i Tokens'):
                continue
            w = ln.split(' ')
            if re.fullmatch(r'\d+', w[0]) and len(w) > 1 and not w[1].startswith(';'):
                if curi is not None:
                    rows[curi] = buf
                curi = int(w[0]); buf = ' '.join(w[1:])
            else:
                buf += ' ' + ln
        rows[curi] = buf
        pmap = {}
        for i, txt in rows.items():
            txt = txt.replace(' ;', ';').strip()
            if D == -759:
                items = re.findall(r'\(([^)]*)\)|(–)', txt)
                toks = []
                for tri, dash in items:
                    if dash:
                        toks.append(None)
                    else:
                        toks.append([parse_token(x) for x in tri.split(',')])
            else:
                toks = [parse_token(x) for x in txt.split(';') if x.strip()]
            assert len(toks) == h - i, (D, i, len(toks), h - i, txt)
            pmap[i] = toks
        # catalog
        cat = {}
        text = ' '.join(l for l in secs[(sec, 3)] if not l.startswith('r Coefficient'))
        text = text.replace(MINUS, '-')
        for m in re.finditer(r'(\d+) \(([-\d, ]+)\) s = (\d+)(?:, ℓ = (\d+), g : \(([\d, ]+)\)|; excluded \(degree (\d+)\))', text):
            r = int(m.group(1))
            coeffs = [int(x) for x in m.group(2).replace(' ', '').split(',')]
            e = {'coeffs': coeffs, 's': int(m.group(3))}
            if m.group(4):
                e['ell'] = int(m.group(4)); e['g'] = [int(x) for x in m.group(5).split(',')]
            else:
                e['excluded_degree'] = int(m.group(6))
            assert r not in cat
            cat[r] = e
        assert sorted(cat) == list(range(1, len(cat) + 1)), (D, len(cat))
        data[str(D)] = {'h': h, 'forms': forms, 'map': {str(k): v for k, v in pmap.items()},
                        'catalog': {str(k): v for k, v in sorted(cat.items())}}
        print(D, 'h', h, 'rows', len(pmap), 'catalog', len(cat),
              'excluded', sum('excluded_degree' in v for v in cat.values()))
    json.dump(data, open(out, 'w'), indent=1)


main(sys.argv[1], sys.argv[2])
