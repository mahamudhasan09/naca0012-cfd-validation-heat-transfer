"""Tiny readers for OpenFOAM ascii files (enough for this case, no extra packages)."""
import re, numpy as np

def _list_after(txt, start):
    """Parse an ascii list 'N\n(\n ... \n)' beginning at or after position start."""
    m = re.compile(r'(\d+)\s*\(').search(txt, start)
    n = int(m.group(1)); i = m.end()
    j = txt.index('\n)', i)
    return n, txt[i:j]

def read_points(path):
    n, body = _list_after(open(path).read(), 0)
    a = np.array(body.replace('(', ' ').replace(')', ' ').split(), float)
    return a.reshape(n, 3)

def read_labels(path):
    txt = open(path).read()
    hdr = txt.index('}')  # skip FoamFile header
    n, body = _list_after(txt, hdr)
    return np.array(body.split(), int)

def read_faces(path, start, count):
    txt = open(path).read(); hdr = txt.index('}')
    n, body = _list_after(txt, hdr)
    lines = body.strip().split('\n')[start:start+count]
    return [list(map(int, l[l.index('(')+1:l.index(')')].split())) for l in lines]

def read_field(path, patch=None):
    """Return internalField (or the 'value' of a patch) as a numpy array."""
    txt = open(path).read()
    if patch is None:
        k = txt.index('internalField')
    else:
        k = txt.index('value', re.search(r'\b%s\b\s*\{' % re.escape(patch), txt[txt.index('boundaryField'):]).start() + txt.index('boundaryField'))
    seg = txt[k:k+200]
    if 'nonuniform' not in seg.split(';')[0]:
        v = seg.split('uniform', 1)[1].split(';')[0].strip()
        return np.array(v.strip('()').split(), float)
    n, body = _list_after(txt, k)
    a = np.array(body.replace('(', ' ').replace(')', ' ').split(), float)
    return a.reshape(n, -1) if a.size != n else a

def read_dat(path):
    rows = []
    for l in open(path):
        if l.startswith('#') or not l.strip(): continue
        p = l.split()
        try: rows.append([float(x) for x in p])
        except ValueError: continue
    return np.array(rows)
