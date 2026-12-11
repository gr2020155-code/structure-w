"""Minimal FITS binary-table reader (no astropy): headers and BINTABLE columns as numpy arrays.
Reads bytes only; executes nothing from the file."""
import re
import numpy as np

CODES = {'L': ('i1', 1), 'B': ('u1', 1), 'I': ('>i2', 2), 'J': ('>i4', 4), 'K': ('>i8', 8), 'E': ('>f4', 4), 'D': ('>f8', 8), 'A': ('S', 1)}

def _header(buf, pos):
    cards = {}; order = []
    while True:
        block = buf[pos:pos + 2880]; pos += 2880
        if len(block) < 2880: raise ValueError('truncated header')
        for i in range(36):
            c = block[80 * i:80 * i + 80].decode('ascii', 'replace')
            key = c[:8].strip()
            if key == 'END': return cards, order, pos
            if c[8:10] == '= ':
                v = c[10:].split('/')[0].strip() if not c[10:].strip().startswith("'") else re.match(r"\s*'(.*?)'", c[10:]).group(1).strip()
                cards[key] = v; order.append(key)

def read(path):
    """Return list of HDUs: dict(header=..., columns={name: array}) for BINTABLE, header only otherwise."""
    buf = open(path, 'rb').read(); pos = 0; out = []
    while pos < len(buf):
        h, order, pos = _header(buf, pos)
        naxis = int(h.get('NAXIS', 0)); size = 1
        for k in range(1, naxis + 1): size *= int(h[f'NAXIS{k}'])
        if naxis == 0: size = 0
        bitpix = abs(int(h.get('BITPIX', 8)))
        nbytes = size * bitpix // 8 + int(h.get('PCOUNT', 0))
        hdu = dict(header=h)
        if h.get('XTENSION', '') == 'BINTABLE':
            nrow = int(h['NAXIS2']); fields = []
            for k in range(1, int(h['TFIELDS']) + 1):
                form = h[f'TFORM{k}'].strip(); m = re.match(r'(\d*)([LBIJKEDA])', form)
                rep = int(m.group(1) or 1); code, w = CODES[m.group(2)]
                name = h.get(f'TTYPE{k}', f'COL{k}').strip()
                fields.append((name, f'S{rep}' if code == 'S' else code, () if code == 'S' or rep == 1 else (rep,)))
            dt = np.dtype([(n, c, s) if s else (n, c) for n, c, s in fields])
            assert dt.itemsize == int(h['NAXIS1']), (dt.itemsize, h['NAXIS1'])
            arr = np.frombuffer(buf, dtype=dt, count=nrow, offset=pos)
            hdu['columns'] = {n: arr[n].astype(arr[n].dtype.newbyteorder('=')) if arr[n].dtype.kind in 'iuf' else arr[n] for n, _, _ in fields}
            hdu['units'] = {h.get(f'TTYPE{k}', '').strip(): h.get(f'TUNIT{k}', '') for k in range(1, int(h['TFIELDS']) + 1)}
        out.append(hdu)
        pos += (nbytes + 2879) // 2880 * 2880
    return out
