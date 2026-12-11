"""Поточное чтение all_columns_catalog.fits.gz (без astropy): нужные столбцы пар с параллаксами > 5 мсек и R_chance_align < 0,01 -> .npz.
Читает только байты; из файла ничего не выполняет."""
import gzip, re, sys
import numpy as np

CODES = {'L': ('i1', 1), 'B': ('u1', 1), 'I': ('>i2', 2), 'J': ('>i4', 4), 'K': ('>i8', 8), 'E': ('>f4', 4), 'D': ('>f8', 8), 'A': ('S', 1)}
WANT = ['ra1', 'dec1', 'ra2', 'dec2', 'parallax1', 'parallax2', 'parallax_error1', 'parallax_error2', 'pmra1', 'pmra2', 'pmdec1', 'pmdec2',
        'pmra_error1', 'pmra_error2', 'pmdec_error1', 'pmdec_error2', 'phot_g_mean_mag1', 'phot_g_mean_mag2', 'ruwe1', 'ruwe2', 'sep', 'sep_AU',
        'binary_type', 'R_chance_align', 'dr2_radial_velocity1', 'dr2_radial_velocity2', 'dr2_radial_velocity_error1', 'dr2_radial_velocity_error2']


def header(f):
    cards, order = {}, []
    while True:
        block = f.read(2880)
        if len(block) < 2880:
            raise ValueError('truncated header')
        for i in range(36):
            c = block[80 * i:80 * i + 80].decode('ascii', 'replace')
            key = c[:8].strip()
            if key == 'END':
                return cards, order
            if c[8:10] == '= ':
                rest = c[10:]
                v = re.match(r"\s*'(.*?)'", rest).group(1).strip() if rest.strip().startswith("'") else rest.split('/')[0].strip()
                cards[key] = v; order.append(key)


def main(src, dst):
    with gzip.open(src, 'rb') as f:
        h0, _ = header(f)
        naxis = int(h0.get('NAXIS', 0))
        if naxis:
            size = abs(int(h0['BITPIX'])) // 8
            for k in range(1, naxis + 1):
                size *= int(h0[f'NAXIS{k}'])
            f.read((size + 2879) // 2880 * 2880)
        h, _ = header(f)
        assert h.get('XTENSION') == 'BINTABLE'
        nrow, rowb = int(h['NAXIS2']), int(h['NAXIS1'])
        fields, units = [], {}
        for k in range(1, int(h['TFIELDS']) + 1):
            m = re.match(r'(\d*)([LBIJKEDA])', h[f'TFORM{k}'].strip())
            rep = int(m.group(1) or 1); code, _ = CODES[m.group(2)]
            name = h.get(f'TTYPE{k}', f'COL{k}').strip()
            units[name] = h.get(f'TUNIT{k}', '')
            fields.append((name, f'S{rep}' if code == 'S' else code, () if code == 'S' or rep == 1 else (rep,)))
        dt = np.dtype([(n, c, s) if s else (n, c) for n, c, s in fields])
        assert dt.itemsize == rowb, (dt.itemsize, rowb)
        names = [n for n, _, _ in fields]
        low = {n.lower(): n for n in names}
        got = {w: low[w.lower()] for w in WANT if w.lower() in low}
        print(f'Строк {nrow}, байт на строку {rowb}, столбцов {len(names)}')
        print('Все столбцы:', ', '.join(f'{n}[{units[n]}]' if units[n] else n for n in names))
        print('Нет из нужных:', [w for w in WANT if w not in got])
        keep = {w: [] for w in got}
        chunk = 100000; nkeep = 0
        for start in range(0, nrow, chunk):
            n = min(chunk, nrow - start)
            arr = np.frombuffer(f.read(n * rowb), dtype=dt, count=n)
            mask = (arr[got['parallax1']] > 5) & (arr[got['parallax2']] > 5)
            if 'R_chance_align' in got:
                mask &= arr[got['R_chance_align']] < 0.01
            for w, col in got.items():
                a = arr[col][mask]
                keep[w].append(a.astype(a.dtype.newbyteorder('=')) if a.dtype.kind in 'iuf' else a.copy())
            nkeep += int(mask.sum())
        print(f'Оставлено после ϖ > 5 мсек и R_chance_align < 0,01: {nkeep}')
        np.savez_compressed(dst, **{w: np.concatenate(v) for w, v in keep.items()})
        print('Единицы нужных:', {w: units[got[w]] for w in got})


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
