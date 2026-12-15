"""
gds_read.py: minimal GDSII reader (boundaries only) for the report figures.

AI-assisted (Claude), per course AI policy.
Reads BOUNDARY polygons of one cell into {(layer, datatype): [N x 2 arrays in um]}.
No references are followed (the DEVICE cell of ormia_mic.gds holds the mask layers directly).
"""
import struct

import numpy as np


def _real8(b):
    """GDSII 8-byte real (excess-64, base 16)."""
    sign = -1.0 if b[0] & 0x80 else 1.0
    exp = (b[0] & 0x7F) - 64
    mant = int.from_bytes(b[1:8], "big") / 2.0 ** 56
    return sign * mant * 16.0 ** exp


def read_cell(path, cell="DEVICE"):
    data = open(path, "rb").read()
    i, dbu_um, name, in_cell = 0, 1e-3, None, False
    out, layer, dtype, xy, in_bnd = {}, None, None, None, False
    while i < len(data):
        n, rtype = struct.unpack(">HB", data[i:i + 3])
        body = data[i + 4:i + n]
        i += n
        if n == 0:
            break
        if rtype == 0x03:                                   # UNITS: user/db, meters/db
            dbu_um = _real8(body[8:16]) * 1e6
        elif rtype == 0x06:                                 # STRNAME
            name = body.rstrip(b"\0").decode()
            in_cell = name == cell
        elif rtype == 0x07:                                 # ENDSTR
            in_cell = False
        elif in_cell and rtype == 0x08:                     # BOUNDARY
            in_bnd, layer, dtype, xy = True, None, 0, None
        elif in_cell and in_bnd and rtype == 0x0D:
            layer = struct.unpack(">h", body)[0]
        elif in_cell and in_bnd and rtype == 0x0E:
            dtype = struct.unpack(">h", body)[0]
        elif in_cell and in_bnd and rtype == 0x10:          # XY
            v = np.array(struct.unpack(">%di" % (len(body) // 4), body), float).reshape(-1, 2) * dbu_um
            xy = v[:-1]                                     # last point repeats the first
        elif in_cell and in_bnd and rtype == 0x11:          # ENDEL
            out.setdefault((layer, dtype), []).append(xy)
            in_bnd = False
    return out


if __name__ == "__main__":
    import sys
    polys = read_cell(sys.argv[1] if len(sys.argv) > 1 else "ormia_mic.gds")
    for k, v in sorted(polys.items()):
        allp = np.vstack(v)
        print(k, len(v), "polygons; x %.1f..%.1f, y %.1f..%.1f" % (allp[:, 0].min(), allp[:, 0].max(),
                                                                     allp[:, 1].min(), allp[:, 1].max()))
