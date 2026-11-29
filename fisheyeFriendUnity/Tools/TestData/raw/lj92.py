"""
lj92.py: lossless JPEG (ITU T.81 process 14, Huffman, predictor 1), the compression DNG uses for integer raw data.
The mirror of the C# LosslessJpeg (encode and decode).

  encode(samples)            samples: uint16 array (h, w, c); returns the JPEG bytes (SOF3, one DHT for all components)
  decode(data)               -> uint16 array (h, w, c)

Coding: each sample is predicted from the one to its left (first row), or above (first column), the very first from
2^(P-1); the difference (mod 2^16, as a signed number) is coded as its size category SSSS by Huffman and then SSSS
extra bits (none for SSSS 16, which is -32768). Huffman tables are built for each image from its own statistics
(Annex K.2, with the code lengths limited to 16 and no code of all ones).
"""
import numpy as np


def categories(diff):
    a = np.abs(diff.astype(np.int64))
    s = np.zeros(a.shape, np.int64)
    nz = a > 0
    s[nz] = np.floor(np.log2(a[nz])).astype(np.int64) + 1
    return s


def predict_diffs(img):
    """Differences to code, predictor 1 (left), rows after the first start from above. Arithmetic mod 2^16."""
    x = img.astype(np.int64)
    pred = np.empty_like(x)
    pred[:, 1:, :] = x[:, :-1, :]
    pred[1:, 0, :] = x[:-1, 0, :]
    pred[0, 0, :] = 32768
    d = (x - pred) & 0xFFFF
    return np.where(d >= 32768, d - 65536, d)


def huffman_lengths(freq):
    """Annex K.2: code sizes for 17 symbols (0..16) from their frequencies, limited to 16, with the reserved point."""
    freq = list(freq) + [1]                       # symbol 17: the reserved code point (removed afterwards)
    n = len(freq)
    codesize = [0] * n
    others = [-1] * n
    f = [v if v > 0 else 0 for v in freq]
    while True:
        # V1: least frequency > 0 (largest index on ties); V2: next least, different from V1
        v1 = -1
        for i in range(n):
            if f[i] > 0 and (v1 < 0 or f[i] <= f[v1]): v1 = i
        v2 = -1
        for i in range(n):
            if i != v1 and f[i] > 0 and (v2 < 0 or f[i] <= f[v2]): v2 = i
        if v2 < 0: break
        f[v1] += f[v2]; f[v2] = 0
        codesize[v1] += 1
        while others[v1] >= 0:
            v1 = others[v1]; codesize[v1] += 1
        others[v1] = v2
        codesize[v2] += 1
        while others[v2] >= 0:
            v2 = others[v2]; codesize[v2] += 1
    bits = [0] * 33
    for i in range(n):
        if codesize[i]: bits[codesize[i]] += 1
    # K.2 Adjust_BITS: limit to 16
    i = 32
    while i > 16:
        while bits[i] > 0:
            j = i - 2
            while bits[j] == 0: j -= 1
            bits[i] -= 2; bits[i - 1] += 1; bits[j + 1] += 2; bits[j] -= 1
        i -= 1
    while bits[i] == 0: i -= 1
    bits[i] -= 1                                   # remove the reserved code point
    # symbols sorted by code size (then by value), as the DHT lists them
    order = sorted([s for s in range(n - 1) if codesize[s] > 0], key=lambda s: (codesize[s], s))
    return bits[1:17], order


def canonical_codes(bits, huffval):
    codes = {}; code = 0; k = 0
    for length in range(1, 17):
        for _ in range(bits[length - 1]):
            codes[huffval[k]] = (code, length); code += 1; k += 1
        code <<= 1
    return codes


def encode(img):
    h, w, c = img.shape
    d = predict_diffs(img)
    s = categories(d)
    freq = np.bincount(s.ravel(), minlength=17)
    bits, huffval = huffman_lengths([int(v) for v in freq])
    codes = canonical_codes(bits, huffval)
    code_of = np.zeros(17, np.int64); len_of = np.zeros(17, np.int64)
    for sym, (cd, ln) in codes.items(): code_of[sym] = cd; len_of[sym] = ln
    s = s.ravel(); d = d.ravel()
    extra_len = np.where(s == 16, 0, s)
    extra = np.where(d < 0, d - 1, d) & ((1 << extra_len) - 1)
    # interleave: (huffman code, length), (extra bits, length) per sample
    vals = np.empty(2 * s.size, np.int64); lens = np.empty(2 * s.size, np.int64)
    vals[0::2] = code_of[s]; lens[0::2] = len_of[s]
    vals[1::2] = extra; lens[1::2] = extra_len
    out = bytearray()
    acc = 0; nacc = 0
    for v, ln in zip(vals.tolist(), lens.tolist()):
        if ln == 0: continue
        acc = (acc << ln) | v; nacc += ln
        while nacc >= 8:
            nacc -= 8; b = (acc >> nacc) & 0xFF
            out.append(b)
            if b == 0xFF: out.append(0)
        acc &= (1 << nacc) - 1
    if nacc:
        b = ((acc << (8 - nacc)) | ((1 << (8 - nacc)) - 1)) & 0xFF     # pad with ones
        out.append(b)
        if b == 0xFF: out.append(0)
    hdr = bytearray(b"\xFF\xD8")
    # DHT: one table (class 0, id 0)
    dht = bytes([0x00]) + bytes(bits) + bytes(huffval)
    hdr += b"\xFF\xC4" + (2 + len(dht)).to_bytes(2, "big") + dht
    # SOF3: precision 16, size, components 1..c with 1x1 sampling
    sof = bytes([16]) + h.to_bytes(2, "big") + w.to_bytes(2, "big") + bytes([c])
    for i in range(c): sof += bytes([i + 1, 0x11, 0])
    hdr += b"\xFF\xC3" + (2 + len(sof)).to_bytes(2, "big") + sof
    # SOS: all components, table 0; Ss = predictor 1, Se = 0, Ah/Al = 0
    sos = bytes([c]) + b"".join(bytes([i + 1, 0x00]) for i in range(c)) + bytes([1, 0, 0])
    hdr += b"\xFF\xDA" + (2 + len(sos)).to_bytes(2, "big") + sos
    return bytes(hdr) + bytes(out) + b"\xFF\xD9"


def decode(data):
    """A plain lossless JPEG decoder (enough for SOF3 with predictors 1-7, any components, no restarts)."""
    p = 2; tables = {}; sof = None; comps = None
    while True:
        assert data[p] == 0xFF; m = data[p + 1]; ln = int.from_bytes(data[p + 2:p + 4], "big"); seg = data[p + 4:p + 2 + ln]
        if m == 0xC4:
            q = 0
            while q < len(seg):
                tc_th = seg[q]; bits = list(seg[q + 1:q + 17]); n = sum(bits); vals = list(seg[q + 17:q + 17 + n])
                tables[tc_th & 0x0F] = canonical_codes(bits, vals); q += 17 + n
        elif m == 0xC3:
            prec = seg[0]; h = int.from_bytes(seg[1:3], "big"); w = int.from_bytes(seg[3:5], "big"); nc = seg[5]
            sof = (prec, h, w, nc)
        elif m == 0xDA:
            nc = seg[0]; comps = [seg[1 + 2 * i + 1] >> 4 for i in range(nc)]; pred = seg[1 + 2 * nc]; pt = seg[3 + 2 * nc] & 15
            p = p + 2 + ln; break
        p += 2 + ln
    prec, h, w, nc = sof
    # entropy data, unstuffed
    ent = bytearray(); q = p
    while q < len(data):
        b = data[q]
        if b == 0xFF:
            if data[q + 1] == 0: ent.append(0xFF); q += 2; continue
            break
        ent.append(b); q += 1
    bitstr = int.from_bytes(bytes(ent), "big"); nbits = len(ent) * 8; pos = 0
    decs = [{(ln_, cd): sym for sym, (cd, ln_) in tables[t].items()} for t in comps]
    out = np.zeros((h, w, nc), np.int64)
    def getbits(n):
        nonlocal pos
        v = (bitstr >> (nbits - pos - n)) & ((1 << n) - 1); pos += n; return v
    for y in range(h):
        for x in range(w):
            for ci in range(nc):
                code = 0; ln_ = 0
                while True:
                    code = (code << 1) | getbits(1); ln_ += 1
                    if (ln_, code) in decs[ci]: s = decs[ci][(ln_, code)]; break
                if s == 16: diff = 32768
                elif s == 0: diff = 0
                else:
                    v = getbits(s); diff = v if v >= (1 << (s - 1)) else v - (1 << s) + 1
                if y == 0 and x == 0: pv = 1 << (prec - pt - 1)
                elif y == 0: pv = out[y, x - 1, ci]
                elif x == 0: pv = out[y - 1, x, ci]
                else:
                    ra, rb, rc = out[y, x - 1, ci], out[y - 1, x, ci], out[y - 1, x - 1, ci]
                    pv = {1: ra, 2: rb, 3: rc, 4: ra + rb - rc, 5: ra + ((rb - rc) >> 1), 6: rb + ((ra - rc) >> 1), 7: (ra + rb) >> 1}[pred]
                out[y, x, ci] = (pv + diff) & 0xFFFF
    return out.astype(np.uint16)
