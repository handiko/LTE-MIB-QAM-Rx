"""LTE downlink 'centre-6-RB' receiver library (3GPP TS 36.211 / 36.212 / 36.331), normal cyclic prefix.

Used in GRC as a Python Module block with id `lte`. Pure numpy; pycrate optional (prints the MIB as ASN.1).
Sees the central 72 sub-carriers (1.08 MHz) of any LTE carrier at 1.92 MS/s:
  PSS/SSS -> physical cell ID, CRS -> channel per antenna port, PBCH -> MIB (bandwidth, PHICH, SFN, ports),
  PCFICH (when one of its REGs falls in the centre) -> CFI, and a blind classifier for the PDSCH resource
  blocks in the centre: transmission scheme (single port / transmit diversity / precoded rank 1 / blind
  rank 1) and modulation (QPSK / 16 / 64 / 256-QAM) per PRB pair, so each constellation can be displayed.
Tuning, filtering, resampling, FFT and sub-carrier selection are stock GNU Radio blocks."""
import numpy as np

FS = 1.92e6
NFFT = 128
SF_LEN = 1920
FRAME_LEN = 19200
CP = [10, 9, 9, 9, 9, 9, 9] * 2
SYM_START = np.concatenate(([0], np.cumsum([c + NFFT for c in CP])[:-1])).astype(int)
WIN_START = SYM_START + np.array(CP)
BACKOFF = 2
PSS_SYM = 6                                       # last symbol of slot 0 (and slot 10)
KEEP_OFFSET = 28                                  # stock Keep M in N: bins 28..100 after fftshift (73, DC = 36)
NSC = 72
FPOS = np.concatenate((np.arange(-36, 0), np.arange(1, 37))).astype(float)   # true bin of each used sub-carrier

# ----------------------------------------------------------------------------------- generic helpers
_gold_cache = {}


def gold(c_init, n):
    key = (int(c_init), int(n))
    v = _gold_cache.get(key)
    if v is not None:
        return v
    nc, tot = 1600, n + 1600
    x1 = np.zeros(tot + 31, np.uint8)
    x2 = np.zeros(tot + 31, np.uint8)
    x1[0] = 1
    x2[:31] = [(int(c_init) >> i) & 1 for i in range(31)]
    for i in range(tot):
        x1[i + 31] = x1[i + 3] ^ x1[i]
        x2[i + 31] = x2[i + 3] ^ x2[i + 2] ^ x2[i + 1] ^ x2[i]
    c = (x1[nc:nc + n] ^ x2[nc:nc + n]).astype(np.uint8)
    if len(_gold_cache) > 3000:
        _gold_cache.clear()
    _gold_cache[key] = c
    return c


def crc_remainder(bits, poly, L):
    bits = np.atleast_2d(bits).astype(np.int64)
    reg = np.zeros(bits.shape[0], np.int64)
    top, mask = 1 << (L - 1), (1 << L) - 1
    for i in range(bits.shape[1]):
        fb = ((reg & top) > 0).astype(np.int64) ^ bits[:, i]
        reg = ((reg << 1) & mask) ^ (fb * poly)
    return ((reg[:, None] >> np.arange(L - 1, -1, -1)) & 1).astype(np.uint8)


CRC16 = 0x1021


def bits_to_int(b):
    v = 0
    for x in b:
        v = (v << 1) | int(x)
    return v


_POLY = (0x6D, 0x4F, 0x57)


def _parity(x):
    return bin(x).count('1') & 1


def conv_encode(bits):
    bits = list(bits)
    sr = 0
    for b in bits[-6:]:
        sr = (sr << 1) | b
    out = []
    for b in bits:
        sr = ((sr << 1) | b) & 0x7F
        out += [_parity(sr & p) for p in _POLY]
    return np.array(out, np.uint8)


_NS = np.arange(64)
_P0 = _NS >> 1
_P1 = _P0 | 32
_S0 = np.array([[1 - 2 * _parity((((p << 1) | (ns & 1)) & 0x7F) & q) for q in _POLY] for ns, p in zip(_NS, _P0)], float)
_S1 = np.array([[1 - 2 * _parity((((p << 1) | (ns & 1)) & 0x7F) & q) for q in _POLY] for ns, p in zip(_NS, _P1)], float)


def viterbi_tb(llr):
    llr = np.atleast_2d(llr)
    H, n3 = llr.shape
    L = n3 // 3
    r = llr.reshape(H, L, 3)
    W = min(L, 96)
    ext = np.concatenate((r[:, L - W:], r, r[:, :W]), axis=1)
    T = ext.shape[1]
    M = np.zeros((H, 64))
    dec = np.zeros((T, H, 64), bool)
    for t in range(T):
        m0 = M[:, _P0] + ext[:, t] @ _S0.T
        m1 = M[:, _P1] + ext[:, t] @ _S1.T
        d = m1 > m0
        dec[t] = d
        M = np.where(d, m1, m0)
        M -= M.max(axis=1, keepdims=True)
    st = np.argmax(M, axis=1)
    bits = np.zeros((H, T), np.uint8)
    hidx = np.arange(H)
    for t in range(T - 1, -1, -1):
        bits[:, t] = st & 1
        st = (st >> 1) | (dec[t, hidx, st].astype(int) << 5)
    return bits[:, W:W + L]


_PERM_CC = [1, 17, 9, 25, 5, 21, 13, 29, 3, 19, 11, 27, 7, 23, 15, 31,
            0, 16, 8, 24, 4, 20, 12, 28, 2, 18, 10, 26, 6, 22, 14, 30]
_rm_cache = {}


def rm_conv_map(D, E):
    key = (D, E)
    if key in _rm_cache:
        return _rm_cache[key]
    nrows = (D - 1) // 32 + 1
    nd = nrows * 32 - D
    w = []
    for s in range(3):
        for j in range(32):
            for i in range(nrows):
                pos = i * 32 + _PERM_CC[j]
                w.append(-1 if pos < nd else (pos - nd) * 3 + s)
    w = [x for x in w if x >= 0]
    idx = np.array([w[k % len(w)] for k in range(E)])
    _rm_cache[key] = idx
    return idx


def rm_conv_rx(llr_e, D):
    llr_e = np.atleast_2d(llr_e)
    idx = rm_conv_map(D, llr_e.shape[1])
    out = np.zeros((llr_e.shape[0], 3 * D))
    for h in range(llr_e.shape[0]):
        np.add.at(out[h], idx, llr_e[h])
    return out


def sfbc_eq(ya, yb, h0a, h0b, h1a, h1b):
    """Exact 2x2 solve of one SFBC pair: ya = h0a x0 - h1a x1*, yb = h0b x1 + h1b x0*.
    Returns (x0, x1, noise gain v0, v1)."""
    a, b, c, d = h0a, -h1a, np.conj(h1b), np.conj(h0b)
    det = a * d - b * c
    det = np.where(np.abs(det) < 1e-15, 1e-15, det)
    x0 = (d * ya - b * np.conj(yb)) / det
    x1 = np.conj((-c * ya + a * np.conj(yb)) / det)
    v0 = (np.abs(d) ** 2 + np.abs(b) ** 2) / np.abs(det) ** 2
    v1 = (np.abs(c) ** 2 + np.abs(a) ** 2) / np.abs(det) ** 2
    return x0, x1, v0, v1


def txd_eq(y, H, ports):
    """Transmit-diversity combining of a RE sequence y (len divisible by 2 / 4) with per-port channels
    H (4, len). Returns (symbols, noise gain)."""
    n = len(y)
    z = np.empty(n, complex)
    v = np.empty(n)
    if ports == 2:
        x0, x1, v0, v1 = sfbc_eq(y[0::2], y[1::2], H[0, 0::2], H[0, 1::2], H[1, 0::2], H[1, 1::2])
        z[0::2], z[1::2], v[0::2], v[1::2] = x0, x1, v0, v1
    else:                                       # SFBC-FSTD: (4i, 4i+1) on ports 0/2, (4i+2, 4i+3) on ports 1/3
        for off, (pa, pb) in ((0, (0, 2)), (2, (1, 3))):
            ia, ib = np.arange(off, n, 4), np.arange(off + 1, n, 4)
            x0, x1, v0, v1 = sfbc_eq(y[ia], y[ib], H[pa, ia], H[pa, ib], H[pb, ia], H[pb, ib])
            z[ia], z[ib], v[ia], v[ib] = x0, x1, v0, v1
    return z * np.sqrt(2), v * 2


def qpsk_llr(z):
    out = np.empty(2 * len(z))
    out[0::2] = z.real
    out[1::2] = z.imag
    return out


# ----------------------------------------------------------------------------------- PSS / SSS
PSS_ROOT = [25, 29, 34]


def pss_seq(nid2):
    u = PSS_ROOT[nid2]
    n = np.arange(62)
    d = np.where(n < 31, np.exp(-1j * np.pi * u * n * (n + 1) / 63), np.exp(-1j * np.pi * u * (n + 1) * (n + 2) / 63))
    return d


def seq62_to_72(d):
    """62-long PSS/SSS sequence -> 72 used sub-carriers (5 empty on each side)."""
    x = np.zeros(72, complex)
    x[5:67] = d
    return x


def pss_time(nid2, cp=9):
    bins = np.zeros(NFFT, complex)
    k = np.concatenate((np.arange(-31, 0), np.arange(1, 32)))
    bins[k % NFFT] = pss_seq(nid2)
    v = np.fft.ifft(bins) * NFFT
    t = np.concatenate((v[-cp:], v))
    return t / np.sqrt(np.sum(np.abs(t) ** 2))


def _mseq(taps, n=31):
    x = [0, 0, 0, 0, 1]
    while len(x) < n:
        i = len(x) - 5
        x.append(sum(x[i + t] for t in taps) % 2)
    return 1 - 2 * np.array(x[:n])


_ST = _mseq((2, 0))
_CT = _mseq((3, 0))
_ZT = _mseq((4, 2, 1, 0))


def sss_seq(nid1, nid2, sf5):
    qp = nid1 // 30
    q = (nid1 + qp * (qp + 1) // 2) // 30
    mp = nid1 + q * (q + 1) // 2
    m0 = mp % 31
    m1 = (m0 + mp // 31 + 1) % 31
    n = np.arange(31)
    s0, s1 = _ST[(n + m0) % 31], _ST[(n + m1) % 31]
    c0, c1 = _CT[(n + nid2) % 31], _CT[(n + nid2 + 3) % 31]
    z0, z1 = _ZT[(n + m0 % 8) % 31], _ZT[(n + m1 % 8) % 31]
    d = np.empty(62)
    if not sf5:
        d[0::2], d[1::2] = s0 * c0, s1 * c1 * z0
    else:
        d[0::2], d[1::2] = s1 * c0, s0 * c1 * z1
    return d


_SSS_BANK = {}


def sss_bank(nid2):
    if nid2 not in _SSS_BANK:
        _SSS_BANK[nid2] = np.array([[sss_seq(n1, nid2, h) for h in (0, 1)] for n1 in range(168)])   # (168, 2, 62)
    return _SSS_BANK[nid2]


# ----------------------------------------------------------------------------------- CRS
def crs_positions(pci, port, ns, l):
    """Window column indices (0..71) and CRS values of `port` in slot ns, symbol l (of the slot), or None."""
    vs = pci % 6
    if port in (0, 1):
        if l == 0:
            v = 0 if port == 0 else 3
        elif l == 4:
            v = 3 if port == 0 else 0
        else:
            return None
    else:
        if l != 1:
            return None
        v = 3 * (ns % 2) + (0 if port == 2 else 3)
    cols = 6 * np.arange(12) + (v + vs) % 6
    c = gold(1024 * (7 * (ns + 1) + l + 1) * (2 * pci + 1) + 2 * pci + 1, 2 * 220)
    m = np.arange(12) + 104                           # centre 6 RBs <-> m' = 104 .. 115 for any bandwidth
    val = ((1 - 2.0 * c[2 * m]) + 1j * (1 - 2.0 * c[2 * m + 1])) / np.sqrt(2)
    return cols, val


_crs_cache = {}


def crs_table(pci, port):
    """[(t (0..139), cols, values)] for one frame."""
    key = (pci, port)
    if key not in _crs_cache:
        out = []
        for ns in range(20):
            for l in range(7):
                r = crs_positions(pci, port, ns, l)
                if r is not None:
                    out.append((ns * 7 + l, r[0], r[1]))
        _crs_cache[key] = out
    return _crs_cache[key]


def crs_mask(pci, ports):
    """(140, 72) bool: REs used by CRS of `ports` antenna ports."""
    m = np.zeros((140, NSC), bool)
    for p in range(ports):
        for t, cols, _ in crs_table(pci, p):
            m[t, cols] = True
    return m


def chest(G, pci, port):
    """Frame-wide channel estimate for one CRS port: common phase drift, per-pilot-sub-carrier average,
    interpolation over the true bin positions, common linear trend in time. Returns (H (140,72), nvar, power)."""
    tab = crs_table(pci, port)
    t = np.concatenate([np.full(12, tt) for tt, _, _ in tab]).astype(float)
    k = np.concatenate([c for _, c, _ in tab])
    h = np.concatenate([G[tt, c] * np.conj(v) for tt, c, v in tab])
    # drift: consecutive pilots on the same sub-carrier
    acc, dts = 0j, []
    for q in np.unique(k):
        sel = np.where(k == q)[0]
        acc += np.sum(h[sel[1:]] * np.conj(h[sel[:-1]]))
        dts.append(np.mean(np.diff(t[sel])) if len(sel) > 1 else 7)
    w = np.angle(acc) / np.mean(dts)
    hd = h * np.exp(-1j * w * t)
    kp = np.unique(k)
    Hk = np.array([hd[k == q].mean() for q in kp])
    fp = FPOS[kp]
    beta = np.angle(np.sum(Hk[1:] * np.conj(Hk[:-1]) ** 1)) / np.mean(np.diff(fp))
    Rk = Hk * np.exp(-1j * beta * fp)
    R = np.interp(FPOS, fp, Rk.real) + 1j * np.interp(FPOS, fp, Rk.imag)
    for side in (FPOS < fp[0], FPOS > fp[-1]):
        if np.any(side):
            a, b = (0, 1) if side[0] else (-2, -1)
            sl = (Rk[b] - Rk[a]) / (fp[b] - fp[a])
            R[side] = Rk[a] + sl * (FPOS[side] - fp[a])
    Hf = R * np.exp(1j * beta * FPOS)
    idx = np.searchsorted(kp, k)
    ratio = hd / Hk[idx]
    tm = t.mean()
    A = np.vstack((np.ones(len(t)), t - tm)).T
    coef = np.linalg.lstsq(A, ratio, rcond=None)[0]
    fit = (coef[0] + coef[1] * (t - tm)) * Hk[idx]
    nvar = max(np.sum(np.abs(hd - fit) ** 2) / max(len(h) - len(kp) - 2, 1), 1e-12)
    tt = np.arange(140)[:, None]
    H = (coef[0] + coef[1] * (tt - tm)) * Hf[None, :] * np.exp(1j * w * tt)
    return H, nvar, float(np.mean(np.abs(Hk) ** 2))


# ----------------------------------------------------------------------------------- PBCH / MIB
def cpe_correct(G, H, pci, ports):
    """Common phase error per OFDM symbol (RTL phase noise, residual CFO wobble): measured on every CRS symbol
    against the frame-wide channel model, interpolated to all 140 symbols and folded into H (in place)."""
    ts, ph = [], []
    for t in range(140):
        acc = 0j
        for p in range(ports):
            for tt, cols, val in crs_by_t(pci, p).get(t, ()):
                acc += np.vdot(H[p][t, cols] * val, G[t, cols])
        if acc != 0:
            ts.append(t)
            ph.append(np.angle(acc))
    if len(ts) < 2:
        return
    ph = np.unwrap(ph)
    phi = np.interp(np.arange(140), ts, ph)
    rot = np.exp(1j * phi)[:, None]
    for p in range(ports):
        H[p] = H[p] * rot


_crs_t_cache = {}


def crs_by_t(pci, port):
    key = (pci, port)
    if key not in _crs_t_cache:
        d = {}
        for t, cols, val in crs_table(pci, port):
            d.setdefault(t, []).append((t, cols, val))
        _crs_t_cache[key] = d
    return _crs_t_cache[key]


def pbch_re(pci):
    """(t, col) of the 240 PBCH REs of subframe 0 (slot 1, symbols 0..3), k first then l."""
    out = []
    for l in range(4):
        for j in range(NSC):
            if l in (0, 1) and (j - pci % 6) % 3 == 0:
                continue
            out.append((7 + l, j))
    return out


CRC_MASK = {1: np.zeros(16, np.uint8), 2: np.ones(16, np.uint8), 4: np.array([0, 1] * 8, np.uint8)}
BW_RB = [6, 15, 25, 50, 75, 100]


def parse_mib(b):
    b = [int(x) for x in b]
    return {'n_rb': BW_RB[bits_to_int(b[0:3])], 'phich_dur': ['normal', 'extended'][b[3]],
            'phich_res': ['1/6', '1/2', '1', '2'][bits_to_int(b[4:6])], 'sfn8': bits_to_int(b[6:14]),
            'sib1_br': bits_to_int(b[14:19]), 'si_unchanged_br': b[19], 'spare': b[20:24]}


def mib_asn(bits):
    try:
        from pycrate_asn1dir import RRCLTE
        M = RRCLTE.EUTRA_RRC_Definitions.BCCH_BCH_Message
        v = bits_to_int(bits)
        M.from_uper(v.to_bytes(3, 'big'))
        return M.to_asn1()
    except Exception:
        return None


# ----------------------------------------------------------------------------------- PCFICH
CFI_CW = [np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]][i] * 11)[:32] for i in range(3)]


def pcfich_regs(pci, n_rb):
    """For each of the 4 PCFICH quadruplets: start sub-carrier k (carrier-wide) of its REG in symbol 0."""
    kbar = 6 * (pci % (2 * n_rb))
    return [(kbar + (i * n_rb // 2) * 6) % (12 * n_rb) for i in range(4)]


# ----------------------------------------------------------------------------------- precoders
CB2 = np.array([[1, 1], [1, -1], [1, 1j], [1, -1j]]) / np.sqrt(2)
_U4 = [[1, -1, -1, -1], [1, -1j, 1, 1j], [1, 1, -1, 1], [1, 1j, 1, -1j],
       [1, (-1 - 1j) / np.sqrt(2), -1j, (1 - 1j) / np.sqrt(2)], [1, (1 - 1j) / np.sqrt(2), 1j, (-1 - 1j) / np.sqrt(2)],
       [1, (1 + 1j) / np.sqrt(2), -1j, (-1 + 1j) / np.sqrt(2)], [1, (-1 + 1j) / np.sqrt(2), 1j, (1 + 1j) / np.sqrt(2)],
       [1, -1, 1, 1], [1, -1j, -1, -1j], [1, 1, 1, -1], [1, 1j, -1, 1j],
       [1, -1, -1, 1], [1, -1, 1, -1], [1, 1, -1, -1], [1, 1, 1, 1]]


def _cb4():
    out = []
    for u in _U4:
        u = np.array(u, complex)[:, None]
        W = np.eye(4) - 2 * (u @ u.conj().T) / (u.conj().T @ u)[0, 0]
        out.append(W[:, 0] / 2)
    return np.array(out)


CB4 = _cb4()

# ----------------------------------------------------------------------------------- QAM
QAM_M = [4, 16, 64, 256]


def qam_levels(M):
    m = int(np.sqrt(M))
    lv = np.arange(-(m - 1), m, 2, dtype=float)
    return lv / np.sqrt(2 * (M - 1) / 3)


QAM_LV = {M: qam_levels(M) for M in QAM_M}
QAM_FLOOR = {M: 2 * (QAM_LV[M][1] - QAM_LV[M][0]) ** 2 / 12 for M in QAM_M}
QAM_NAME = {4: 'QPSK', 16: '16QAM', 64: '64QAM', 256: '256QAM'}


def qam_slice(z, M):
    lv = QAM_LV[M]
    d = lv[1] - lv[0]
    hi = len(lv) - 1
    re = np.rint((z.real - lv[0]) * (1 / d))
    im = np.rint((z.imag - lv[0]) * (1 / d))
    np.clip(re, 0, hi, out=re)
    np.clip(im, 0, hi, out=im)
    return (re * d + lv[0]) + 1j * (im * d + lv[0])


def qam_fit(z, M, it=3):
    """Decision-directed complex gain fit to M-QAM. Returns (normalised symbols, EVM (linear))."""
    z = z / (np.sqrt(np.mean(np.abs(z) ** 2)) + 1e-12)
    for _ in range(it):
        q = qam_slice(z, M)
        g = np.vdot(q, z) / (np.vdot(q, q).real + 1e-12)
        z = z / (g + 1e-12)
    q = qam_slice(z, M)
    return z, float(np.mean(np.abs(z - q) ** 2))


def qam_fit_rows(Z, W, M, it=3):
    """Row-wise qam_fit for a padded matrix Z with validity mask W."""
    n = W.sum(1)
    rms = np.sqrt((np.abs(Z) ** 2 * W).sum(1) / n)
    Z = Z / (rms[:, None] + 1e-12)
    for _ in range(it):
        Q = qam_slice(Z, M)
        g = (np.conj(Q) * Z * W).sum(1) / ((np.abs(Q) ** 2 * W).sum(1) + 1e-12)
        Z = Z / (g[:, None] + 1e-12)
    Q = qam_slice(Z, M)
    return Z, (np.abs(Z - Q) ** 2 * W).sum(1) / n


ACCEPT = {4: 0.35, 16: 0.4, 64: 0.65, 256: 0.4}     # 64QAM down to ~20 dB MER; 256QAM only when crisp (>28 dB)


def classify(z):
    """Smallest QAM order whose grid the symbols fit much tighter than chance.
    Returns (M or None, normalised symbols, EVM, score = EVM / floor)."""
    best = None
    for M in QAM_M:
        zz, evm = qam_fit(z, M)
        r = evm / QAM_FLOOR[M]
        if r < ACCEPT[M]:
            return M, zz, evm, r
        if best is None or r < best[3]:
            best = (None, zz, evm, r)
    return best


def blind_rank1(y, h0):
    """Rank-1 transmission with unknown precoding/beamforming: remove the common delay slope with the
    port-0 phase, then a single complex gain from the 4th-power (square-QAM) phase and the RMS."""
    z = y * np.exp(-1j * np.angle(h0))
    m4 = np.mean(z ** 4)
    ph = np.angle(-m4) / 4
    return z * np.exp(-1j * ph)


# ----------------------------------------------------------------------------------- front end
_CP_IDX = np.concatenate([(s // 14) * SF_LEN + SYM_START[s % 14] + np.arange(2, CP[s % 14]) for s in range(140)])


class Sync(object):
    """PSS acquisition (3 roots x CFO grid), then per-frame timing (PSS) and CFO (cyclic prefix) tracking.
    Outputs 10 ms frames of 140 x 128 samples, CP removed. The frame starts at a PSS; whether that PSS was
    subframe 0 or 5 is decided later by the SSS in the decoder."""

    def __init__(self, cfo_span=10000.0, cfo_step=1000.0, log=print):
        self.log = log
        self.tpl = [pss_time(n) for n in range(3)]
        self.cfo_span, self.cfo_step = cfo_span, cfo_step
        self.reset()

    def reset(self):
        self.buf = np.zeros(0, np.complex64)
        self.buf0 = 0
        self.locked = False
        self.cfo = 0.0
        self.phase = 0.0
        self.next_start = 0
        self.tacc = 0.0
        self.misses = 0
        self.epoch = getattr(self, 'epoch', 0)
        self.seq = 0
        self.last = None
        self.fails = 0
        self.mstat = []

    def _pss_metric(self, x, pos, nid2, rng_=3):
        t = self.tpl[nid2]
        L = len(t)
        cs = {}
        for d in range(-rng_, rng_ + 1):
            seg = x[pos + d: pos + d + L]
            if len(seg) < L or pos + d < 0:
                continue
            cs[d] = abs(np.vdot(t, seg)) ** 2 / (np.vdot(seg, seg).real + 1e-20)
        if not cs:
            return 0.0, 0.0
        d = max(cs, key=cs.get)
        frac = 0.0
        if d - 1 in cs and d + 1 in cs:
            a, b0, c = cs[d - 1], cs[d], cs[d + 1]
            den = a - 2 * b0 + c
            if den < 0:
                frac = 0.5 * (a - c) / den
        return cs[d], d + frac

    def _cp_cfo(self, x):
        """Residual CFO from cyclic-prefix correlation over one frame (x starts at the frame start)."""
        a = x[_CP_IDX]
        b = x[_CP_IDX + NFFT]
        return np.angle(np.vdot(a, b)) * FS / (2 * np.pi * NFFT)

    def _acquire(self):
        need = 2 * FRAME_LEN + 200
        if len(self.buf) < need:
            return False
        x = self.buf[:need].astype(complex)
        L = len(self.tpl[0])
        nfft = 1 << int(np.ceil(np.log2(len(x) + L)))
        df = FS / nfft
        X = np.fft.fft(x, nfft)
        e = np.convolve(np.abs(x) ** 2, np.ones(L))[L - 1:len(x)] + 1e-20
        good = getattr(self, 'good', None)            # (root, cfo, metric) of the last stable lock
        if good is not None and self.fails < 3:
            span = (good[1] - 1500, good[1] + 1500)
            roots = [good[0]]
        else:
            span = (-self.cfo_span, self.cfo_span)
            roots = [0, 1, 2]
        step = max(1, int(round(min(self.cfo_step, 500.0 if self.last else self.cfo_step) / df)))
        ks = np.arange(int(np.ceil(span[0] / df)), int(np.floor(span[1] / df)) + 1, step)
        base = np.arange(nfft)
        P = FRAME_LEN // 2
        best = (0, 0, 0, 0, 0)
        for r in roots:
            Tf = np.fft.fft(np.conj(self.tpl[r][::-1]), nfft)
            for c0 in range(0, len(ks), 8):
                kk = ks[c0:c0 + 8]
                C = np.fft.ifft(X[(base[None, :] + kk[:, None]) % nfft] * Tf[None, :], axis=1)[:, L - 1:len(x)]
                M = np.abs(C) ** 2 / e[None, :]
                nf = M.shape[1] // P
                F = M[:, :nf * P].reshape(len(kk), nf, P).mean(1)
                h, i = np.unravel_index(int(np.argmax(F)), F.shape)
                if F[h, i] > best[0]:
                    best = (F[h, i], i, kk[h] * df, F[h, i] / (np.median(F[h]) + 1e-20), r)
        pk, i, f, ratio, r = best
        if ratio < 15 or pk < 0.05:
            self.fails += 1
            self.log('[sync] searching... best PSS metric %.3f (ratio %.1f) at CFO %+.0f Hz' % (pk, ratio, f))
            drop = FRAME_LEN
            self.buf = self.buf[drop:]
            self.buf0 += drop
            return False
        n = np.arange(len(x))
        xc = x * np.exp(-2j * np.pi * f * n / FS)
        m1, d = self._pss_metric(xc, i, r, 6)
        pos = i + int(round(d))
        start = pos - SYM_START[PSS_SYM]
        while start < 0:
            start += P
        if start + FRAME_LEN + NFFT < len(xc):
            res = self._cp_cfo(xc[start:])
            if abs(res) < 0.75 * self.cfo_step:          # only trust the CP estimate as a refinement
                f += res
        if good is not None and self.fails < 3 and m1 < 0.5 * good[2]:
            self.fails += 1                             # much weaker than the lock we lost: not trusted
            self.log('[sync] re-acquisition too weak (metric %.2f vs %.2f before), retrying' % (m1, good[2]))
            self.buf = self.buf[FRAME_LEN:]
            self.buf0 += FRAME_LEN
            return False
        self.cfo, self.nid2 = f, r
        self.next_start = self.buf0 + start
        self.phase = -2 * np.pi * self.cfo * start / FS
        self.thr = max(0.25 * m1, 0.03)
        self.locked = True
        self.misses = 0
        self.last = (r, self.cfo)
        self.fails = 0
        self.epoch += 1
        self.seq = self.epoch * 1000000
        self.log('[sync] PSS found: N_ID2 = %d, metric %.2f, CFO %+.1f Hz (%+.2f ppm at 900 MHz), frame start at sample %d'
                 % (r, m1, self.cfo, self.cfo / 900.0, self.next_start))
        return True

    def half_shift(self):
        """Request from the decoder (SSS said the PSS we locked on was subframe 5): move the frame grid
        by 5 ms. Applied at the next frame; frames after it carry seq + 500000."""
        self.want_half = True

    def feed(self, samples):
        self.buf = np.concatenate((self.buf, np.asarray(samples, np.complex64)))
        out = []
        while True:
            if getattr(self, 'want_half', False) and self.locked:
                self.want_half = False
                self.next_start += FRAME_LEN // 2
                self.phase = (self.phase - 2 * np.pi * self.cfo * (FRAME_LEN // 2) / FS) % (2 * np.pi)
                if self.seq % 1000000 < 500000:
                    self.seq += 500000
                self.log('[sync] frame grid moved by 5 ms (subframe 0 now starts each frame)')
            if not self.locked:
                if not self._acquire():
                    break
                continue
            rel = self.next_start - self.buf0
            if rel < BACKOFF:
                self.next_start += FRAME_LEN
                continue
            if len(self.buf) < rel + FRAME_LEN + NFFT + 8:
                break
            seg = self.buf[rel - BACKOFF: rel + FRAME_LEN + 8].astype(complex)
            ph = self.phase - 2 * np.pi * self.cfo * (np.arange(len(seg)) - BACKOFF) / FS
            x = seg * np.exp(1j * ph)
            m_a, d_a = self._pss_metric(x, BACKOFF + SYM_START[PSS_SYM], self.nid2)
            m_b, d_b = self._pss_metric(x, BACKOFF + SF_LEN * 5 + SYM_START[PSS_SYM], self.nid2)
            m, delta = (m_a + m_b) / 2, (d_a + d_b) / 2
            cfo_res = self._cp_cfo(x[BACKOFF:])
            idx = (np.arange(140) // 14) * SF_LEN + WIN_START[np.arange(140) % 14]
            frame = np.stack([x[i: i + NFFT] for i in idx]).astype(np.complex64)
            out.append((frame, {'seq': self.seq, 'cfo': self.cfo, 'pss': m, 'nid2': self.nid2}))
            self.mstat = (self.mstat + [m])[-500:]
            if self.seq % 500 == 499:
                self.log('[sync] locked: PSS metric avg %.2f (min %.2f), CFO %+.1f Hz'
                         % (np.mean(self.mstat), np.min(self.mstat), self.cfo))
                if np.min(self.mstat) > 0.5 * np.mean(self.mstat):
                    self.good = (self.nid2, self.cfo, float(np.mean(self.mstat)))
            self.seq += 1
            step = 0
            if m > self.thr:
                self.misses = 0
                self.cfo += 0.3 * float(np.clip(cfo_res, -300.0, 300.0))   # a sample slip cannot fling the CFO
                self.tacc += 0.4 * delta
                step = int(np.round(self.tacc))
                self.tacc -= step
            else:
                self.misses += 1
            adv = FRAME_LEN + step
            self.phase = (self.phase - 2 * np.pi * self.cfo * adv / FS) % (2 * np.pi)
            self.next_start += adv
            if self.misses > 10:
                self.log('[sync] PSS lost, re-acquiring')
                keep = max(self.next_start - self.buf0, 0)
                self.buf = self.buf[keep:]
                self.buf0 += keep
                self.locked = False
                continue
            drop = self.next_start - self.buf0 - 4 * NFFT
            if drop > 0:
                self.buf = self.buf[drop:]
                self.buf0 += drop
        return out


# ----------------------------------------------------------------------------------- decoder
CLASS_ID = {None: 5, 4: 1, 16: 2, 64: 3, 256: 4}


class Decoder(object):
    """Input: one frame of 140 x 73 FFT bins (stock FFT + Keep 73 in 128, DC in the middle) per call.
    Callbacks: log(str), msg(str) for the text port, const(name, z) for constellation plots, vec(name, v)."""

    CLASSIFY_EVERY = 8          # PDSCH classification on every 8th frame (CPU); statistics are sampled
    REPORT = 62                 # classified frames between [pdsch] summaries (~5 s)

    def __init__(self, log=print, msg=None, const=None, vec=None, req=None):
        self.log = log
        self.req = req              # callback to the Sync block (half-frame shift), or None
        self.msg = msg or (lambda s: None)
        self.const = const or (lambda name, z: None)
        self.vec = vec or (lambda name, v: None)
        self.st_reset()
        self.reset()

    def reset(self):
        self.nid2 = None
        self.n2acc = np.zeros(3)
        self.n2cnt = 0
        self.sss_acc = None
        self.sss_cnt = 0
        self.pci = None
        self.shift = None
        self.prev = None
        self.pbch_buf = []
        self.mib = None
        self.mib_bits = None
        self.ports = None
        self.o = None
        self.mib_fail = 0
        self.frames = 0
        self._re_cache = {}
        self.asked = False

    def st_reset(self):
        self.st = {'pairs': 0, 'data': 0, 'cls': {k: 0 for k in (4, 16, 64, 256, None)},
                   'evm': {k: [] for k in (4, 16, 64, 256)}, 'scheme': {}, 'cfi': {}, 'frames': 0, 'pwr': {}}

    # ------------------------------------------------------------ cell search
    def _cell_search(self, G):
        if self.nid2 is None:
            for t in (PSS_SYM, 70 + PSS_SYM):
                y = G[t]
                for r in range(3):
                    d = seq62_to_72(pss_seq(r))
                    # coherent over neighbouring sub-carriers: sum of products of adjacent pairs
                    p = y * np.conj(d)
                    self.n2acc[r] += abs(np.sum(p[1:] * np.conj(p[:-1])))
            self.n2cnt += 1
            if self.n2cnt >= 4:
                self.nid2 = int(np.argmax(self.n2acc))
            return
        bank = sss_bank(self.nid2)                     # (168, 2, 62)
        d = pss_seq(self.nid2)
        sc = np.zeros((168, 2))
        for half, t in ((0, PSS_SYM), (1, 70 + PSS_SYM)):
            h = G[t, 5:67] / d
            s = G[t - 1, 5:67] * np.conj(h) / (np.abs(h) ** 2 + 1e-12)
            corr = bank @ s.real                          # (168, 2): which SSS (sf0 / sf5) sits here
            # shift 0: symbol 5 holds sf0-SSS, symbol 75 holds sf5-SSS; shift 1: the other way round
            sc[:, 0] += corr[:, half]
            sc[:, 1] += corr[:, 1 - half]
        self.sss_acc = sc if self.sss_acc is None else self.sss_acc + sc
        self.sss_cnt += 1
        if self.sss_cnt >= 4:
            a = self.sss_acc
            n1, sh = np.unravel_index(int(np.argmax(a)), a.shape)
            ratio = a[n1, sh] / (np.median(np.abs(a)) + 1e-12)
            if ratio > 6:
                self.pci = 3 * int(n1) + self.nid2
                self.shift = int(sh)
                self.msg('Cell found: PCI = %d (N_ID1 %d, N_ID2 %d), normal cyclic prefix' % (self.pci, n1, self.nid2))
                self.log('[cell] PCI %d: SSS %.1fx the median; frame boundary %s' % (
                    self.pci, ratio, 'as synchronised' if sh == 0 else 'is 5 ms later than the sync block assumed'))
            elif self.sss_cnt > 40:
                self.sss_acc, self.sss_cnt = None, 0

    # ------------------------------------------------------------ PBCH
    def _pbch_llr(self, entry, ports):
        y, Hs, nv = entry
        if ports == 1:
            z = y * np.conj(Hs[0]) / nv
            return qpsk_llr(z), y / Hs[0]
        z, v = txd_eq(y, Hs, ports)
        return qpsk_llr(z / (v * nv)), z

    def _pbch(self, G, seq):
        re = pbch_re(self.pci)
        ts = np.array([r[0] for r in re])
        js = np.array([r[1] for r in re])
        Hs = np.stack([self.H[p][ts, js] for p in range(4)])
        nv = self.nvar[0]
        self.pbch_buf = (self.pbch_buf + [(seq, (G[ts, js], Hs, nv))])[-8:]
        last = self.pbch_buf[-1][0]
        if self.mib is not None and (last + self.o + 1) % 4:
            return
        hyps = [(p, o) for p in (1, 2, 4) for o in range(4)] if self.mib is None else [(self.ports, self.o)]
        rows, meta = [], []
        for p, o in hyps:
            acc = np.zeros(1920)
            n = 0
            for s, e in self.pbch_buf:
                if (s + o) // 4 != (last + o) // 4:
                    continue
                b = (s + o) % 4
                c = 1.0 - 2.0 * gold(self.pci, 1920)[480 * b:480 * b + 480]
                acc[480 * b:480 * b + 480] += self._pbch_llr(e, p)[0] * c
                n += 1
            if n:
                rows.append(rm_conv_rx(acc[None, :], 40)[0])
                meta.append((p, o, n))
        if not rows:
            return
        bits = viterbi_tb(np.array(rows))
        rem = crc_remainder(bits[:, :24], CRC16, 16)
        found = None
        for h, (p, o, n) in enumerate(meta):
            if np.all((rem[h] ^ CRC_MASK[p]) == bits[h, 24:]):
                found = (p, o, n, bits[h, :24])
                break
        if found is None:
            if self.mib is not None:
                self.mib_fail += 1
                if self.mib_fail > 4:
                    self.log('[pbch] MIB lost, searching again')
                    self.mib = None
            return
        p, o, n, b = found
        self.mib_fail = 0
        m = parse_mib(b)
        first = self.mib is None
        self.ports, self.o, self.mib = p, o, m
        sfn = (m['sfn8'] << 2) | ((last + o) % 4)
        self.sfn_off = (sfn - last) % 1024
        _, disp = self._pbch_llr(self.pbch_buf[-1][1], p)
        self.const('pbch', disp)
        if self.mib_bits is None or tuple(b[:6]) + tuple(b[14:]) != tuple(self.mib_bits[:6]) + tuple(self.mib_bits[14:]):
            self.mib_bits = b
            self._on_mib(sfn, n)

    def _on_mib(self, sfn, n):
        m = self.mib
        self.k0 = 6 * m['n_rb'] - 36
        self.prb_of = (self.k0 + np.arange(NSC)) // 12
        self.prbs = sorted(set(self.prb_of))
        self.crsm = crs_mask(self.pci, self.ports)
        self._re_cache = {}
        regs = pcfich_regs(self.pci, m['n_rb'])
        self.pcfich_vis = [(i, k - self.k0) for i, k in enumerate(regs) if 0 <= k - self.k0 <= NSC - 6]
        bw = {6: 1.4, 15: 3, 25: 5, 50: 10, 75: 15, 100: 20}[m['n_rb']]
        txt = ['MIB  (decoded from %d frame%s, CRC mask -> %d antenna port%s)' % (n, '' if n == 1 else 's', self.ports,
                                                                               '' if self.ports == 1 else 's'),
               '  dl-Bandwidth = n%d  ->  %g MHz carrier, %d resource blocks (this receiver sees the middle 6)' % (
                   m['n_rb'], bw, m['n_rb']),
               '  phich-Config = %s duration, Ng = %s' % (m['phich_dur'], m['phich_res']),
               '  systemFrameNumber = %d   (8 bits in the MIB = %d, 2 bits from the 40 ms PBCH cycle)' % (sfn, m['sfn8']),
               '  schedulingInfoSIB1-BR = %d  ->  %s' % (m['sib1_br'], 'LTE-M (eMTC) supported on this cell'
                                                       if m['sib1_br'] else 'no LTE-M (eMTC) on this cell'),
               '  PCFICH: %d of its 4 REGs fall in the centre%s' % (
                   len(self.pcfich_vis), ' -> CFI decodable' if self.pcfich_vis else ' -> control region assumed 3 symbols')]
        a = mib_asn(self.mib_bits)
        if a:
            txt.append('  ASN.1: ' + ' '.join(a.split()))
        self.msg('\n'.join(txt))
        self.log('[pbch] ' + ' | '.join(t.strip() for t in txt))

    # ------------------------------------------------------------ PCFICH
    def _cfi(self, G, sf):
        if not self.pcfich_vis:
            return None
        ns = 2 * sf
        c = gold((ns // 2 + 1) * (2 * self.pci + 1) * 512 + self.pci, 32)
        score = np.zeros(3)
        t = sf * 14
        for i, j0 in self.pcfich_vis:
            cols = [j for j in range(j0, j0 + 6) if (j - self.pci % 6) % 3 != 0]
            y = G[t, cols]
            Hs = np.stack([self.H[p][t, cols] for p in range(4)])
            if self.ports == 1:
                z = y / Hs[0]
            else:
                z, _ = txd_eq(y, Hs, self.ports)
            llr = qpsk_llr(z) * (1 - 2.0 * c[8 * i:8 * i + 8])
            for q in range(3):
                score[q] += np.sum(llr * (1 - 2.0 * CFI_CW[q][8 * i:8 * i + 8]))
        q = int(np.argmax(score))
        srt = np.sort(score)
        if srt[-1] - srt[-2] < 0.3 * abs(srt[-1]) or srt[-1] <= 0:
            return None
        return q + 1

    # ------------------------------------------------------------ PDSCH classifier
    def _re_sets(self, sf, l0):
        """[(prb slot index, tt, jj)] PDSCH REs of each centre PRB in subframe sf (cached)."""
        key = (sf, l0)
        c = self._re_cache.get(key)
        if c is None:
            ts = [sf * 14 + l for l in range(l0, 14)]
            if sf in (0, 5):
                ts = [t for t in ts if t % 14 not in (5, 6)]
            if sf == 0:
                ts = [t for t in ts if t % 14 not in (7, 8, 9, 10)]
            c = []
            for pi, prb in enumerate(self.prbs):
                cols = np.where(self.prb_of == prb)[0]
                idx = [(t, j) for t in ts for j in cols if not self.crsm[t, j]]
                if len(idx) >= 24:
                    tt = np.array([a for a, _ in idx])
                    jj = np.array([b for _, b in idx])
                    txd_ok = all(np.sum(tt == t) % (2 if self.ports == 2 else 4) == 0 for t in np.unique(tt))
                    c.append((pi, tt, jj, txd_ok))
            self._re_cache[key] = c
        return c

    def _pdsch(self, G, nf):
        P = self.ports
        Hall = np.stack([self.H[p] for p in range(max(P, 1))] + [self.H[0]] * (4 - max(P, 1)))
        modmap = np.zeros((10, 7))
        items = []                                   # (sf, pi, [(name, z)])
        cb = None if P == 1 else (CB2 if P == 2 else CB4)
        for sf in range(10):
            cfi = self._cfi(G, sf)
            if cfi is not None:
                self.st['cfi'][cfi] = self.st['cfi'].get(cfi, 0) + 1
            l0 = cfi if cfi is not None else (3 if self.mib['n_rb'] > 10 else 4)
            for pi, tt, jj, txd_ok in self._re_sets(sf, l0):
                y = G[tt, jj]
                H = Hall[:, tt, jj]
                self.st['pairs'] += 1
                pwr = np.mean(np.abs(y) ** 2) / (np.mean(np.abs(H[0]) ** 2) + 1e-12)
                if pwr < 0.12:
                    continue
                self.st['data'] += 1
                c = []
                if P == 1:
                    c.append(('single port', y / H[0]))
                else:
                    if txd_ok:
                        c.append(('transmit diversity', txd_eq(y, H, P)[0]))
                    he = cb @ H[:P]                      # (n_pmi, n_re)
                    for i in range(len(cb)):
                        c.append(('precoded rank 1, PMI %d' % i, y / (he[i] + 1e-12)))
                c.append(('blind rank 1', blind_rank1(y, H[0])))
                items.append((sf, pi, c, pwr))
        if items:
            # every hypothesis of every PRB pair as one padded matrix
            rows = [(n, i, name, z) for n, (_, _, c, _) in enumerate(items) for i, (name, z) in enumerate(c)]
            Lm = max(len(r[3]) for r in rows)
            Z = np.zeros((len(rows), Lm), np.complex64)
            W = np.zeros((len(rows), Lm), bool)
            for r, (_, _, _, z) in enumerate(rows):
                Z[r, :len(z)] = z
                W[r, :len(z)] = True
            score = np.full(len(rows), np.inf)          # best fit to any QAM order, relative to its grid
            for M in QAM_M:
                score = np.minimum(score, qam_fit_rows(Z, W, M, 0)[1] / QAM_FLOOR[M])
            owner = np.array([r[0] for r in rows])
            sel = []
            for n in range(len(items)):
                rr = np.where(owner == n)[0]
                sel += list(rr[np.argsort(score[rr])[:2]])
            sel = np.array(sel)
            Zs, Ws = Z[sel], W[sel]
            acc = np.full(len(sel), -1)
            zout = Zs.copy()
            evms = np.zeros(len(sel))
            ratio_any = np.full(len(sel), np.inf)
            for mi, M in enumerate(QAM_M):
                todo = acc < 0
                if not np.any(todo):
                    break
                zf, e = qam_fit_rows(Zs[todo], Ws[todo], M, 2)
                r = e / QAM_FLOOR[M]
                ix = np.where(todo)[0]
                ok = r < ACCEPT[M]
                acc[ix[ok]] = mi
                zout[ix] = zf
                evms[ix] = e
                ratio_any[ix] = np.minimum(ratio_any[ix], r)
            for n, (sf, pi, c, pwr) in enumerate(items):
                k = np.where(owner[sel] == n)[0]
                good = [q for q in k if acc[q] >= 0]
                q = min(good, key=lambda q: (acc[q], evms[q] / QAM_FLOOR[QAM_M[acc[q]]])) if good else k[0]
                M = QAM_M[acc[q]] if acc[q] >= 0 else None
                z = zout[q][Ws[q]]
                self.st['cls'][M] = self.st['cls'].get(M, 0) + 1
                modmap[sf, pi] = CLASS_ID[M]
                if M is not None:
                    self.st['evm'][M].append(evms[q])
                    self.st['pwr'].setdefault(M, []).append(pwr)
                    name = rows[sel[q]][2]
                    self.st['scheme'][name] = self.st['scheme'].get(name, 0) + 1
                self.zbuf[M].append(z)
        self.vec('modmap', modmap.ravel())
        for M in (4, 16, 64, 256, None):
            if self.zbuf[M] and sum(len(z) for z in self.zbuf[M]) >= (300 if M is None else 400):
                self.const({4: 'qpsk', 16: 'qam16', 64: 'qam64', 256: 'qam256', None: 'other'}[M],
                           np.concatenate(self.zbuf[M])[-1500:])
                self.zbuf[M] = []

    # ------------------------------------------------------------ control region display
    def _control(self, G):
        if self.ports is None:
            return
        zs = []
        for sf in range(10):
            t = sf * 14
            for l in range(2):
                cols = np.array([j for j in range(NSC) if not self.crsm[t + l, j]])
                if self.ports == 1:
                    z = G[t + l, cols] / self.H[0][t + l, cols]
                else:
                    n = len(cols) - len(cols) % 4
                    cols = cols[:n]
                    z, _ = txd_eq(G[t + l, cols], np.stack([self.H[p][t + l, cols] for p in range(4)]), self.ports)
                zs.append(z)
        z = np.concatenate(zs)
        z = z[np.abs(z) > 0.4]                          # REs actually carrying PDCCH/PHICH/PCFICH (empty ones ~ noise)
        if len(z):
            self.const('control', z / np.sqrt(np.mean(np.abs(z) ** 2)) * 1.0)

    # ------------------------------------------------------------ main entry
    def feed_frame(self, G73, seq):
        ep = seq // 1000000
        if ep != getattr(self, 'epoch', ep):
            self.log('[decoder] sync re-acquired: restarting cell search')
            self.reset()
        self.epoch = ep
        G = np.delete(np.asarray(G73), 36, axis=1)
        prev, self.prev = self.prev, G
        if self.pci is None:
            self._cell_search(G)
            if self.pci is None or self.shift == 0:
                return
            return
        if self.shift == 1 and self.req is not None:
            if not getattr(self, 'asked', False):
                self.req('half')
                self.asked = True
            if seq % 1000000 < 500000:
                return                                  # old grid: wait for the re-timed frames
            self.shift = 0
        if self.shift == 1:                             # no feedback path: stitch two frames
            if prev is None:
                return
            G = np.concatenate((prev[70:], G[:70]))
            seq -= 1
        self.frames += 1
        if self.mib is not None:
            pb = (seq + self.o + 1) % 4 == 0
            cl = pb and ((seq + self.o + 1) // 4) % (self.CLASSIFY_EVERY // 4) == 0
            if not (pb or cl):
                return
        nports = 4 if self.mib is None else self.ports
        self.H, self.nvar, self.pw = {}, {}, {}
        for p in range(4):
            if p < nports:
                self.H[p], self.nvar[p], self.pw[p] = chest(G, self.pci, p)
            else:
                self.H[p], self.nvar[p], self.pw[p] = self.H[0], self.nvar[0], self.pw[0]
        if self.mib is not None or nports == 4:
            cpe_correct(G, self.H, self.pci, nports if self.mib is not None else 2)
        if self.mib is None:
            self._pbch(G, seq)
            return
        if pb:
            self.pbch_buf = []
            self._pbch(G, seq)
            if self.mib is None:
                return
        if not hasattr(self, 'zbuf'):
            self.zbuf = {k: [] for k in (4, 16, 64, 256, None)}
        nf = (seq + self.sfn_off) % 1024
        if cl:
            self._pdsch(G, nf)
            if ((seq + self.o + 1) // 4) % 4 == 0:
                self._control(G)
        if cl:
            self.ncl = getattr(self, 'ncl', 0) + 1
            if self.ncl % self.REPORT == 0:
                self._report()
                self.st_reset()

    def _report(self):
        s = self.st
        nd = max(s['data'], 1)
        parts = []
        for M in (4, 16, 64, 256):
            n = s['cls'][M]
            if n:
                mer = -10 * np.log10(np.mean(s['evm'][M]) + 1e-12)
                parts.append('%s %d%% (MER %.1f dB, data vs port-0 CRS %+.1f dB)' % (
                    QAM_NAME[M], 100 * n / nd, mer, 10 * np.log10(np.median(s['pwr'][M]))))
        parts.append('unresolved %d%%' % (100 * s['cls'][None] / nd))
        sch = sorted(s['scheme'].items(), key=lambda x: -x[1])[:4]
        cfi = ' '.join('%d:%d' % kv for kv in sorted(s['cfi'].items())) or 'n/a'
        self.log('[pdsch] last 5 s, centre %d PRB pairs/frame: %d%% carried data | %s | schemes: %s | CFI counts %s'
                 % (len(self.prbs), 100 * s['data'] / max(s['pairs'], 1), ', '.join(parts),
                    ', '.join('%s %d' % kv for kv in sch) or 'n/a', cfi))
