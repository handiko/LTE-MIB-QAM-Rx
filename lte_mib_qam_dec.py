"""
LTE centre-6-RB decoder -- Embedded Python Block (GNU Radio 3.10)

Input : complex vectors of 73 = FFT bins 28..100 of each OFDM symbol (stock FFT -> Keep 73 in 128 ->
        Stream to Vector); bin 36 is the DC sub-carrier. Frames marked by the 'frame' tag.
Output message ports:
  'text'    : cell ID, MIB -> Message Debug
  'pbch'    : PBCH symbols (QPSK)                         -> QT Constellation Sink (msg_complex)
  'control' : PDCCH/PHICH/PCFICH region symbols           -> QT Constellation Sink
  'qpsk', 'qam16', 'qam64', 'qam256' : PDSCH resource blocks classified as that modulation
  'other'   : PDSCH resource blocks that fit no QAM grid (rank-2 MIMO, multi-user, too noisy)
  'modmap'  : PDU f32vector of 70 per frame = class of each centre PRB (7) in each subframe (10):
              0 empty, 1 QPSK, 2 16QAM, 3 64QAM, 4 256QAM, 5 unresolved      -> QT Time Raster (msg_float)
  'sync_ctrl' : 'half' -> the Sync block's 'ctrl' input (move the frame grid by 5 ms after the SSS)

Why an EPB: SSS cell search, CRS channel estimation per antenna port, PBCH blind 40 ms alignment with
transmit-diversity combining, tail-biting Viterbi + CRC antenna-port masks, PCFICH, and blind per-PRB
transmission-scheme / modulation classification have no stock blocks. Maths: Python Module `lte`.
"""
import numpy as np
import pmt
from gnuradio import gr


class blk(gr.sync_block):
    def __init__(self, lib=None, verbose=True):
        gr.sync_block.__init__(self, name='LTE Decoder (cell ID, MIB, PCFICH, PDSCH QAM classifier)',
                               in_sig=[(np.complex64, 73)], out_sig=None)
        for p in ('text', 'pbch', 'control', 'qpsk', 'qam16', 'qam64', 'qam256', 'other', 'modmap', 'sync_ctrl'):
            self.message_port_register_out(pmt.intern(p))
        self.verbose = verbose
        self.dec = lib.Decoder(log=self._log, msg=self._msg, const=self._const, vec=self._vec,
                               req=lambda r: self.message_port_pub(pmt.intern('sync_ctrl'), pmt.intern(r))) \
            if lib is not None else None
        self.grid = None
        self.n = 0
        self.seq = 0

    def _log(self, s):
        if self.verbose:
            print(s, flush=True)

    def _msg(self, s):
        self.message_port_pub(pmt.intern('text'), pmt.intern(s))

    def _const(self, name, z):
        z = np.asarray(z, np.complex64)
        z = z / (np.sqrt(np.mean(np.abs(z) ** 2)) + 1e-12)
        self.message_port_pub(pmt.intern(name), pmt.cons(pmt.PMT_NIL, pmt.init_c32vector(len(z), z)))

    def _vec(self, name, v):
        v = np.asarray(v, np.float32)
        self.message_port_pub(pmt.intern(name), pmt.cons(pmt.PMT_NIL, pmt.init_f32vector(len(v), v)))

    def work(self, input_items, output_items):
        inp = input_items[0]
        if self.dec is None:
            return len(inp)
        base = self.nitems_read(0)
        starts = sorted((t.offset - base, pmt.to_long(t.value))
                        for t in self.get_tags_in_window(0, 0, len(inp), pmt.intern('frame')))
        bounds = [s for s, _ in starts] + [len(inp)]
        i = 0
        if starts and starts[0][0] > 0:
            self._fill(inp[:starts[0][0]])
        for j, (s, seq) in enumerate(starts):
            self.grid = np.zeros((140, 73), complex)
            self.n = 0
            self.seq = seq
            self._fill(inp[s:bounds[j + 1]])
        if not starts:
            self._fill(inp)
        return len(inp)

    def _fill(self, v):
        if self.grid is None or len(v) == 0:
            return
        k = min(140 - self.n, len(v))
        self.grid[self.n:self.n + k] = v[:k]
        self.n += k
        if self.n == 140:
            try:
                self.dec.feed_frame(self.grid, self.seq)
            except Exception as e:                      # never let one bad frame stop the flowgraph
                print('[decoder] frame %d: %s' % (self.seq, e), flush=True)
            self.grid = None
