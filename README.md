# Watching an LTE Cell Choose Its Modulation, with an RTL-SDR and GNU Radio

*A 10-dollar RTL-SDR can't take in a whole LTE carrier: it's five times too narrow. But LTE keeps everything a phone needs to find a cell in the middle 1.08 MHz, and the scheduler drops user data there too. This is how my flowgraph `lte_mib_qam.grc` locks onto a Telkomsel LTE cell at 930 MHz, works out its identity and settings, and sorts the data it sees into QPSK, 16-QAM, 64-QAM and 256-QAM constellations. It also explains every line the console printed during my first eight-minute run.*

[Code Repo Here](https://github.com/handiko/LTE-MIB-QAM-Rx)

![](lte_dashboard_stitched.png)

---

## Why I did this

My NB-IoT decoder taught me how a tower talks to meters. The LTE carrier next to it is the one my phone uses, and it's much busier. It changes its modulation for every user, every millisecond: QPSK for a phone at the cell edge, 64-QAM for one near the tower, two data streams at once for one with a really good signal. That's the clever part of LTE, and normally you never see it. Your phone just reports some bars and a speed.

I wanted to see it as constellation plots, live, from my own window, with the same tools as before: a Windows laptop, radioconda, stock GNU Radio blocks wherever possible, and Python only where GNU Radio has nothing that fits. No srsRAN, no OOT modules.

The catch is bandwidth. The carrier I'm looking at is 10 MHz wide; an RTL-SDR handles about 2 MHz. So this whole experiment is about one question: **what can a receiver learn from just the middle sixth of an LTE carrier?** More than I expected.

- **Parts 1 to 3** explain the signal: where the carrier sits, what the RTL-SDR can see of it, and what goes in each square of a frame.
- **Parts 4 to 8** follow the samples through the flowgraph: front end, sync, cell ID, FFT, channel estimation.
- **Parts 9 and 10** read the MIB, the cell's 24-bit business card.
- **Parts 11 to 13** are the fun part: how LTE sends data with two antennas, how my decoder sorts each resource block into a modulation, and what the plots show.
- **Parts 14 and 15** explain how to read the two raster displays.
- **Part 16** goes through the console output line by line.
- **Part 17** is the run in numbers.

As always, some DSP and LTE words show up (OFDM, resource block, MIMO, precoding, MER…). I explain each one the first time. Where I'm interpreting rather than reading a number off the log, I say how sure I am.

---

## What I used

- **RTL-SDR dongle** (R820T), tuned to **930.0 MHz**, 2.4 MS/s, gain 30 dB, ppm correction 34.
- **A small antenna** for the 900 MHz band, indoors.
- **Windows laptop** with **radioconda** (GNU Radio 3.10): stock blocks, two Embedded Python Blocks, one Python Module holding the maths (numpy only), and **pycrate** to print the MIB as ASN.1.
- **3GPP TS 36.211, 36.212, 36.213 and 36.331**: LTE's physical layer, coding, procedures and radio messages.
- **srsRAN's LTE eNodeB example**, as an independent test transmitter. Before I pointed the dongle at a real tower, I checked every part of the decoder against LTE signals I generated myself.

The files:

- **lte_mib_qam.grc**: the flowgraph. The Python Module and both Python blocks are inside it.
- **lte_mib_qam_explained.md**: the technical note.
- **lte_fig_\*.svg**: the nine diagrams in this document. Keep them in the same folder.

---

## The rule I followed

Same rule as always:

> Put each operation in a stock block if one exists. Use an Embedded Python Block (EPB) only for what GNU Radio cannot do natively.

![The whole receiver: RTL-SDR, stock front end and OFDM blocks, the Sync and Decoder Python blocks, the displays, and the message loop from the decoder back to the sync block](lte_fig_big_picture.svg)

Plain boxes are stock GNU Radio blocks, double-outlined boxes are my two Python blocks, and boxes with a small screen icon are displays. Where one GRC block does several DSP steps, a dashed outline groups them under its GRC name: the Frequency Xlating FFT Filter is a mixer plus a low-pass filter, and the Rational Resampler is ↑4, a filter, then ↓5. Solid arrows carry samples; a slash with a number marks a vector (128 FFT bins, 73 kept bins). Dashed arrows with open heads carry messages.

Stock blocks tune, filter, resample, keep the level steady, run the FFT, pick out the middle 73 FFT bins and draw everything. The two Python blocks do what no stock block can:

- **Python block 1 (Sync)** finds LTE's sync signal at an unknown frequency, tracks it, and cuts the stream into exactly aligned OFDM symbols.
- **Python block 2 (Decoder)** works out the cell ID, measures the radio channel for each transmit antenna, decodes the MIB, and sorts the data.

One thing here is new compared with my NB-IoT flowgraph: a **dashed arrow running backwards**, from the decoder to the sync block. Part 5 explains why the decoder sometimes has to tell the sync block "you're 5 ms off".

---

## Part 1: the carrier, and the slice I can see

![A 10 MHz LTE carrier of 50 resource blocks, the ±1.2 MHz an RTL-SDR captures, and the ±540 kHz the receiver keeps](lte_fig_carrier.svg)

### A 10 MHz carrier

The cell I found broadcasts **dl-Bandwidth n50** in its MIB: a **10 MHz** channel holding **50 resource blocks**. A **resource block** (RB) is LTE's unit of frequency: 12 sub-carriers, 15 kHz apart, so 180 kHz. 50 of them make 600 sub-carriers and 9 MHz of signal; the remaining 1 MHz is guard band. The carrier sits in Band 8 (the 900 MHz band), centred on 930.0 MHz.

### The notch in the middle

In Gqrx and in my spectrum display there's a small dip exactly in the middle of the carrier. That's the **DC sub-carrier**: LTE leaves the sub-carrier at the centre frequency empty on purpose. It marks the centre exactly, and it's where I tune.

It's also a gift to an RTL-SDR user. Every RTL-SDR has a spike at the centre of its spectrum (its "DC offset"). Tuned exactly to the carrier centre, that spike lands on the one sub-carrier LTE never uses. My NB-IoT flowgraph had to tune 300 kHz off-centre to dodge the spike; here I don't.

### What I keep

- At **2.4 MS/s** the dongle captures **±1.2 MHz**. The rest of the carrier, 3.8 MHz on each side, falls into the dongle's own anti-alias filter.
- Of that, I keep the middle **72 sub-carriers**: **6 resource blocks, 1.08 MHz**.

That sounds like I'm throwing almost everything away, and I am. But LTE designed those 72 sub-carriers to be special:

- The **sync signals** (PSS, SSS) and the **broadcast channel** (PBCH, which carries the MIB) always sit in exactly these 72 sub-carriers, whether the carrier is 1.4 MHz or 20 MHz. A phone that has just switched on doesn't know the bandwidth yet, so LTE puts everything it needs to get started in the middle.
- The **reference signals** (CRS) are numbered so that the ones in the middle have the same values whatever the bandwidth. So I can measure the channel before I even know the carrier's width.
- The scheduler gives the middle resource blocks to users just like any other. Whenever someone's data lands there, I see it.

---

## Part 2: OFDM at 1.92 MS/s

LTE uses **OFDM**, the same idea as NB-IoT: many slow sub-carriers side by side. The tower puts one complex number on each sub-carrier, runs an inverse FFT, and sends one **OFDM symbol** (66.7 µs) plus a short **cyclic prefix** (a copy of the symbol's own end, so that echoes don't smear one symbol into the next).

I resample to **1.92 MS/s**, the sample rate of LTE's narrowest (1.4 MHz) channel. Then:

- one symbol is exactly **128 samples**;
- a 128-point FFT gives 128 bins exactly 15 kHz apart;
- the cyclic prefixes are a neat 10 samples for the first symbol of each half-millisecond slot and 9 for the others;
- 7 symbols make a slot, 2 slots a **subframe** (1 ms), 10 subframes a **frame** (10 ms).

One thing is simpler than in NB-IoT: LTE's sub-carriers sit exactly on the FFT bins, with no half-sub-carrier offset. No Multiply Const block is needed.

---

## Part 3: one frame, square by square

![One 10 ms frame of cell 389's centre 72 sub-carriers: control region, CRS for two antenna ports, PSS, SSS, PBCH and the PDSCH area](lte_fig_grid.svg)

A frame of the middle 72 sub-carriers is 140 symbols × 72 sub-carriers = **10,080 resource elements** (one sub-carrier for one symbol; one square in the picture). Each kind of square has a job:

| Name | Where | What it carries |
|---|---|---|
| **PSS** (primary sync signal) | last symbol of the first slot of subframes 0 and 5 | one of 3 sequences: the "beat", every 5 ms |
| **SSS** (secondary sync) | the symbol just before the PSS | one of 168 sequences, different in subframes 0 and 5 |
| **CRS** (cell-specific reference signals) | a regular pattern in symbols 0 and 4 of each slot, one set per transmit antenna | known values, for measuring the channel |
| **PBCH** (broadcast channel) | symbols 7–10 of subframe 0 | the **MIB** |
| **Control region**: PCFICH, PHICH, PDCCH | the first 1–3 symbols of every subframe | "who gets which resource block, with what modulation" |
| **PDSCH** (shared data channel) | everything else | user data, paging, system information |

In cell 389 the CRS pattern is shifted by 389 mod 6 = 5 sub-carriers. Each cell shifts its reference signals by its own cell ID, so that neighbouring cells' reference signals don't land on each other.

The **control region** is where the scheduler announces who gets what. Most of it is spread across the full 10 MHz, so I only ever see a sixth of it. Part 13 comes back to what that costs me.

---

## Part 4: the front end, all stock blocks

Five stock blocks get the radio signal into shape:

1. **Soapy RTLSDR Source** at 930.0 MHz, 2.4 MS/s, gain 30 dB, ppm 34.
2. **Frequency Xlating FFT Filter**: keeps ±600 kHz and cuts the rest of the carrier. Its "Fine tune" slider stays at 0; the sync block corrects the frequency itself.
3. **Rational Resampler**, × 4 ÷ 5: 2.4 MS/s becomes **1.92 MS/s**.
4. **AGC2**: slow gain control, so displays and correlators see a steady level. Its output buffer is set to 2 million samples (about 1 s). That gives the Python blocks room to pause and think without the dongle overflowing.
5. **Frequency Sink**: the spectrum display, where the DC notch shows up.

Why capture at 2.4 MS/s and resample, instead of asking the dongle for 1.92 MS/s directly? The carrier is much wider than anything the dongle can capture, so everything outside its window has to be removed by its internal anti-alias filter. At 2.4 MS/s that filter's roll-off happens beyond ±1.2 MHz, well outside the ±540 kHz I keep. Anything that does fold back lands outside my window. At 1.92 MS/s the roll-off would sit right next to my outer sub-carriers.

---

## Part 5: Python block 1, the Sync

![The PSS correlator spiking every 5 ms, how PSS and SSS give the cell ID, and the 5 ms grid shift requested by the decoder](lte_fig_sync.svg)

### Finding the beat

The PSS is one of three **Zadoff-Chu sequences** (roots 25, 29 and 34), 62 numbers long, sent every 5 ms. I know exactly what each looks like in time, so I slide all three templates along the samples, at frequency offsets from −10 to +10 kHz in 1 kHz steps, and look for the spike. That's 3 × 21 correlations over 20 ms of signal, done with FFTs. The best match wins if it stands at least 15 times above the typical value.

My first line in the log:

```
[sync] PSS found: N_ID2 = 2, metric 0.85, CFO +187.0 Hz (+0.21 ppm at 900 MHz), frame start at sample 4546
```

Root 34 matched, which means **N_ID2 = 2**, with a metric of 0.85 (1.0 is a perfect match). The tower's signal arrived 187 Hz away from where I expected it: 0.21 ppm on top of my 34 ppm correction.

### Staying locked

Every frame, the Sync block re-measures the two PSS within ±3 samples of where it expects them (timing), and compares each symbol's cyclic prefix with its end (frequency: a frequency error makes the copy rotate by a measurable angle). It nudges its timing and frequency a little each frame, but never by more than 300 Hz in one go: one bad frame can't throw it off. It then strips the cyclic prefixes and sends 140 vectors of 128 samples per frame, the first one tagged.

### Which 5 ms?

The PSS is **identical** in subframes 0 and 5. When the Sync block locks, it has no way to know which of the two it found. It simply calls the first good one "the start of a frame". Half the time that's right; half the time it's 5 ms off.

The decoder can tell (next part). When it finds the Sync block was wrong, it sends one message back up the flowgraph: `half`. The Sync block moves its frame grid by 5 ms, and every frame from then on starts at subframe 0. In my log:

```
[cell] PCI 389: SSS 25.5x the median; frame boundary is 5 ms later than the sync block assumed
[sync] frame grid moved by 5 ms (subframe 0 now starts each frame)
```

GNU Radio allows this because message connections can form loops (sample streams can't).

---

## Part 6: the cell ID

The PSS gave one of 3 values. The **SSS** gives one of 168, and it's built from two interleaved 31-long sequences whose order **swaps between subframe 0 and subframe 5**. So the SSS answers two questions at once: which group the cell is in, and which half of the frame I'm looking at.

The decoder equalises the SSS using the PSS right next to it as a reference (same sub-carriers, one symbol later, so nearly the same channel). It then correlates it against all 168 × 2 possibilities over four frames. The winner:

- **N_ID1 = 129**, 25.5 times the median score: an unambiguous win;
- in the slot where the Sync block thought subframe 0 was, so the frame grid was 5 ms off.

The **physical cell ID** is **PCI = 3 × N_ID1 + N_ID2 = 3 × 129 + 2 = 389**, one of 504. It's the radio-level name tag, the same idea as NB-IoT's PCI.

---

## Part 7: FFT and the middle 73 bins, stock again

Four stock blocks turn each 128-sample symbol into numbers per sub-carrier:

1. **FFT**, 128 points, with shift: 128 bins, 15 kHz apart, DC in the middle (bin 64).
2. **Vector to Stream → Keep M in N** (keep 73 of 128, offset 28) **→ Stream to Vector**: bins 28 to 100, which are 36 sub-carriers, the DC bin, and 36 sub-carriers. The decoder drops the DC bin.

A branch of the same stream feeds the **resource-grid display**, all stock blocks:

1. another Keep M in N, passing 2 frames out of every 20 so the display doesn't eat the CPU;
2. magnitude squared, then dB;
3. Stream to Tagged Stream and Tagged Stream to PDU, so each pair of frames reaches the Time Raster as **one message**.

Part 14 explains why that last step matters.

---

## Part 8: channel estimation, one antenna at a time

Every number coming out of the FFT has been rotated and scaled by the radio path. The cell has **two transmit antennas** (the MIB says so, Part 9), and their signals reach my one antenna by two different paths. So I need **two channel estimates**, one per antenna port.

The **CRS** make that possible. Each antenna port sends its reference signals on its own squares (red for port 0, blue for port 1 in the frame picture), and stays silent on the other port's squares. Their values come from a Gold sequence seeded by the cell ID and the slot number, so once I know PCI 389 I know exactly what was sent. Received ÷ sent = the channel, for that antenna, at that square.

For every frame and each port, the decoder:

1. collects the channel at all of that port's CRS squares;
2. removes the slow phase drift (leftover frequency error);
3. averages per sub-carrier and interpolates across all 72 sub-carriers, on the real frequency positions (the DC gap counts as a sub-carrier);
4. fits a gentle trend over time;
5. **corrects the common phase error per symbol**. The RTL-SDR's own oscillator has some phase noise: the whole spectrum wobbles slightly from symbol to symbol. The decoder measures that wobble on every CRS symbol and interpolates it to the symbols in between. In tests with simulated phase noise this gained 2.3 dB of signal quality, which matters a lot for 64-QAM.

---

## Part 9: the MIB, and how I read it from one frame

![The 24 MIB bits with their values, the coding chain, the CRC mask that reveals the antenna count, and the 40 ms PBCH cycle](lte_fig_mib.svg)

The **MIB** (master information block) is 24 bits. It's the first thing any phone reads, and it's the only thing LTE broadcasts in the middle 72 sub-carriers that isn't sync or reference. It's protected heavily:

1. **24 bits + CRC-16** = 40 bits. The CRC is XORed with a mask that encodes the number of transmit antennas: all zeros for 1, all ones for 2, 0101… for 4.
2. **Tail-biting convolutional code, rate ⅓**: 120 bits.
3. **Rate matching** to **1920 bits**: every coded bit is sent 16 times.
4. **Scrambling** with a Gold sequence seeded by the cell ID.
5. **QPSK** (2 bits per square) and, with two antennas, **SFBC transmit diversity** (Part 11).
6. **Four frames:** 480 bits (240 QPSK symbols) per frame, over a **40 ms cycle**.

Each frame carries a different quarter of the 1920 bits. With 16-fold repetition, each quarter alone contains the whole message four times over. So I guess: 1, 2 or 4 antennas, times 4 positions in the 40 ms cycle, is 12 hypotheses on a single frame. Each one gets descrambled, combined, Viterbi-decoded and CRC-checked. The one that passes tells me three things at once:

- **the MIB itself;**
- **the number of antennas** (which mask made the CRC pass);
- **where I am in the 40 ms cycle**, which supplies the bottom 2 bits of the frame number.

In my run, every MIB decoded from a **single frame**. My signal is far stronger than what the 16-fold redundancy was designed for (phones in basements).

---

## Part 10: what the MIB said

The console prints it twice, once as a log line and once on the message port, for example:

```
MIB  (decoded from 1 frame, CRC mask -> 2 antenna ports)
  dl-Bandwidth = n50  ->  10 MHz carrier, 50 resource blocks (this receiver sees the middle 6)
  phich-Config = normal duration, Ng = 1
  systemFrameNumber = 236   (8 bits in the MIB = 59, 2 bits from the 40 ms PBCH cycle)
  schedulingInfoSIB1-BR = 0  ->  no LTE-M (eMTC) on this cell
  PCFICH: 0 of its 4 REGs fall in the centre -> control region assumed 3 symbols
  ASN.1: { message { dl-Bandwidth n50, phich-Config { phich-Duration normal, phich-Resource one },
           systemFrameNumber '3B'H -- ; --, schedulingInfoSIB1-BR-r13 0, systemInfoUnchanged-BR-r15 FALSE,
           partEARFCN-r17 spare : '00'B, spare '0'B } }
```

Line by line:

- **decoded from 1 frame**: see above.
- **CRC mask → 2 antenna ports**: the all-ones mask passed. The cell transmits from two antennas (2×2 MIMO capable). That's why I estimate two channels and why Part 11 exists.
- **dl-Bandwidth = n50**: 50 resource blocks, a 10 MHz carrier. Even-numbered bandwidths (50, 100 RBs) line up so that my 72 sub-carriers cover exactly 6 resource blocks. That's why the 7th column of my modulation display is always empty: it's only used for 5 or 15 MHz carriers, where the middle cuts two blocks in half.
- **phich-Config = normal, Ng = 1**: the PHICH is the channel that answers phones "got your uplink packet" (ACK/NACK). "Normal" means it lives only in the first control symbol; Ng = 1 sets how many PHICH groups there are, a medium amount.
- **systemFrameNumber = 236**: LTE counts frames 0 to 1023. The MIB holds the top 8 bits (59, which pycrate prints as hex '3B'); my position in the 40 ms cycle supplies the bottom 2 (0). 59 × 4 + 0 = 236.
- **`-- ; --`**: pycrate printing the ASCII character for byte 0x3B, which is a semicolon. It means nothing; later MIBs show `-- s --` (0x73) and `-- N --` (0x4E). I met the same habit in my NB-IoT log.
- **schedulingInfoSIB1-BR = 0**: no LTE-M. LTE-M (eMTC) is LTE's other IoT flavour; a cell that supports it says where its special system information goes. 0 means none. (NB-IoT is Telkomsel's IoT choice here; I decoded its carrier at 935.4 MHz.)
- **systemInfoUnchanged-BR = FALSE**: also an LTE-M field, irrelevant here.
- **partEARFCN-r17 = spare**: a Release 17 addition, not used by this cell.
- **PCFICH: 0 of its 4 REGs fall in the centre**: the PCFICH says how many symbols the control region uses (1, 2 or 3). Its four small pieces are spread across the carrier at positions set by the cell ID. For cell 389 on a 50-RB carrier, all four land outside my 72 sub-carriers. So I can't read it, and I assume the worst case, 3 symbols. That costs me a few data squares per subframe but never mixes control into data.

Between re-syncs the decoder re-reads the MIB every 4 frames. It prints it again only when it has to restart. The frame numbers of those restarts are useful in Part 17.

---

## Part 11: two antennas, and what one antenna can untangle

![Four ways a two-antenna LTE cell sends data, and whether a single receive antenna can separate them](lte_fig_mimo.svg)

The cell's two antennas can send data in different ways, chosen per user and per millisecond. The scheduler announces its choice in the control channel, which I can't fully see. So for every resource block the decoder **tries every possibility** and keeps the one that produces a clean constellation:

1. **Transmit diversity (SFBC).** The same two symbols go out twice: antenna 1 sends them in order on two neighbouring sub-carriers, antenna 2 sends them swapped and conjugated. With both channels known, that's two equations with two unknowns; it can be solved exactly (the Alamouti trick). It's the robust choice: system information, paging, users at the edge. The MIB itself always uses it.
2. **Precoded, rank 1.** One data stream goes out on both antennas with a phase tilt chosen from a short book of four (**PMI** 0–3, precoding matrix indicator), so that the two signals add up constructively at the phone. The phone tells the tower which tilt works best. I try all four.
3. **Beamformed, rank 1** (my "blind rank 1"). One stream again, but with weights that aren't in the book: newer transmission modes (TM8/TM9) let the tower choose any weights. I undo the phase of antenna port 0 and fit one complex gain. If the block then lands on a QAM grid, it was a single beamformed stream (or a precoder I don't model).
4. **Two layers, rank 2.** Two different data streams at the same time on the same squares, which doubles the speed. The phone needs two antennas to separate them. I have one, so I hear their sum, a cloud. These blocks end up as **"unresolved"**. That isn't a failure of the decoder; it's physics.

---

## Part 12: sorting each resource block by modulation

![QPSK, 16, 64 and 256-QAM grids, and the steps of the classifier](lte_fig_classify.svg)

LTE chooses the modulation per user from how good that user's signal is:

- **QPSK**: 2 bits per square, the most robust;
- **16-QAM**: 4 bits;
- **64-QAM**: 6 bits;
- **256-QAM**: 8 bits, only for excellent signals.

My unit of work is a **PRB pair**: one resource block for one whole subframe, about 130 data squares after skipping CRS, control, sync and PBCH.

For each PRB pair, after a quick check that it carries anything at all, the decoder:

1. produces candidate symbol sets, one per transmission-scheme hypothesis (Part 11);
2. for each candidate, tries the grids **from smallest to largest**: scale to unit power, fit one complex gain, measure the mean squared distance to the nearest grid point;
3. compares that error with what a random cloud would score on the same grid (the grid's "floor");
4. accepts **the first grid** the points fit much better than chance. The thresholds are 0.35, 0.40, 0.65 and 0.40 times the floor for QPSK, 16, 64 and 256-QAM. In signal-quality terms: 64-QAM is accepted down to about 20 dB MER, 256-QAM only from about 28 dB;
5. if nothing fits: **unresolved**.

**Why smallest first:** a denser grid always fits better. Clean QPSK points sit close to *some* 256-QAM point too. Asking "best fit?" would call everything 256-QAM; asking "does it fit much better than chance?" in order stops at the true one.

**Why 256-QAM is strict:** a noisy 64-QAM cloud can look like a sparse 256-QAM grid. With a 28 dB requirement, a block in my 256-QAM plot really is 256-QAM, at the cost of missing some.

**MER** (modulation error ratio) is the measure of quality throughout: average symbol power divided by average error power, in dB. Higher is cleaner. It's the number every `[pdsch]` line reports per modulation.

To save CPU, the classifier runs on every 8th frame (on the same frames as the MIB check, so the channel estimate is shared). The plots and statistics are samples, not every block. The decoder uses about 40 % of real time on my test machine.

---

## Part 13: what the screens show

The screens I describe from here on come from an evening session with the same flowgraph (18:37, gain 28.3 dB), when the cell was much busier than during the early-morning run whose log fills Parts 16 and 17.

**PBCH constellation:** four tight clusters, the MIB's QPSK after transmit-diversity combining. If these are clean, sync, channel estimation and the two-antenna maths are all working.

**Control region:** four groups that smear outward along lines through the centre. That smear is in amplitude, not phase: the tower sends different control messages at different power levels (more power for a phone far away). It's normal.

**PDSCH: QPSK, 16-QAM, 64-QAM:** the grids, each filled only by blocks the classifier put there:

- **QPSK** is the busiest plot in the evening: four big, round clusters. They're wider than the PBCH's, so these users are served at a lower signal quality, typically phones indoors or far away (medium confidence).
- **16-QAM** shows sixteen clear clusters.
- **64-QAM** shows the 8 × 8 grid, fuzzier, as expected at about 23 dB.

**PDSCH: 256-QAM:** empty that evening. In the morning run, a handful of blocks above 28 dB turned up now and then.

**Unresolved:** a round cloud, mostly rank-2 transmissions.

**The two rasters** (the resource grid and the modulation map) get the next two parts to themselves.

**What I can't see:** which user a block belongs to, or what's in it. That information sits in the control channel spread over the whole 10 MHz, and the data itself is encrypted. My display shows *how* the cell talks, never *what* it says.

---

## Part 14: reading the resource-grid raster

![How to read the resource-grid raster (top) and the modulation-map raster (bottom), with the patterns explained](lte_fig_rasters.svg)

### What it is

The resource-grid raster is the closest thing I have to looking straight at the radio. It shows the power of every one of the 73 FFT bins I keep, for every OFDM symbol, before any decoding:

- **one column = one sub-carrier**, from −36 on the left through the DC bin at 0 to +36 on the right;
- **one row = one OFDM symbol** (66.7 µs); 14 rows make a 1 ms subframe, and the display stacks **280 rows = 2 consecutive frames**;
- **darkness = power**, on a 10 to 45 dB scale: black is strong, white is (almost) nothing.

To save CPU, a stock Keep M in N block passes only 2 frames out of every 20 to this display. Every 0.2 s it shows a fresh pair of frames, with subframe 0 at the top. It's a series of 20 ms snapshots, not a continuous scroll: the 180 ms between two pictures are never shown.

### Why the raster gets messages, not a stream

GNU Radio's Time Raster sink has a trap. Fed an ordinary sample stream, it draws **one row per update period** (0.1 s) and throws the rest away. Its source code (`time_raster_sink_f_impl.cc`) sends a row to the screen only when the update timer has run out. A stream-fed raster would therefore stack single symbols picked almost at random, 0.1 s apart. The CRS sub-carriers would come out as solid black columns, and the PSS, SSS and PBCH rows would almost never appear.

With a **message** input (`msg_float`), the same sink draws every row of a message at once and sizes itself to the message. So Stream to Tagged Stream cuts the stream into packets of 280 × 73 values, Tagged Stream to PDU turns each packet into one message, and the raster draws the whole pair of frames in one go. It's three stock blocks, and the picture really is 280 consecutive OFDM symbols. The same rule is why the modulation-map raster below has an update period of 0.04 s: shorter than its 80 ms between rows, so no row is dropped.

### The patterns

**Dashed vertical lines: the reference signals (CRS).** The tower sends its CRS whether or not anyone is being served. Cell 389 has two antenna ports, and together they occupy **every third sub-carrier** in symbols 0, 4, 7 and 11 of every subframe. That's 4 rows in 14, always on the same sub-carriers, so they form **columns of short black islands**, evenly spaced, 3 bins apart. On a small window they can blur into near-continuous lines. They're my receiver's health check:

- **straight and sharp:** timing and frequency are locked;
- **fading out:** too much frequency offset makes symbols leak into each other, and the lines would smear first;
- **slanting:** the timing would be drifting.

**The white column in the middle: the DC sub-carrier.** Never used by LTE, so it stays white. If it ever turns dark, the RTL's DC spike is showing through and the tuning isn't exactly at the carrier centre.

**Dark horizontal bands across the full width: the control region and the broadcast symbols.**
- The first 1–3 symbols of every subframe carry PDCCH, PHICH and PCFICH, spread across the whole carrier. They show up as dark bands **every 14 rows**, 20 per picture.
- In subframes 0 and 5 there are two more full-width rows (SSS and PSS), and in subframe 0 four more (the PBCH). These broadcast rows have slightly white ends: the PSS and SSS use only 62 of the 72 sub-carriers, leaving 5 empty on each side.

If these bands land at regular 14-row spacing, the frame alignment is right.

**Speckled grey rectangles: user data.** A rectangle **12 sub-carriers wide** (one resource block) and **about 11 rows tall** (the rest of a subframe after the control region) is one resource block carrying PDSCH in that subframe. It's speckled because QAM points have different amplitudes: in 64-QAM a corner point carries 49 times the power of an inner point. QPSK blocks look a flat even grey; 16- and 64-QAM blocks look grainy. Several adjacent rectangles in one subframe usually mean one user got a wide allocation.

**White rectangles with only the black dashes: empty resource blocks.** Nobody was scheduled there in that subframe. Only the always-on CRS remain.

**Lighter vertical bands across all rows: a fade.** If a few neighbouring sub-carriers are lighter in every row, data and CRS alike, it's the radio channel. Reflections cancel at some frequencies (frequency-selective fading). The channel estimator corrects for it, as long as it isn't too deep.

**Different shades of grey between rectangles:** the tower doesn't send every user at the same power, and with precoding the two antennas' signals add up differently at my antenna for different users. A darker rectangle isn't necessarily a "better" user.

### My evening screenshot

The rows and sub-carriers below are read off the axes (±2 rows):

- **Almost everything is dark and grainy.** In those two frames the middle six resource blocks carried data in nearly every subframe: an evening cell, busy.
- **The white DC column** runs straight down the middle, as it should.
- **Two white strips with short black islands in them.** These are empty resource blocks, and the islands are the CRS that remain when nothing else is sent.
  - Rows 101–111 are the data part of subframe 7 in the first frame. That strip runs from sub-carrier −12 to +36: resource blocks 2 to 5 were empty, and only the lowest two carried data.
  - Rows 241–251 are subframe 7 of the second frame. That strip runs from −36 to +24: blocks 0 to 4 were empty, and only the top one carried data.
  - Both strips fall in subframe 7, 10 ms apart. From a single picture I can't tell whether that's a scheduling pattern or a coincidence (low confidence either way). A few more snapshots would show it.
- **The control rows and the PSS/SSS/PBCH rows hardly stand out here.** On a busy cell the data around them is just as strong, so a band of control symbols looks much like a band of data. They're clearest on a quiet cell, as in the sketch in Fig. 9, or with a tighter intensity range.

### What it means to the receiver

This display checks the receiver itself, not the cell:

- **regular dashed columns, a white DC column and full-width bands at a fixed spacing:** sync, frequency and frame timing are all right, and every later stage is working on correctly aligned squares;
- **a thin dark vertical line that isn't on the CRS spacing:** a continuous interfering carrier;
- **the whole picture dark and blotchy:** the dongle is overloaded; lower the gain.

It's also a raw view of the cell's load before any decoding: count the grey rectangles.

---

## Part 15: reading the modulation-map raster

### What it is

The modulation map is the decoder's **verdict**: one coloured cell per resource block per subframe, the same blocks that feed the four QAM plots:

- **one row = one classified frame.** The classifier runs on every 8th frame, so rows are **80 ms apart**, and 200 rows cover the last 16 seconds;
- **70 columns = 10 subframes × 7 resource-block slots.** The x-axis numbers 0 to 10 are subframe numbers; each unit holds 7 narrow columns;
- **colour = the class:**

| Value | Colour (as on my screen) | Meaning |
|---|---|---|
| 0 | teal | empty: this resource block carried no data in this subframe |
| 1 | cyan | QPSK |
| 2 | green | 16-QAM |
| 3 | orange | 64-QAM |
| 4 | red | 256-QAM |
| 5 | white | unresolved: rank 2 (two layers), multi-user, or too noisy for its grid |

### The patterns

**Thin teal vertical stripes, one per subframe: the unused 7th slot.** A 10 MHz carrier has an even number of resource blocks (50), so the middle 72 sub-carriers cover exactly 6 of them. The 7th slot exists only for 5 or 15 MHz carriers, where the middle cuts two blocks in half. On this cell it never carries anything, so it stays teal in every row.

**Teal background: idle resource blocks.** Most of the time the middle six blocks are empty. In my run they carried data only about a fifth of the time; this was early in the morning.

**Horizontal bands of colour lasting many rows: a burst of traffic.** When dozens of consecutive rows fill with colour, one or more phones are moving a lot of data for seconds at a time: a download, a video, an app update. In the early morning that's an occasional event. In my evening screenshot the whole 16 seconds is one long band.

**A whole row in one colour across all six blocks of a subframe:** one user got all the middle resource blocks for that millisecond. Colours that change from one subframe to the next within a row are the scheduler switching users every millisecond.

**Isolated cyan or green cells:** short transmissions: a paging message, a small packet, a chat notification, a phone at the cell edge being served cautiously in QPSK.

**Columns that stay white for many rows on one resource block:** if one position keeps coming out unresolved while its neighbours resolve, that block may be hit by interference or a deep fade at my antenna. It's worth comparing with the resource-grid raster.

### My evening screenshot

- **Nearly every row is full.** Over the 16 seconds on screen, the middle blocks were busy most of the time, a long way from the morning run's 22 %.
- **Cyan dominates, then white.** Most data in the middle went out as QPSK, with plenty of two-layer (unresolved) blocks and only scattered green and orange. That matches the constellations: many users served cautiously, few near enough for 64-QAM. Evening traffic is more mixed (more phones, more of them indoors), so the scheduler picks robust modulations more often (low confidence: it's a guess from one screenshot).
- **The thick teal columns** are the unused 7th slot of each subframe, now easy to spot because everything around them is coloured.
- **A teal block in subframes 7 to 9, about rows 60 to 80:** those resource blocks were idle for about 1.6 s (20 rows × 80 ms) while the first half of each frame stayed busy.

### What it means to the receiver

- It's a **map of link adaptation**: the tower choosing, user by user and millisecond by millisecond, how many bits per square it dares to send. Orange and red mean users near the tower; cyan means distant or shielded ones; white means MIMO at work.
- It's a **load meter** for the middle of the carrier: the share of non-teal cells. The `[pdsch]` line's "carried data" percentage is the same number, averaged over 5 seconds.
- It's only as good as the channel estimate. If the whole map turns white while traffic is clearly visible in the resource grid, check the PBCH plot: if that's no longer four clean dots, the problem is the receiver, not the cell.

**Two caveats.** The map shows only one frame in eight, and only 6 of the carrier's 50 resource blocks: a keyhole view of the cell, sampled. And the colours are my classifier's best fit, not the scheduler's actual decision, which travels in the control channel I can't fully see. In particular, white means "no single-layer QAM grid fits": usually rank 2, sometimes simply a 64-QAM block too noisy to resolve.

---

## Part 16: the console, line by line

### Starting up

```
Generating: "C:\Users\Handiko\Downloads\lte_mib_qam.py"
Executing: C:\Users\Handiko\radioconda\python.exe -u C:\Users\Handiko\Downloads\lte_mib_qam.py
```
GNU Radio Companion turns the flowgraph into a Python program and runs it with radioconda's Python. `-u` means unbuffered output, so log lines appear immediately.

```
agc2_cc :info: set_min_output_buffer on block 1 to 2097152
LTE Sync (PSS, CFO, CP removal) :info: set_min_output_buffer on block 3 to 2048
stream_to_vector :info: set_min_output_buffer on block 5 to 16384
```
These are the buffers I asked for, confirmed:
- 2,097,152 samples after the AGC (about 1.1 s at 1.92 MS/s);
- 2048 symbols after the Sync block (about 0.15 s);
- 16,384 symbols of 73 bins before the decoder (about 1.2 s).

They let the Python blocks pause for a moment (a Viterbi decode, an ASN.1 print) without the dongle overflowing. The block numbers are GNU Radio's internal ones.

```
[WARNING] SoapyVOLKConverters: no VOLK config file found. Run volk_profile for best performance.
```
VOLK is the library of fast maths routines GNU Radio uses. Without a profile it uses generic versions. Running `volk_profile` once in the radioconda prompt benchmarks your CPU and saves the fastest choices. Harmless, but free speed.

```
Found Rafael Micro R820T tuner
[INFO] Opening Generic RTL2832U OEM :: 00000001...
Found Rafael Micro R820T tuner
Enabled direct sampling mode, input 2
[R82XX] PLL not locked!
Disabled direct sampling mode
[INFO] Using format CF32.
```
The Soapy driver finds the dongle (serial 00000001, an R820T tuner) and opens it. While applying its default settings it briefly switches "direct sampling" (a mode for HF reception that bypasses the tuner) on and off. During that moment the tuner's synthesiser reports **PLL not locked**. Then direct sampling is off, the tuner is set to 930 MHz, and everything locks. How sure am I that this is harmless: **high**. If the PLL really were unlocked, nothing would decode, and the next line is a PSS at metric 0.85. **CF32** means samples arrive as complex 32-bit floats.

### Locking on

```
[sync] PSS found: N_ID2 = 2, metric 0.85, CFO +187.0 Hz (+0.21 ppm at 900 MHz), frame start at sample 4546
```
Part 5:
- PSS root 34, so N_ID2 = 2;
- a strong match (0.85);
- the signal 187 Hz off (+0.21 ppm beyond my 34 ppm setting);
- frame boundary 2.4 ms into the stream.

```
[cell] PCI 389: SSS 25.5x the median; frame boundary is 5 ms later than the sync block assumed
******* MESSAGE DEBUG PRINT ********
Cell found: PCI = 389 (N_ID1 129, N_ID2 2), normal cyclic prefix
************************************
[sync] frame grid moved by 5 ms (subframe 0 now starts each frame)
```
Part 6: the SSS picks group 129 with a score 25 times above the crowd, PCI = 389. "Normal cyclic prefix" is the standard variant; the other, extended cyclic prefix, is for very large cells. The Sync block had locked onto subframe 5, so the decoder sends `half` and the grid moves.

The `*** MESSAGE DEBUG PRINT ***` frames come from GNU Radio's Message Debug block, which prints whatever arrives on the decoder's text port. The `[...]` lines without that frame are my blocks' own log. That's why the MIB appears twice: once in one long log line with `|` separators, once nicely laid out through Message Debug.

```
[pbch] MIB  (decoded from 1 frame, CRC mask -> 2 antenna ports) | dl-Bandwidth = n50 ...
```
Part 10.

### Steady state

```
[sync] locked: PSS metric avg 0.84 (min 0.71), CFO +168.3 Hz
```
Every 5 seconds the Sync block reports the average and worst PSS metric of the last 500 frames, and its current frequency estimate. Through my run the average stayed at 0.81–0.93 and the worst at 0.68–0.83. The frequency crept down from +201 Hz to about −20 Hz in eight minutes: the dongle's crystal warming up, a change of 0.24 ppm.

```
[pdsch] last 5 s, centre 6 PRB pairs/frame: 50% carried data | QPSK 0% (MER 12.5 dB, data vs port-0 CRS -0.7 dB),
        16QAM 35% (MER 19.4 dB, data vs port-0 CRS -0.6 dB), 64QAM 3% (MER 22.6 dB, data vs port-0 CRS -0.6 dB),
        unresolved 60% | schemes: precoded rank 1, PMI 2 301, precoded rank 1, PMI 1 294, blind rank 1 84,
        precoded rank 1, PMI 3 59 | CFI counts n/a
```
The decoder's 5-second summary. Field by field:

- **centre 6 PRB pairs/frame**: 6 resource blocks in the middle, each counted per subframe. 6, not 7, because of the even bandwidth.
- **50 % carried data**: half of the middle PRB pairs had anything in them; the rest were empty. In my run this ranged from 0 to 70 %, with a median of 17 %. I ran this in the early morning; I'd expect higher numbers in the evening (medium confidence).
- **QPSK 0 %, 16QAM 35 %, 64QAM 3 %, unresolved 60 %**: shares of the PRB pairs that carried data. (Rounded: "QPSK 0 %" means a few blocks, under half a percent.)
- **(MER 19.4 dB …)**: the average signal quality of the blocks accepted as that modulation. It's measured *after* acceptance, so it's always above that grid's threshold. Over the run: QPSK about 17 dB, 16-QAM 19.5, 64-QAM 23.2, 256-QAM 28.6 (medians).
- **data vs port-0 CRS**: how strong the data squares were compared with antenna port 0's reference signals. It mixes two things: the tower's power setting for data, and how the two antennas' signals combine at my antenna for that scheme. So I treat it as a rough indicator only. It clusters around 0 dB and around +5 dB (precoded blocks whose two antennas add up), with a rare −7 to −9 dB group of weak QPSK blocks. The tower probably sends less power to those because the users are close and need little (low confidence).
- **schemes**: the four most frequent winning hypotheses in these 5 seconds, with counts. Here precoding with PMI 2 and PMI 1 dominates: one or two phones near me sending CQI/PMI reports.
- **CFI counts n/a**: no PCFICH piece in the middle for this cell (Part 10).

### When it slips

```
[sync] PSS lost, re-acquiring
[sync] PSS found: N_ID2 = 2, metric 0.83, CFO +201.5 Hz (+0.22 ppm at 900 MHz), frame start at sample 5455992
[decoder] sync re-acquired: restarting cell search
```
"Lost" means 10 frames in a row (100 ms) with the PSS well below a quarter of its normal strength. The Sync block then searches again around its last *stable* frequency, finds the same cell at the same frequency, and the decoder starts over: cell ID, 5 ms check, MIB. Each recovery took a fraction of a second. It happened **10 times in 8 minutes**. Part 17 shows that no samples were lost when it happened, which says something about the cause.

### Closing

```
>>> Done (return code 1)
```
GRC reports the program's exit code. 1 instead of 0 means Python ended with an error status. With GNU Radio Qt flowgraphs on Windows this commonly happens when the window is closed while blocks are still in the middle of a work call. Since this appeared when I closed the window, I read it as harmless (medium confidence). If it ever appears while the window is still open, the lines just above it will name the error.

---

## Part 17: the run in numbers

![CFO over 8 minutes with the re-syncs, MER per modulation for every report, and the modulation mix per report](lte_fig_results.svg)

| What | Result |
|---|---|
| **Duration** | about 7 min 50 s |
| **Cell** | PCI 389 (N_ID1 129, N_ID2 2), Telkomsel, Band 8, 930.0 MHz |
| **Carrier** | 10 MHz (50 RBs), 2 antenna ports, normal cyclic prefix, PHICH normal / Ng = 1, no LTE-M |
| **PSS metric** | 0.81–0.93 average per 5 s, worst frame 0.68–0.83 |
| **CFO** | +201 Hz → −21 Hz (0.24 ppm of warm-up drift) |
| **MIB** | 11 decodes, every one from a single frame |
| **Re-syncs** | 10, each recovered within a second, same cell, same frequency |
| **Middle RBs carrying data** | 22 % on average, median 17 %, highest 70 % |
| **Mix of data blocks** (average of 94 reports) | QPSK 8 %, 16-QAM 11 %, 64-QAM 14 %, 256-QAM 0.1 %, unresolved 65 % |
| **MER, median** | QPSK 16.8 dB, 16-QAM 19.5, 64-QAM 23.2, 256-QAM 28.6 |
| **Schemes** (top-4 tallies) | precoded PMI 0: 5985, PMI 3: 4638, PMI 1: 4627, transmit diversity: 4265, PMI 2: 4114, blind rank 1: 2196 |

What I read from it:

- **Two-thirds of the data I saw was rank-2 MIMO** (or too noisy to resolve). Telkomsel's scheduler sends two layers whenever it can. (How sure: medium-high. Rank 2 is the only thing that looks like a round cloud on clean, well-equalised blocks, and those blocks sit next to crisp 64-QAM ones from the same moments.)
- **Among the single-layer blocks, 64-QAM was the most common, then 16-QAM, then QPSK.** The users near me have good signals.
- **256-QAM is real but rare.** Five reports caught a few blocks, each above 28 dB MER, so they passed the strict test. Telkomsel does use 256-QAM on this cell (medium confidence), but most 256-QAM blocks are probably below what my dongle can resolve. An RTL-SDR tops out around 25–30 dB MER.
- **Precoding with all four PMIs, plus transmit diversity and a slice of beamforming.** Different phones in different spots get different tilts, a live picture of closed-loop MIMO.

### A cross-check: the frame numbers

Each re-sync prints the sample number where the new frame starts, and each fresh MIB prints the frame number. If no samples were lost in between, the number of 10 ms frames between two re-syncs (samples ÷ 19,200) should match the jump in frame number, modulo 1024. From the third re-sync onwards, all eight intervals match **to within one frame**. For example, 4378 frames ≡ 282 mod 1024, and the frame number went from 29 to 312, a jump of 283.

So the dongle didn't drop samples, and the re-syncs weren't USB hiccups. Something on the radio side made the PSS vanish for more than 100 ms ten times. My best guess is a phone nearby transmitting on the Band 8 uplink (880–915 MHz) and briefly overloading the dongle, or a deep fade (low confidence). The next version should log the PSS metric around each loss to find out.

### A small quirk

Every one of the 11 locks in this log needed the 5 ms correction. At the very first lock that's a coin toss. After a loss, though, the Sync block restarts its search exactly at the old frame boundary. A sample or two of timing drift puts the first PSS it sees just before that boundary, and it wraps to the other half. It's harmless (one message, one frame later it's right), but it's a quirk to fix.

---

## What I can't (and won't) decode

- **The control channel.** It's spread over all 10 MHz; I see a sixth of it. So I can't read the scheduler's own decisions: which modulation, which user, which block. Everything in Part 12 is inferred from the constellations themselves.
- **System information (SIB1 and onwards).** It's scheduled through that same control channel, often outside the middle, and coded with a turbo code I haven't implemented.
- **User data.** It's encrypted, and it's someone's. Even if the rest were possible, I wouldn't. My plots show how the tower talks, not what it says.
- **Two-layer data.** It needs two receive antennas.
- **4-antenna cells, extended cyclic prefix, MBSFN subframes.** These are implemented following the spec (4 ports) or not at all, and untested: my test transmitter only does 2 ports, and this cell is 2 ports.

---

## How to run it

1. Find the carrier in Gqrx: a wide flat block with a small notch in the middle. Note the notch frequency (it's on a 100 kHz raster) and your dongle's ppm.
2. Open **lte_mib_qam.grc**. Set **LTE carrier centre** to the notch (930.0e6 here), **RTL ppm** (34), **RTL gain** (start at 30 dB).
3. Optional: `radioconda\python.exe -m pip install pycrate` to print the MIB as ASN.1. Also run `volk_profile` once.
4. Run. Within a second: `[sync] PSS found`, `Cell found`, the MIB, then constellations filling in, and `[pdsch]` every 5 s.

A few notes:

- **`[sync] searching…` forever:** wrong frequency, or not the carrier centre. The sync block only searches ±10 kHz.
- **16-QAM fuzzy, 64-QAM empty:** try the gain at 25, 30 and 35 dB and watch the MER numbers. Too much gain overloads the dongle; too little lets noise in.
- **Lots of "unresolved":** normal on a busy carrier (rank 2).
- **`O` characters in the console:** the laptop isn't keeping up and samples are being dropped. Close other programs.

---

## TODO

There's a lot of room for improvement!

- **Log the PSS metric around each loss** to find out what knocks it out.
- **Fix the half-frame wrap after re-syncs** (the quirk above).
- **Hide the always-empty 7th column** for even-bandwidth carriers.
- **Contrast sliders for the resource-grid raster**, so the control and PSS/SSS/PBCH rows stand out on a busy cell too.
- **A labelled resource grid** next to the raw one: every square coloured by what the decoder knows it is (CRS port 0/1, PSS, SSS, PBCH, control, data, empty). Made for showing LTE to other people.
- **Track which PMI and modulation follow each other over time**: one phone's channel reports, seen from outside.
- **A turbo decoder,** to try SIB1 when it happens to land in the middle.
- **Two RTL-SDRs sharing one clock** (a known modification) for two receive antennas: then rank-2 blocks become separable too.

---

## Acknowledgements

- The **GNU Radio** project, and **radioconda** for making it painless on Windows.
- **3GPP**, for an LTE specification complete enough to build a receiver from.
- **srsRAN**, whose eNodeB example generated the LTE test signals I checked every part of this decoder against, and whose NB-IoT and LTE code I read when the spec was ambiguous.
- **pycrate** (Benoit Michau), for decoding the MIB into readable ASN.1.
- **Telkomsel's cell 389**, for sending crisp PSS and a cheerful mix of 16- and 64-QAM to whoever lives near me, at six in the morning.

__[GNU RADIO PROJECT INDEX](https://handiko.github.io/GNU-Radio-Projects-Index/)__
