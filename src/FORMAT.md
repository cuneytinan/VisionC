# VisionC file format VSC7 (version 1.0)

**English** · [Türkçe](#visionc-dosya-biçimi-vsc7-sürüm-10)

**Stability.** Since VisionC 1.0 (30 December 2026) this format is fixed: every later version opens the files written by 1.0. A new
coder gets a new format number; the meaning of the numbers and fields below does not change. Files of 0.16–0.21 open as well.

All numbers are little-endian. `vu` = unsigned LEB128 (7 bits per byte, low bits first, at most 10 bytes).
`zz` = the zigzag `vu` of a signed integer (0, −1, 1, −2 … → 0, 1, 2, 3 …).

## 1. Header

| Field | Type | Description |
|---|---|---|
| magic | 4 bytes | `VSC7` |
| format | u8 | 3 = 2-bit DNA stream; 4 = fast core; 6 = main model, also mode 1 and mode 2 (below); 7 = main model + verified candidates and seed pattern (0.17). Any other value is invalid |
| mode | u8 | 0 = FASTA/DNA parsing, 1 = raw (general text model), 2 = store (uncompressed) |
| size | vu | size of the original file in bytes (< 2^32 − 16) |
| digest | u64 | FNV-1a 64 digest of the original file (offset basis 0xcbf29ce484222325, prime 0x100000001b3) |

**Format.** Says which coder wrote the DNA stream: 3 = level 0 (flag b3), 4 = levels 1, 2 and 3 (flag b4), 6 = main model
(levels 4 and 5; also the removed level 3 of 0.17), text mode (mode 1), store mode (mode 2) and files without any base;
7 = main model + verified candidates (since 0.17, in the levels of the main model when n ≥ 2^20 bases; shorter sequences are
written in format 6 and the file is identical to 0.16's). 0, 1, 2 and 5 were used in development versions; the decoder rejects
them and they will not be reused. The 0.18 decoder opens every file of 0.16 and 0.17; 0.16 does not know format 7 or ids 3 and 4
of format 4, and 0.17 does not know ids 5 and 6 of format 4 (from 0.18, level 3). 0.19 to 1.0 use the same format and differ
from 0.18 in speed and memory; the only files that changed are those of `-4` on sequences longer than 2^28 bases (since 0.20: other
settings there; they are in the header, so 0.17 and later open these files).

**mode 2:** followed by the `size` bytes of the original file.
**mode 1:** followed by the whole file as a single stream coded with the text model (§4), up to the end of the file.
**mode 0:**

| Field | Type | Description |
|---|---|---|
| flags | u8 | b0 = the last line has a line ending; b1 = the main line ending is CRLF; b2 = the model settings are those of `-5` (short form; `-6` in 0.15, and the command-line default until 0.16); b3 = 2-bit DNA stream (format 3 only, b2 = 0); b4 = fast core (format 4 only, b2 = b3 = 0); b5 = corrective network on (format 6 or 7 only, with b2 = 1) |
| n | vu | number of bases in the DNA stream (ACGT/acgt) |
| fast core | | only if n > 0 and b4 = 1: id (u8, 0…6); for ids 0, 4 and 6 the explicit setting fields; for ids 3 and 4 then the seed pattern; for ids 5 and 6 then the fields of the strong core (below). In this case the next five rows are absent |
| tables | 4 × u8 | only if n > 0, b3 = 0 and b4 = 0: HBH, K2B, MTB, R1B (table sizes in bits) |
| seed pattern | u8 [+ u32] | only if the format is 7 and n > 0, right after R1B (also when b2 = 1): SPW (span); if SPW > 0, then SPM (u32). See below |
| model settings | | only if n > 0, b2 = 0, b3 = 0 and b4 = 0: tree type (`c`/`z`), tree order (4 × 2 bits), ir, model flags (b0 repeat sets, b1 SSE, b2 indel, b3 network, b4 replacement), K2, K2S, MX, NLIM, NH, RK, S11, PA4, PB4 (u8), RMAX (vu), RG, RBETA, RLIM, IND_T, LWINIT, LR, LR2, NLR (8 × zz) |
| regime fields | | only if n > 0, b2 = 0, b3 = 0 and b4 = 0, after the model settings: YER (u8), OZ (vu, ≤ 2047), YR (5 × u8), HAR, HAR2, GCR (u8), HAE[3], HAE2[3], GCE[3] (9 × vu) |
| verification fields | | only if the format is 7, n > 0 and b2 = 0, after the regime fields: DGVT (u8, threshold 1…32), DGNT (u8, 0…8), DGM0 (u8, 0…32), DGGAM (zz, Q16, 0…4·65536), DGLMAX (zz, Q16, LMIN…0) |
| directory of the 4 streams | | in this order: headers, layout, exceptions, mask; for each, the raw size (vu) and, if the raw size > 0, the compressed size (vu) |

**2-bit DNA stream (b3 = 1, level 0).** There are no model fields. The four streams are stored raw: compressed size = raw size,
followed by the bytes of the stream as they are. After the streams, the rest of the file is exactly ⌈n/4⌉ bytes: each byte holds
4 bases, the first base in the top two bits (A = 0, C = 1, G = 2, T = 3); unused bits of the last byte are 0 (the decoder treats
any other value as corrupt). At level 0, files that are not DNA are stored with mode 2 (as they are).

**Fast core (b4 = 1, levels 1, 2 and 3).** A lean DNA model separate from the main model; the four streams are compressed with the
text model (§4) as in the main model, and the DNA stream runs to the end of the file. If the `id` is 1 or 2, the settings are the
defaults of that level and the table sizes are derived from n: lg = the smallest integer with 2^lg ≥ n (0…40); highest order =
⌊(lg + 1) / 2⌋ + 1, clamped to 6…11 (u); index bits IB = lg + 1, clamped to 16…24; hash table bits HB = IB. Common settings:
RK 12, DW 16, DT 9, reverse complement on, tree 2, LIM 15, CL 24, SMR 6. Id 1: three context models, orders 1, ⌊(1 + u) / 2⌋, u;
no pointers, no correction table, VT 22, MSH 15. Id 2: four context models, orders 1, 1 + ⌊3(u − 1) / 10⌋, 1 + ⌊7(u − 1) / 10⌋, u;
6 pointers, correction table on, VT 24, MSH 16. (On a large sequence u = 11: id 1 → 1, 6, 11; id 2 → 1, 4, 8, 11.)
This rule is part of format 4. `id` 3 is the settings of id 2 + a seed pattern; `id` 4 is the explicit fields of id 0 + a seed
pattern (both from 0.17; the pattern is described below). If the `id` is 0, the settings are written explicitly:

| Field | Type | Limits |
|---|---|---|
| number of models | u8 | 1…4 |
| orders | u8 per model | 1…32 (order ≤ 12: direct table, 4^order slots; larger: hash table, 2^HB slots) |
| HB, NP, RK, IB | 4 × u8 | hash table bits and index bits 12…ceiling (ceiling = lg + 3, clamped to 16…30); number of pointers 0…8; seed length 8…32; 2·RK ≥ IB (if equal the index is direct, otherwise hashed) |
| VT, DW, DT | 3 × u8 | verification threshold 1…32; drop window 1…32; drop threshold 0…DW |
| flags | u8 | b0 reverse complement, b1 correction table, b2–b3 tree (0, 1, 2) |
| LIM, CL, MSH, SMR | u8, u16 (big-endian), u8, u8 | counter limit 1…15; probability clamp 0…2047; mixer shift 8…24; hit table shift 1…12 |

Model (full definition: `visionc.c`, `hk_calis`; all arithmetic is integer, shifts are arithmetic):

- **Base → two bits.** Tree 0: first bit {A,T} = 0 / {C,G} = 1, second bit code >> 1; tree 1: the high and the low bit of the
  code; tree 2: first bit code & 1 ({A,G} = 0 / {C,T} = 1), second bit code >> 1. Every base is coded with two binary decisions:
  node 0 (first bit), node 1 + first bit (second bit).
- **Slot (8 bytes).** 16 bits for each of the three nodes: probability (12 bits) << 4 | counter (4 bits), initially 2048 and 0; +
  a 16-bit check. Update: if the bit is 1, p += ((4095 − p) · RT[counter]) >> 16; if 0, p −= (p · RT[counter] + 65535) >> 16;
  RT[n] = ⌊655360 / (10n + 16)⌋; p is clamped to [CL, 4095 − CL]; the counter grows up to LIM.
- **Context model.** In a direct table the index is the last k bases (the newest base in the two lowest bits). In a hash table
  h = hash(the k − 1 bases before the newest base, k) (the hash function of the main model); group = the top HB − 2 bits of h;
  slot = 4 · group + newest base; check = ((h >> 8) & 0xFFFF) | 1; a slot whose check does not match is reset and taken over.
- **Pointers (NP > 0).** After every base, if i ≥ 48: the index entries for the seed of the last RK bases and for the seed of its
  reverse complement are read in the next step (at the same moment i is written to the entry of the forward seed); the candidate
  read is verified in the step after that with the match mask of the last 32 bases, and if at least VT bases match, a pointer is
  created (the mask is the initial value of its hit history). A candidate is skipped if a pointer with the same position and
  direction already exists; if there is no free place, it replaces the weakest pointer when that pointer has a lower score (the
  number of hits in the history). A pointer advances one position with every base (moves back in reverse complement) and a hit
  bit is appended to its history; a pointer is dropped when its hits over the last DW steps fall below DT or when it reaches the
  start of the sequence. Pointers are kept ordered by score (a single bubble pass per step).
- **Hit tables.** State of a pointer = tier (0…7) × last 8 outcomes. Tier: if the current run of uninterrupted hits is ≥ 24, then
  3 (24–31), 4 (32–63), 5 (64–127), 6 (128–255), 7 (≥ 256); otherwise, from the number of hits in bits 8 to 23 of the history,
  0 (≤ 8), 1 (9–12), 2 (13–15), 3 (16). Two tables (first bit correct; second bit correct given that the first bit was correct),
  16-bit probabilities, initial values ⌊65535 · (2c + 10) / 27⌋ and ⌊65535 · (6c + 3) / (4c + 20)⌋ (c = number of hits in the last
  8 outcomes), update 2^−SMR.
- **Correction table.** Context = (the base predicted by the best pointer, or "none") × its tier × last 2 bases; a 16-bit
  probability per node, initially 32768, update 2^−5.
- **Mixer.** Inputs (Q8): ST16[probability] of each model, the ST16 of the correction table, ± ST16[hit probability] for each
  pointer (at the second node only the pointers that got the first bit right), constant 256. Probability = SQT(Σ weight · input >> 16),
  clamped to [32, 65503]. Weights are Q16, initially: models 26000, correction table 16000, best pointer 30000, the others
  15000, constant 0; update weight += (input · error + 2^(MSH−1)) >> MSH, saturating at ±2^24. Weight set: if there is an active
  pointer, min(count, 3) × the tier of the best pointer, and at the second node also "did the first bit agree with the best
  pointer"; otherwise the counter of the highest-order model at that node (>> 1 in settings with pointers).
- **Arithmetic coder.** The same as in the main model (32 bits; at most 1 byte at the end; the decoder reads missing bytes as 0).
- **Seed pattern (ids 3 and 4).** After the explicit fields (id 4) or the settings of id 2 (id 3): span (u8, 8…32) and mask (u32,
  little-endian). Conditions: bits 0 and (span − 1) of the mask are 1, bits from span upwards are 0, the number of ones = RK
  (≤ 31), NP > 0. The index key is gathered from the last span bases, taking those at the distances whose mask bit is 1 (distance
  0 in the two lowest bits); if 2·RK ≤ IB it is used directly, otherwise hash(key, RK) >> (64 − IB). The alignment of a
  reverse-complement candidate is b0 = pr − span − 2 (pr − RK − 2 with a contiguous seed). The rest (the 32-base check, VT) is the
  same.

**Strong fast core (ids 5 and 6; from 0.18, level 3).** The same context models, pointers, hit tables, correction table and
arithmetic coder as the fast core, plus an index with several slots per bucket and the components in the EK byte. Fields:

- `id` 5: the settings are those of id 2 with these differences: 8 pointers, 4 slots per bucket (S = 4), an SSE context of 6 bases
  (SSEB = 6), IB = lg − 1 (clamped to 16…24), HB = IB. Then EK (u8) and the seed pattern: span (u8; 0 = contiguous seed, no mask is
  written) and, if span > 0, the mask (u32, little-endian; same conditions as for ids 3 and 4).
- `id` 6: the explicit fields of id 0 (same order and limits), then S (u8, 1…16), SSEB (u8, 2…8), EK (u8), seed pattern (as in
  id 5).
- In both: NP 1…16; bits b5–b7 of EK are 0. EK: b0 second mixer, b1 SSE, b2 indel, b3 codon model, b4 local composition.

Differences in the model (full definition: `visionc.c`, `hk_calis_gx`):

- **Index.** Each entry holds S positions: a new position is written at the front, the others shift by one and the oldest falls
  out. All S positions of the entry that is read (separately for the forward seed and for its reverse complement) are verified as
  candidates with the 32-base mask. The index takes 4 · S · 2^IB bytes.
- **Indel (b2).** When a pointer misses and at most two of its last four outcomes are hits, the alignments with its position
  shifted by +1, −1, +2, −2 are tried in this order: if the last 8 bases match exactly at that alignment and no other pointer has
  the same position and direction, the pointer is moved there; its history becomes the match mask of the last 32 bases at that
  alignment, and its run becomes the number of uninterrupted hits at the end of the mask.
- **Input order.** Models, correction table, codon model (3 inputs; b3), local composition (5 inputs; b4), constant, pointers.
  The initial weight of the codon and local inputs is 0; the others are as in the fast core.
- **Second mixer (b0).** The same inputs, separate weights (initially those of the first mixer). Weight set: node (3) × last base
  (4) × error class (4) × "is there an active pointer" (2). The error class comes from the exponential average (2^−6, initially
  26214) of |bit · 65536 − p| over every binary decision coded: < 9830 → 0, < 19660 → 1, < 26214 → 2, otherwise 3. The mixed sum is
  the average of the sums of the two mixers (arithmetic shift); each mixer learns from its own probability.
- **SSE (b1).** Two tables; in each context a piecewise linear curve with 33 knots (16 bits), whose input is the mixed sum
  (clamped to ±2047, + 2048; top 5 bits knot, low 7 bits weight w), initially SQT((j − 16) · 128). The context of table 1 is the
  last SSEB bases × node; the context of table 2 is the prediction of the best pointer (or "none") × its tier × min(active
  pointers, 3) × last base × node (at the second node also "did the first bit agree with the best pointer"). Final probability =
  (2p + a1 + a2 + 2) >> 2, clamped to [32, 65503]. Update: at the two neighbouring knots d += ((target − d) · weight) >> 13 (target
  65535 or 0; weights 128 − w and w). If SSE is off, the final probability is p.
- **Codon model (b3).** The tables of the main model's codon model (orders 2, 3, 5; 7 classes; hypothesis scores), with nodes
  following the binary tree of this core. Differences: the class is read from the hypothesis chosen with the scores as they were
  before the previous base; the probability update is 2^−6 and is not clamped; the reverse-complement update to the class of the
  opposite strand is as in the main model.
- **Local composition (b4).** Five fast-adapting tables (order 0 at two rates: 2^−4 and 2^−6; orders 1, 2 and 3: 2^−4, 2^−4, 2^−5),
  16 bits per node, initially 32768. The levels do not turn this on.

The levels (`-0..-5`) only choose these fields; the level number is not written to the file and the decoder does not need to know
it. `-0` is the 2-bit stream; `-1` and `-2` are the fast core (ids 1 and 2; `-2` is the command-line default; ids 3 and 4 are not
written by the levels, they are selected only for experiments with `DNACM_HSP`); `-3` is the strong fast core (id 5; from 0.18): EK =
second mixer + SSE + indel; when n ≥ 2^20 bases the seed pattern is chosen with the rule of the main model (codon pattern if
2·c3 > c2 + c4, otherwise the general pattern; a contiguous seed on shorter sequences); the codon model (b3) is turned on if the codon
pattern was chosen or if n < 2^24. `-4` and `-5` are the main model (correction table and codon model on; since 0.17, format 7 with
verified candidates and a seed pattern when n ≥ 2^20 bases): `-4` RMAX 32, S11 8; `-5` best ratio (RMAX 64, S11 16). `-4` writes the
full settings block with b2 = 0. Since 0.20, on sequences longer than 2^28 bases `-4` also uses RMAX 64 and S11 16 (the default
settings, so b2 = 1); its table sizes stay those of `-4`. From 0.17 to 0.18: the old `-3` (the light setting of the main model: K2 0, MX 2, SSE off, ir 0,
RMAX 16, S11 8, tables of at most 20 bits, verification threshold 20) was removed and replaced by the strong fast core; `-4` and `-5`
are the same (the files are byte-identical); files of the old `-3` still open (their settings are in the header). From 0.15 to 0.16:
the old `-4` (RMAX 16, S11 8, K2 0) was removed, `-5` → `-4`, `-6` → `-5`; the boundary level (`-7`: an encoder that compresses the
first 64 M bases with a few candidate settings and picks the smallest) is off, waiting for its new design. The format did not
change; old files open.
Table sizes (H, K, T) are also the encoder's choice: without `-M` they follow the sequence length (at most 20, 22 or 24 bits), and on
sequences longer than 268 M bases there is an automatic budget: ~0.75 bytes per base for the tables; for `-5` the budget is 4.395
bytes per base (H=26 K=28 T=27 on the whole human genome). The seed index fields (RK, R1B, S11) are the encoder's choice: the levels
use RK 12 and R1B ≤ 22; since 0.17, `-5` without `-M` picks R1B 24 on sequences longer than 2^31 bases (the 12-base seed goes to a
direct index of 2^24 buckets) and raises the budget by the growth of the index: on the whole human genome H=26 K=28 T=27 R1B=24,
actual memory ~10.5 GiB. A `-M` budget does not enlarge the index (RK 13 and R1B 26 did not gain on the whole genome; they can be
set by hand with `DNACM_RK` and `DNACM_R1B`). If 2·RK ≤ R1B, the index is directly addressed.
Default model settings: `cift:ATCG`, ir 1, all flags 1, K2 20, K2S 1, MX 3, NLIM 255, NH 32, RK 12, S11 16,
PA4 6, PB4 2, RMAX 64, RG 58982, RBETA 58982, RLIM 589824, IND_T 65536, LWINIT −435412, LR 67109, LR2 33554, NLR 201327.

**Default settings (b2 = 1).** The model settings above + YER 2, OZ 2047, YR 4,6,4,4,5, HAR 6, HAR2 3, GCR 5, HAE = HAE2 =
9830, 19660, 26214, GCE = 21627, 27525, 34079 (thresholds in Q16); the corrective network (NN) comes from flag b5. With b2 = 0 all
settings and the regime fields are written explicitly. Each bit of OZ turns on one model component (table below); the mixer inputs
of a component that is off are 0. In format 7 with b2 = 1 the verification fields are: DGVT from the sequence length (n < 2^24 → 16,
n < 2^25 → 18, otherwise 20), DGNT 2, DGM0 20, DGGAM 19660, DGLMAX −65536; the seed pattern is written explicitly also when b2 = 1.

**Seed pattern (format 7).** SPW = 0: the key of the short seed index is the last RK bases (as in format 6). SPW > 0 (8…32): from the
last SPW bases, those at the distances whose bit in SPM is 1 (bit d = the base at distance d from the current base) are gathered in
order of increasing distance (distance 0 in the two lowest bits) into a key of 2·RK bits. Conditions: bits 0 and (SPW − 1) of SPM
are 1, bits from SPW upwards are 0, the number of ones = RK. If 2·RK ≤ R1B, bucket = key; otherwise bucket = hash(key, 55) >>
(64 − R1B), and a candidate is accepted if, at the masked positions, the recorded window equals the current window (forward) or its
reverse complement (reverse). Search on the reverse strand: the key of the reverse complement of the last SPW bases (same mask).
Position of the pointer: forward e + 1, reverse e − W (e: the last base of the recorded window; W = SPW or RK).

**Verified candidates (format 7; candidates of both seed indexes).** m = the number of equal bases between the last 32 bases and the
aligned 32 bases of the candidate (complement and reversed order on the reverse strand). If it cannot be computed (start of the
sequence, an overlapping reverse copy), the candidate is added without verification, with the initial values of format 6. If
m < DGVT, the candidate is dropped. Otherwise the hit counters start at nt = ⌊(32 − k)·DGNT / 4⌋, nh = ⌊(m − k)·DGNT / 4⌋ (k = the
number of bases in the seed: RK or K2); the log2 of the initial weight is l0 = LWINIT, or min(LWINIT + (m − DGM0)·DGGAM, DGLMAX) if
m > DGM0. When the set is full (RMAX) and replacement is on, the pointer with the smallest l (the first one on a tie) gives its
place to the candidate if l < l0; otherwise the candidate is dropped.

**The encoder's choices (not part of the format; the decoder applies what is in the header).** Verification is off when n < 2^20
bases (format 6). `-4` and `-5` use the rule of the short form (the removed `-3` of 0.17 had threshold 20). Pattern: if
2·c3 > c2 + c4 (c_d = the number of "base[i] = base[i − d]" over the whole sequence), the codon pattern `11011011011011011` (SPM
0x1B6DB, SPW 17; it skips the third position of the codon), otherwise `1111011001101111` (0xF66F, 16).

**Correction table (OZ b9).** For each repeat set (forward and reverse): the most likely base s, and log2(weight of that base /
weight of the other three bases) in Q16 (if the set is empty s = 4 and the ratio is −40; if only one base has weight, +40);
tier = (ratio >> 16) + 2, clamped to 0…7. The set with the larger ratio (forward on a tie) selects table 1, the other one table 2:
context = (s × 8 + tier) × 16 + last 2 bases; in each context a 16-bit probability per node (initially 32768, update 2^−5). Two
extra inputs to the three mixers: ST16[probability >> 4].

**Codon model (OZ b10).** Follows the triplet structure of protein-coding sequence; all of its settings are fixed:
- **Classes.** 0–2: codon position on the forward strand; 3–5: codon position on the reverse strand; 6: non-coding. Seven
  hypotheses q = 0…6: if q < 6, the class of base i (from i = 0) is ⌊q/3⌋·3 + ((i mod 3) + (q mod 3)) mod 3; if q = 6, class 6.
- **Tables.** Three orders k = 2, 3, 5; row = (class << 2k) + last k bases (the newest base in the lowest bits); a 16-bit
  probability per node, initially 32768. Update: p ← p + ((y ? 65535 : 0) − p) >> 6 (arithmetic shift), then clamped to
  [32, 65503].
- **Before every base:** the hypothesis with the smallest score is chosen (the lowest number on a tie); its class s is the class of
  that base. Three extra inputs to the three mixers: ST16[p >> 4] (the probability of the node being coded, from the three rows of
  class s). The initial weight of these inputs is 0 (0.15 for the other inputs).
- **After the base is coded, before the context advances:** for every hypothesis, cost = Σ L[p′ >> 4] over the nodes on the path of
  the coded base (p′ = p if the bit is 1, otherwise 65536 − p; table: order 3, the class of the hypothesis at that base; L[j] =
  16·65536 − lg2(16j + 8), Q16; lg2 is the integer log2 of the source code); score ← score + (cost − score) >> 6; initial score
  2·65536. Then the three rows of class s are updated with the coded base.
- **After the context has advanced, the update of the opposite strand:** for every k (if i ≥ k) the target class is 6 if s = 6,
  otherwise (1 − ⌊s/3⌋)·3 + (2 − ((s mod 3) − k) mod 3) (mod result 0…2); row = (target << 2k) + the reverse complement of the last
  k bases; symbol = 3 − base[i − k]; the same update rule. In this way what is learned from the genes on one strand also predicts
  the genes on the other strand.

| Field | Meaning |
|---|---|
| YER | set associativity of the hashed context tables: 1 = a single bucket, overwritten on a mismatch; 2 = two neighbouring buckets (index and index ^ 1), if none matches the one with the smaller root counter is evicted (the even-indexed one on a tie) |
| OZ b0 | local composition: 5 probabilities adapting at rate 2^-YR[k] (order 0 at two rates, orders 1, 2, 3), 5 extra inputs to the mixer; if YR[k] = 0 that input is 0 |
| OZ b1 | weight set of mixer 2 × error class of the long window (4) |
| OZ b2 | weight set of mixer 1 × error class of the short window (4) |
| OZ b3 | weight set of mixer 3 × local GC class (4) |
| OZ b4 | weight set of the final-layer mixer × error class of the long window |
| OZ b5 | context of SSE 2 × error class of the long window |
| OZ b6 | context of SSE 1 × error class of the short window × local GC class |
| OZ b7 | context of SSE 2 × local GC class |
| OZ b8 | SSE 3: context is the last 7 bases; final probability (p + 2·a1 + 2·a2 + 2·a3) / 7 (when off, (p + 2·a1 + 2·a2) / 5) |
| OZ b9 | correction table (above) |
| OZ b10 | codon model (above) |

Error average: at every coded bit e ← e + ((|y·65536 − p| − e) >> HAR) (long) and HAR2 (short), initially 26214; class = the first
interval whose threshold (HAE, HAE2) it stays below. GC average: at every base g ← g + ((65535 if C/G, otherwise 0) − g) >> GCR,
initially 26870; its class comes from GCE. The classes are computed at the start of a base and used for all bits of that base. All
shifts are arithmetic. Full definition: `visionc.c`, `run` and `kova_al`.

After the header comes the compressed data of the non-empty streams in order, then the DNA stream up to the end of the file.
The decoder checks the limits of every field in the header; an inconsistent file counts as "corrupt" (exit code 1).

## 2. Lines (mode 0)

The file is split into lines at `\n`; a `\r` right before the `\n` belongs to the line ending (a `\r` anywhere else is content).
If the file does not end with `\n`, the last line has no line ending (flag b0 = 0). A line that starts with `>` is a **text line**;
all others (including empty lines) are **sequence lines**. The bytes of the sequence lines are called **residues**.

## 3. Streams (raw forms; each is compressed separately with the text model of §4)

- **headers:** the content of every text line after the `>` + `\n`, in file order.
- **layout:** `vu T` (number of text lines); then T + 1 blocks (the sequence lines before the first text line, then those after each
  text line). Each block: `vu number of runs`, and for each run `vu line length, vu (repeats − 1)`: a run-length coding of the line
  lengths. Then `vu number of deviations` and the line numbers of the deviations (increasing; the first value from 0, then
  differences). Deviation: a line whose type of line ending (LF/CRLF) differs from flag b1. Line numbers count text lines +
  sequence lines.
- **exceptions:** runs of residue bytes that are not ACGT/acgt: `vu gap` (the number of residues since the end of the previous run),
  `u8 byte`, `vu (length − 1)`. Positions are counted over all residues.
- **mask:** upper/lower-case runs of the DNA bases (ACGT/acgt only), in order, starting with upper case (the first run can be 0). The
  last run is not written (it lasts to the end of the sequence); if the stream is empty, everything is upper case.
- **DNA:** n bases, 2-bit codes A=0 C=1 G=2 T=3, coded with the VisionC DNA model (`visionc.c`, `run`; `hk_calis` if b4 = 1).

Reconstruction: blocks and text lines are written in order; for every sequence line, as many residues as its length in the layout:
if the residue is inside an exception run it is that byte, otherwise the next base (upper or lower case according to the mask). Line
ending: none on the last line if b0 = 0; otherwise `\n` or `\r\n` according to b1 and the list of deviations. The decoder checks that
all streams are fully consumed, that the counts agree and, at the end, that the digest is the same; if not, no output is written
(exit code 2). The output is first written to `<target>.vctmp` and renamed on success.

## 4. Text model

Byte-oriented context mixing, bit by bit (most significant bit first); all arithmetic is integer:
contexts of 0, 1, 2, 3, 4 and 6 bytes (hash tables with 2^bits entries; bits = log2(2 × raw size), between 10 and 22), counter limit
30, mixer weights are selected by the bit prefix within the byte (256), learning rate 0.015; SSE (256 × 33), final probability
(p + 3·SSE) / 4. The arithmetic coder is the same as for the DNA stream (32 bits; at most 1 byte at the end; the decoder reads missing
bytes as 0).

## 5. Checks

- `src/test/portability.sh`: 12 build/architecture variants × 192 files (12 inputs × `-5`, `-0`, `-1`, `-2` and `-3`; 44 setting sets × 3 inputs: levels, `-M` budgets, explicit settings of the fast core and of the strong fast core, settings with model components turned off, verification fields, seed patterns); all files must be byte-identical to the reference and every variant must decompress the reference files correctly.
- `src/test/fuzz.py`: round trips of random FASTA/binary files and corrupted .vc files (sanitizer build).

---

# VisionC dosya biçimi VSC7 (sürüm 1.0)

[English](#visionc-file-format-vsc7-version-10) · **Türkçe**

**Kalıcılık.** VisionC 1.0'dan (30 Aralık 2026) beri bu biçim sabittir: sonraki her sürüm 1.0'ın yazdığı dosyaları açar. Yeni bir
kodlayıcı yeni bir biçim numarası alır; aşağıdaki numaraların ve alanların anlamı değişmez. 0.16–0.21'in dosyaları da açılır.

Bütün sayılar küçük-endian. `vu` = işaretsiz LEB128 (7 bit/bayt, düşük bitler önce, en çok 10 bayt).
`zz` = işaretli tamsayının zigzag'li `vu`'su (0, −1, 1, −2 … → 0, 1, 2, 3 …).

## 1. Başlık

| Alan | Tür | Açıklama |
|---|---|---|
| imza | 4 bayt | `VSC7` |
| biçim | u8 | 3 = 2 bit DNA akışı; 4 = hızlı çekirdek; 6 = ana model, ayrıca kip 1 ve kip 2 (aşağıda); 7 = ana model + doğrulamalı aday ve tohum deseni (0.17). Başka değer geçersiz |
| kip | u8 | 0 = FASTA/DNA ayrıştırma, 1 = ham (genel metin modeli), 2 = sakla (sıkıştırılmamış) |
| boy | vu | özgün dosyanın bayt sayısı (< 2^32 − 16) |
| özet | u64 | özgün dosyanın FNV-1a 64 özeti (başlangıç 0xcbf29ce484222325, çarpan 0x100000001b3) |

**Biçim.** DNA akışının hangi kodlayıcıyla yazıldığını söyler: 3 = seviye 0 (bayrak b3), 4 = seviye 1, 2 ve 3 (bayrak b4), 6 = ana
model (seviye 4 ve 5; 0.17'nin kaldırılan 3'ü de), metin kipi (kip 1), sakla kipi (kip 2) ve baz içermeyen dosya; 7 = ana model + doğrulamalı aday (0.17'den
beri ana modelin seviyelerinde, n ≥ 2^20 bazda; daha kısa dizide biçim 6 yazılır ve dosya 0.16'nınkiyle aynıdır). 0, 1, 2 ve 5 geliştirme
sürümlerinde kullanıldı; açıcı bunları reddeder ve ileride yeniden kullanılmazlar. 0.18'in açıcısı 0.16 ve 0.17'nin bütün dosyalarını
açar; 0.16 biçim 7'yi ve biçim 4'ün kimlik 3 ve 4'ünü, 0.17 biçim 4'ün kimlik 5 ve 6'sını (0.18'den, seviye 3) tanımaz. 0.19'dan 1.0'a
kadar aynı biçim kullanılır, fark 0.18'den hız ve bellektedir; değişen tek dosyalar 2^28 bazdan uzun dizide `-4`'ünkilerdir (0.20'den beri
orada başka ayar seçilir; ayar başlıktadır, 0.17 ve sonrası bu dosyaları açar).

**kip 2:** ardından özgün dosyanın `boy` baytı.
**kip 1:** ardından bütün dosya, metin modeliyle (§4) tek akış olarak, dosya sonuna kadar.
**kip 0:**

| Alan | Tür | Açıklama |
|---|---|---|
| bayrak | u8 | b0 = son satırın satır sonu var; b1 = temel satır sonu CRLF; b2 = model ayarları `-5`'in ayarı (kısa yazım; 0.15'te `-6`, 0.16'ya kadar komut satırının varsayılanıydı); b3 = 2 bit DNA akışı (yalnız biçim 3, b2 = 0); b4 = hızlı çekirdek (yalnız biçim 4, b2 = b3 = 0); b5 = düzeltici ağ açık (yalnız biçim 6 ya da 7 ve b2 = 1) |
| n | vu | DNA akışındaki baz sayısı (ACGT/acgt) |
| hızlı çekirdek | | yalnız n > 0 ve b4 = 1 ise: kimlik (u8, 0…6); kimlik 0, 4 ve 6 ise açık ayar alanları; kimlik 3 ve 4 ise ardından tohum deseni; kimlik 5 ve 6 ise güçlü çekirdeğin alanları (aşağıda). Bu durumda sonraki beş satır yoktur |
| tablolar | 4 × u8 | yalnız n > 0, b3 = 0 ve b4 = 0 ise: HBH, K2B, MTB, R1B (tablo bit sayıları) |
| tohum deseni | u8 [+ u32] | yalnız biçim 7 ve n > 0 ise, R1B'den hemen sonra (b2 = 1 iken de): SPW (açıklık); SPW > 0 ise ardından SPM (u32). Aşağıda |
| model ayarları | | yalnız n > 0, b2 = 0, b3 = 0 ve b4 = 0 ise: ağaç türü (`c`/`z`), ağaç sırası (4 × 2 bit), ir, model bayrakları (b0 tekrar kümeleri, b1 SSE, b2 indel, b3 ağ, b4 değiştirme), K2, K2S, MX, NLIM, NH, RK, S11, PA4, PB4 (u8), RMAX (vu), RG, RBETA, RLIM, IND_T, LWINIT, LR, LR2, NLR (8 × zz) |
| rejim alanları | | yalnız n > 0, b2 = 0, b3 = 0 ve b4 = 0 ise, model ayarlarının ardından: YER (u8), OZ (vu, ≤ 2047), YR (5 × u8), HAR, HAR2, GCR (u8), HAE[3], HAE2[3], GCE[3] (9 × vu) |
| doğrulama alanları | | yalnız biçim 7, n > 0 ve b2 = 0 ise, rejim alanlarının ardından: DGVT (u8, eşik 1…32), DGNT (u8, 0…8), DGM0 (u8, 0…32), DGGAM (zz, Q16, 0…4·65536), DGLMAX (zz, Q16, LMIN…0) |
| 4 akış dizini | | sırayla başlıklar, düzen, istisnalar, maske: her biri ham boy (vu); ham boy > 0 ise sıkışık boy (vu) |

**2 bit DNA akışı (b3 = 1, seviye 0).** Model alanları yoktur. Dört akış ham saklanır: sıkışık boy = ham boy ve akışın
baytları olduğu gibi. Akışlardan sonra dosyanın kalanı tam olarak ⌈n/4⌉ bayttır: her bayt 4 baz taşır, ilk baz en üst iki
bitte (A = 0, C = 1, G = 2, T = 3); son bayttaki kullanılmayan bitler 0'dır (açıcı başka değeri bozuk sayar). DNA olmayan
dosyalar seviye 0'da kip 2 ile (olduğu gibi) saklanır.

**Hızlı çekirdek (b4 = 1, seviye 1, 2 ve 3).** Ana modelden ayrı, yalın bir DNA modeli; dört akış ana modeldeki gibi metin
modeliyle (§4) sıkıştırılır, DNA akışı dosya sonuna kadar sürer. `kimlik` 1 ya da 2 ise ayarlar o seviyenin varsayılanıdır
ve tablo boyları n'den türetilir: lg = 2^lg ≥ n olan en küçük tamsayı (0…40); üst derece = ⌊(lg + 1) / 2⌋ + 1, 6…11 arasına
kırpılır (u); dizin biti IB = lg + 1, 16…24 arasına kırpılır; karma tablo biti HB = IB. Ortak ayarlar: RK 12, DW 16, DT 9,
ters-tümleyen açık, ağaç 2, LIM 15, CL 24, SMR 6. Kimlik 1: üç bağlam modeli, dereceler 1, ⌊(1 + u) / 2⌋, u; işaretçi yok,
düzeltme tablosu yok, VT 22, MSH 15. Kimlik 2: dört bağlam modeli, dereceler 1, 1 + ⌊3(u − 1) / 10⌋, 1 + ⌊7(u − 1) / 10⌋, u;
6 işaretçi, düzeltme tablosu açık, VT 24, MSH 16. (Büyük dizide u = 11: kimlik 1 → 1, 6, 11; kimlik 2 → 1, 4, 8, 11.)
Bu kural biçim 4'ün parçasıdır. `kimlik` 3, kimlik 2'nin ayarlarıdır + tohum deseni; `kimlik` 4, kimlik 0'ın açık alanlarıdır +
tohum deseni (ikisi de 0.17'den; desen aşağıda). `kimlik` 0 ise ayarlar açık yazılır:

| Alan | Tür | Sınır |
|---|---|---|
| model sayısı | u8 | 1…4 |
| dereceler | model başına u8 | 1…32 (derece ≤ 12: doğrudan tablo, 4^derece yuva; büyükse karma tablo, 2^HB yuva) |
| HB, NP, RK, IB | 4 × u8 | karma tablo biti ve dizin biti 12…tavan (tavan = lg + 3, 16…30 arasına kırpılır); işaretçi sayısı 0…8; tohum boyu 8…32; 2·RK ≥ IB (eşitse dizin doğrudan, değilse karma) |
| VT, DW, DT | 3 × u8 | doğrulama eşiği 1…32; düşürme penceresi 1…32; düşürme eşiği 0…DW |
| bayraklar | u8 | b0 ters-tümleyen, b1 düzeltme tablosu, b2–b3 ağaç (0, 1, 2) |
| LIM, CL, MSH, SMR | u8, u16 (büyük-endian), u8, u8 | sayaç sınırı 1…15; olasılık kırpması 0…2047; karıştırıcı kayması 8…24; isabet tablosu kayması 1…12 |

Model (tam tanım: `visionc.c`, `hk_calis`; bütün hesaplar tamsayı, kaydırmalar aritmetik):

- **Baz → iki bit.** Ağaç 0: ilk bit {A,T} = 0 / {C,G} = 1, ikinci bit kod >> 1; ağaç 1: kodun üst ve alt biti; ağaç 2: ilk
  bit kod & 1 ({A,G} = 0 / {C,T} = 1), ikinci bit kod >> 1. Her baz iki ikili kararla kodlanır: düğüm 0 (ilk bit), düğüm
  1 + ilk bit (ikinci bit).
- **Yuva (8 bayt).** Üç düğüm için 16'şar bit: olasılık (12 bit) << 4 | sayaç (4 bit), başlangıç 2048 ve 0; + 16 bit denetim.
  Güncelleme: bit 1 ise p += ((4095 − p) · RT[sayaç]) >> 16, 0 ise p −= (p · RT[sayaç] + 65535) >> 16; RT[n] = ⌊655360 /
  (10n + 16)⌋; p, [CL, 4095 − CL] aralığına kırpılır; sayaç LIM'e kadar artar.
- **Bağlam modeli.** Doğrudan tabloda dizin = son k baz (en yeni baz en düşük iki bitte). Karma tabloda h = karma(en yeni
  bazdan önceki k − 1 baz, k) (ana modelin karma işlevi); grup = h'nin en üst HB − 2 biti; yuva = 4 · grup + en yeni baz;
  denetim = ((h >> 8) & 0xFFFF) | 1; denetimi tutmayan yuva sıfırlanıp sahiplenilir.
- **İşaretçiler (NP > 0).** Her bazdan sonra, i ≥ 48 ise: son RK bazın tohumu ve ters-tümleyeninin tohumu için dizinin
  o gözü bir sonraki adımda okunur (ileri tohumun gözüne aynı anda i yazılır), okunan aday ondan sonraki adımda son 32
  bazın eşleşme maskesiyle doğrulanır; en az VT eşleşme varsa işaretçi kurulur (maske isabet geçmişinin ilk değeridir).
  Kuruluşta aynı konum ve yönde işaretçi varsa atlanır; yer yoksa puanı (geçmişteki isabet sayısı) daha düşük olan en
  zayıf işaretçinin yerine geçer. İşaretçi her bazda bir konum ilerler (ters-tümleyende geriler), geçmişine isabet biti
  eklenir; son DW adımdaki isabeti DT'nin altına düşen ya da dizinin başına varan işaretçi bırakılır. İşaretçiler puana
  göre sıralı tutulur (her adımda tek kabarcık geçişi).
- **İsabet tabloları.** İşaretçinin durumu = düzey (0…7) × son 8 sonuç. Düzey: kesintisiz isabet ≥ 24 ise 3 (24–31),
  4 (32–63), 5 (64–127), 6 (128–255), 7 (≥ 256); değilse geçmişin 8.–23. bitlerindeki isabet sayısına göre 0 (≤ 8),
  1 (9–12), 2 (13–15), 3 (16). İki tablo (ilk bit doğru; ilk bit doğruyken ikinci bit doğru), 16 bit olasılık, başlangıç
  ⌊65535 · (2c + 10) / 27⌋ ve ⌊65535 · (6c + 3) / (4c + 20)⌋ (c = son 8 sonuçtaki isabet sayısı), güncelleme 2^−SMR.
- **Düzeltme tablosu.** Bağlam = (en iyi işaretçinin tahmin ettiği baz ya da "yok") × düzeyi × son 2 baz; düğüm başına
  16 bit olasılık, başlangıç 32768, güncelleme 2^−5.
- **Karıştırıcı.** Girdiler (Q8): her modelin ST16[olasılık], düzeltme tablosunun ST16'sı, her işaretçi için ± ST16[isabet
  olasılığı] (ikinci düğümde yalnız ilk biti tutan işaretçiler), sabit 256. Olasılık = SQT(Σ ağırlık · girdi >> 16),
  [32, 65503] aralığına kırpılır. Ağırlıklar Q16, başlangıç: model 26000, düzeltme tablosu 16000, en iyi işaretçi 30000,
  ötekiler 15000, sabit 0; güncelleme ağırlık += (girdi · hata + 2^(MSH−1)) >> MSH, ±2^24'e doyar. Ağırlık kümesi: etkin
  işaretçi varsa min(sayı, 3) × en iyi işaretçinin düzeyi, ikinci düğümde ayrıca "ilk bit en iyi işaretçiyle tuttu mu";
  yoksa en yüksek dereceli modelin o düğümdeki sayacı (işaretçili ayarda >> 1).
- **Kodlayıcı** ana modelle aynıdır (32 bit; bitişte en çok 1 bayt; açıcı eksik baytları 0 okur).
- **Tohum deseni (kimlik 3 ve 4).** Açık alanlardan (kimlik 4) ya da kimlik 2'nin ayarlarından (kimlik 3) sonra: açıklık (u8,
  8…32) ve maske (u32, küçük uçlu). Koşullar: maskenin 0. ve (açıklık − 1). biti 1, açıklık ve üstü bitler 0, 1 sayısı = RK (≤ 31),
  NP > 0. Dizinin anahtarı son açıklık kadar bazdan, maskede biti 1 olan uzaklıklardaki bazlarla toplanır (uzaklık 0 en düşük iki
  bitte); 2·RK ≤ IB ise doğrudan, değilse karma(anahtar, RK) >> (64 − IB). Ters-tümleyen adayın hizası b0 = pr − açıklık − 2
  (bitişik tohumda pr − RK − 2). Gerisi (32 bazlık sınama, VT) aynıdır.

**Güçlü hızlı çekirdek (kimlik 5 ve 6; 0.18'den, seviye 3).** Hızlı çekirdeğin aynı bağlam modelleri, işaretçileri, isabet
tabloları, düzeltme tablosu ve kodlayıcısı; üstüne çok yuvalı dizin ve EK baytındaki bileşenler. Alanlar:

- `kimlik` 5: ayarlar kimlik 2'ninkidir, şu farklarla: 8 işaretçi, kova başına 4 yuva (S = 4), SSE bağlamı 6 baz (SSEB = 6),
  IB = lg − 1 (16…24 arasına kırpılır), HB = IB. Ardından EK (u8) ve tohum deseni: açıklık (u8; 0 = bitişik tohum, maske
  yazılmaz), açıklık > 0 ise maske (u32, küçük uçlu; koşulları kimlik 3 ve 4'teki gibi).
- `kimlik` 6: kimlik 0'ın açık alanları (aynı sıra ve sınırlar), ardından S (u8, 1…16), SSEB (u8, 2…8), EK (u8), tohum deseni
  (kimlik 5'teki gibi).
- İkisinde de: NP 1…16; EK'nin b5–b7 bitleri 0. EK: b0 ikinci karıştırıcı, b1 SSE, b2 indel, b3 kodon modeli, b4 yerel bileşim.

Model farkları (tam tanım: `visionc.c`, `hk_calis_gx`):

- **Dizin.** Her göz S konum tutar: yeni konum başa yazılır, ötekiler bir kayar, en eskisi düşer. Okunan gözün S konumunun
  hepsi (ileri tohum ve ters-tümleyeni için ayrı ayrı) aday olarak 32 bazlık maskeyle doğrulanır. Dizin 4 · S · 2^IB bayttır.
- **İndel (b2).** Iskalayan işaretçinin son dört sonucunda en çok iki isabet varsa, konumu sırayla +1, −1, +2, −2 kaydırılmış
  hiza denenir: o hizada son 8 baz tam tutuyorsa ve aynı konum ve yönde başka işaretçi yoksa işaretçi oraya taşınır; geçmişi
  o hizadaki son 32 bazın eşleşme maskesi, koşusu maskenin sondaki kesintisiz isabet sayısı olur.
- **Girdi sırası.** Modeller, düzeltme tablosu, kodon modeli (3 girdi; b3), yerel bileşim (5 girdi; b4), sabit, işaretçiler.
  Kodon ve yerel girdilerin ilk ağırlığı 0'dır; ötekiler hızlı çekirdekteki gibi.
- **İkinci karıştırıcı (b0).** Aynı girdiler, ayrı ağırlıklar (başlangıç birinci karıştırıcınınki). Ağırlık kümesi: düğüm
  (3) × son baz (4) × hata sınıfı (4) × "etkin işaretçi var mı" (2). Hata sınıfı, kodlanan her ikili karardaki
  |bit · 65536 − p| değerinin üstel ortalamasından (2^−6, başlangıç 26214): < 9830 → 0, < 19660 → 1, < 26214 → 2, değilse 3.
  Karışık toplam iki karıştırıcının toplamlarının ortalamasıdır (aritmetik kaydırma); her karıştırıcı kendi olasılığıyla öğrenir.
- **SSE (b1).** İki tablo; her bağlamda 33 düğümlü (16 bit) parçalı doğrusal eğri, girdi karışık toplam (±2047'ye kırpılır, + 2048;
  üst 5 bit düğüm, alt 7 bit ağırlık w), başlangıç SQT((j − 16) · 128). Tablo 1'in bağlamı son SSEB baz × düğüm; tablo 2'nin
  bağlamı en iyi işaretçinin tahmini (ya da "yok") × düzeyi × min(etkin işaretçi, 3) × son baz × düğüm (ikinci düğümde ayrıca
  "ilk bit en iyi işaretçiyle tuttu mu"). Son olasılık = (2p + a1 + a2 + 2) >> 2, [32, 65503] aralığına kırpılır. Güncelleme: iki
  komşu düğümde d += ((hedef − d) · ağırlık) >> 13 (hedef 65535 ya da 0; ağırlıklar 128 − w ve w). SSE kapalıysa son olasılık p'dir.
- **Kodon modeli (b3).** Ana modelin kodon modelinin tabloları (dereceler 2, 3, 5; 7 sınıf; hipotez puanları), düğümleri bu
  çekirdeğin ikili ağacına göre. Farklar: sınıf, bir önceki bazdan önceki puanlarla seçilen hipotezden okunur; olasılık
  güncellemesi 2^−6'dır ve kırpılmaz; karşı zincirin sınıfına ters-tümleyen güncelleme ana modeldeki gibidir.
- **Yerel bileşim (b4).** Hızlı uyarlanan beş tablo (0. derece iki hızda: 2^−4 ve 2^−6; 1., 2. ve 3. derece: 2^−4, 2^−4, 2^−5),
  düğüm başına 16 bit, başlangıç 32768. Seviyeler bunu açmaz.

Seviyeler (`-0..-5`) yalnız bu alanları seçer; seviye numarası dosyaya yazılmaz, açıcının bilmesi gerekmez. `-0` 2 bit
akışıdır; `-1` ve `-2` hızlı çekirdektir (kimlik 1 ve 2; `-2` komut satırının varsayılanı; kimlik 3 ve 4'ü seviyeler yazmaz,
yalnız deney için `DNACM_HSP` ile seçilir); `-3` güçlü hızlı çekirdektir (kimlik 5; 0.18'den): EK = ikinci karıştırıcı + SSE +
indel; n ≥ 2^20 bazda tohum deseni ana modelin kuralıyla seçilir (2·c3 > c2 + c4 ise kodon deseni, değilse genel desen; daha kısa
dizide bitişik tohum); kodon modeli (b3) kodon deseni seçildiyse ya da n < 2^24 ise açılır. `-4` ve `-5` ana modeldir (düzeltme tablosu ve kodon
modeli açık; 0.17'den beri n ≥ 2^20 bazda doğrulamalı aday ve tohum deseniyle biçim 7): `-4` RMAX 32, S11 8; `-5` en iyi oran
(RMAX 64, S11 16). `-4` b2 = 0 ile tam ayar bloğunu yazar. 0.20'den beri 2^28 bazdan uzun dizide `-4` de RMAX 64 ve S11 16 kullanır
(varsayılan ayar, yani b2 = 1); tablo boyları `-4`'ünki olarak kalır. 0.17'den 0.18'e: eski `-3` (ana modelin hafif ayarı: K2 0, MX 2, SSE
kapalı, ir 0, RMAX 16, S11 8, tablolar en çok 20 bit, doğrulama eşiği 20) kaldırıldı, yerine güçlü hızlı çekirdek geldi; `-4` ve
`-5` aynı (dosyalar bayt bayt aynı); eski `-3`'ün dosyaları açılır (ayarları başlıkta). 0.15'ten 0.16'ya: eski `-4` (RMAX 16, S11 8, K2 0) kaldırıldı, `-5` → `-4`, `-6` → `-5`; sınır seviyesi (`-7`: ilk 64 M bazı birkaç ayar
adayıyla sıkıştırıp en küçüğünü seçen kodlayıcı) kapalı, yeni tasarımını bekliyor. Biçim değişmedi; eski dosyalar açılır.
Tablo boyları (H, K, T) da kodlayıcının seçimidir: `-M` verilmezse dizi boyuna göre (en çok 20, 22 ya da 24 bit), 268 M
bazdan büyük dizide bütçe kendiliğinden: tablolar için baz başına ~0,75 bayt; `-5`'te bütçe baz başına 4,395 bayt
(bütün insan genomunda H=26 K=28 T=27). Tohum dizininin alanları (RK, R1B, S11) kodlayıcının seçimidir: seviyeler RK 12,
R1B ≤ 22 kullanır; 0.17'den beri `-5`, `-M` verilmezse 2^31 bazdan büyük dizide R1B 24 seçer (12 bazlık tohum doğrudan dizinde,
2^24 kova) ve bütçeyi dizinin büyümesi kadar artırır: bütün insan genomunda H=26 K=28 T=27 R1B=24, gerçek bellek ~10,5 GiB.
`-M` bütçesi dizini büyütmez (RK 13 ve R1B 26 bütün genomda kazandırmadı; elle `DNACM_RK`, `DNACM_R1B` ile seçilebilir).
2·RK ≤ R1B ise dizin doğrudan adreslidir.
Varsayılan model ayarları: `cift:ATCG`, ir 1, bütün bayraklar 1, K2 20, K2S 1, MX 3, NLIM 255, NH 32, RK 12, S11 16,
PA4 6, PB4 2, RMAX 64, RG 58982, RBETA 58982, RLIM 589824, IND_T 65536, LWINIT −435412, LR 67109, LR2 33554, NLR 201327.

**Varsayılan ayar (b2 = 1).** Yukarıdaki model ayarları + YER 2, OZ 2047, YR 4,6,4,4,5, HAR 6, HAR2 3, GCR 5, HAE = HAE2 =
9830, 19660, 26214, GCE = 21627, 27525, 34079 (eşikler Q16); düzeltici ağ (NN) bayrak b5'ten. b2 = 0 iken bütün ayarlar ve
rejim alanları açık yazılır. OZ'nin her biti bir model bileşenini açar (aşağıdaki tablo); kapalı bileşenin karıştırıcı
girdileri 0'dır. Biçim 7'de b2 = 1 iken doğrulama alanları: DGVT dizi boyundan (n < 2^24 → 16, n < 2^25 → 18, değilse 20),
DGNT 2, DGM0 20, DGGAM 19660, DGLMAX −65536; tohum deseni b2 = 1 iken de açık yazılır.

**Tohum deseni (biçim 7).** SPW = 0: kısa tohum dizininin anahtarı son RK bazdır (biçim 6'daki gibi). SPW > 0 (8…32): son SPW
bazdan, SPM'de biti 1 olan uzaklıklardaki bazlar (d. bit = şimdiki baza uzaklığı d olan baz), artan uzaklık sırasıyla (uzaklık 0
en düşük iki bitte) 2·RK bitlik anahtarda toplanır. Koşullar: SPM'nin 0. ve (SPW − 1). biti 1, SPW ve üstü bitler 0, 1 sayısı =
RK. 2·RK ≤ R1B ise kova = anahtar; değilse kova = karma(anahtar, 55) >> (64 − R1B) ve aday, kayıtlı pencerenin maskeli
konumlarında şimdiki pencereyle (ileri) ya da onun ters-tümleyeniyle (ters) eşitse kabul edilir. Ters zincir araması: son SPW
bazın ters-tümleyeninin anahtarı (aynı maske). İşaretçinin konumu: ileri e + 1, ters e − W (e: kayıtlı pencerenin son bazı;
W = SPW ya da RK).

**Doğrulamalı aday (biçim 7; iki tohum dizininin adayları).** m = son 32 bazla adayın hizalı 32 bazı arasındaki eşit baz sayısı
(ters zincirde tümleyen ve ters sıra). Hesaplanamıyorsa (dizinin başı, örtüşen ters kopya) aday doğrulanmadan, biçim 6'daki ilk
değerlerle eklenir. m < DGVT ise aday atılır. Yoksa isabet sayaçları nt = ⌊(32 − k)·DGNT / 4⌋, nh = ⌊(m − k)·DGNT / 4⌋ (k =
tohumun baz sayısı: RK ya da K2) ile başlar; ilk ağırlığın log2'si l0 = LWINIT, m > DGM0 ise min(LWINIT + (m − DGM0)·DGGAM,
DGLMAX). Küme doluyken (RMAX) değiştirme açıksa en küçük l'li işaretçi (eşitlikte ilki) l < l0 ise adayın yerine bırakılır,
değilse aday atılır.

**Kodlayıcının seçimi (biçimin parçası değil; açıcı başlıktakini uygular).** Doğrulama n < 2^20 bazda kapalıdır (biçim 6). `-4` ve
`-5`'te kısa yazımdaki kural (0.17'nin kaldırılan `-3`'ünde eşik 20). Desen: 2·c3 > c2 + c4 ise (c_d = "baz[i] = baz[i − d]" sayısı, bütün dizi) kodon
deseni `11011011011011011` (SPM 0x1B6DB, SPW 17; kodonun üçüncü konumunu atlar), değilse `1111011001101111` (0xF66F, 16).

**Düzeltme tablosu (OZ b9).** Tekrar kümelerinden (ileri ve ters) her biri için en olası baz s ve log2(o bazın ağırlığı /
öteki üç bazın ağırlığı) Q16 (küme boşsa s = 4, oran −40; tek baz doluysa +40); düzey = (oran >> 16) + 2, 0…7'ye kırpılır.
Oranı büyük olan küme (eşitlikte ileri) 1. tabloyu, öteki 2. tabloyu seçer: bağlam = (s × 8 + düzey) × 16 + son 2 baz; her
bağlamda düğüm başına 16 bit olasılık (başlangıç 32768, güncelleme 2^−5). Üç karıştırıcıya iki ek girdi: ST16[olasılık >> 4].

**Kodon modeli (OZ b10).** Protein kodlayan dizinin üçlü yapısını izler; bütün ayarları sabittir:
- **Sınıflar.** 0–2: ileri zincirde kodon konumu; 3–5: ters zincirde kodon konumu; 6: kodlamayan. Yedi hipotez q = 0…6:
  q < 6 ise i. bazın (i = 0'dan) sınıfı ⌊q/3⌋·3 + ((i mod 3) + (q mod 3)) mod 3; q = 6 ise sınıf 6.
- **Tablolar.** Üç derece k = 2, 3, 5; satır = (sınıf << 2k) + son k baz (en yeni baz en düşük bitlerde);
  düğüm başına 16 bit olasılık, başlangıç 32768. Güncelleme: p ← p + ((y ? 65535 : 0) − p) >> 6 (aritmetik kaydırma),
  sonra [32, 65503] aralığına kırpılır.
- **Her bazdan önce:** puanı en küçük hipotez seçilir (eşitlikte küçük numaralı); sınıfı s o bazın sınıfıdır. Üç karıştırıcıya
  üç ek girdi: ST16[p >> 4] (s sınıfının üç satırından, kodlanan düğümün olasılığı). Bu girdilerin ilk ağırlığı 0'dır
  (öteki girdilerinki 0,15).
- **Baz kodlandıktan sonra, bağlam ilerlemeden:** her hipotez için maliyet = kodlanan bazın yolundaki düğümlerde
  Σ L[p′ >> 4] (p′ = bit 1 ise p, değilse 65536 − p; tablo: 3. derece, hipotezin o bazdaki sınıfı; L[j] = 16·65536 −
  lg2(16j + 8), Q16; lg2 kaynak koddaki tamsayı log2'dir); puan ← puan + (maliyet − puan) >> 6; başlangıç puanı 2·65536.
  Ardından s sınıfının üç satırı kodlanan bazla güncellenir.
- **Bağlam ilerledikten sonra, karşı zincir güncellemesi:** her k için (i ≥ k ise) hedef sınıf: s = 6 ise 6; değilse
  (1 − ⌊s/3⌋)·3 + (2 − ((s mod 3) − k) mod 3) (mod sonucu 0…2); satır = (hedef << 2k) + son k bazın ters-tamamlayıcısı;
  simge = 3 − (i − k). baz; aynı güncelleme kuralı. Böylece bir zincirdeki genlerden öğrenilen, öteki zincirdeki genleri de tahmin eder.

| Alan | Anlamı |
|---|---|
| YER | karma bağlam tablolarında küme yolu: 1 = tek kova, uyuşmazlıkta üzerine yazılır; 2 = komşu iki kova (dizin ve dizin ^ 1), eşleşen yoksa kök sayacı küçük olan atılır (eşitlikte çift dizinli) |
| OZ b0 | yerel bileşim: 2^-YR[k] hızıyla uyarlanan 5 olasılık (0. derece iki hız, 1., 2., 3. derece), karıştırıcıya 5 ek girdi; YR[k] = 0 ise o girdi 0 |
| OZ b1 | 2. karıştırıcının ağırlık kümesi × uzun pencereli hata sınıfı (4) |
| OZ b2 | 1. karıştırıcının ağırlık kümesi × kısa pencereli hata sınıfı (4) |
| OZ b3 | 3. karıştırıcının ağırlık kümesi × yerel GC sınıfı (4) |
| OZ b4 | son katman karıştırıcısının ağırlık kümesi × uzun pencereli hata sınıfı |
| OZ b5 | 2. SSE bağlamı × uzun pencereli hata sınıfı |
| OZ b6 | 1. SSE bağlamı × kısa pencereli hata sınıfı × yerel GC sınıfı |
| OZ b7 | 2. SSE bağlamı × yerel GC sınıfı |
| OZ b8 | 3. SSE: bağlam son 7 baz; son olasılık (p + 2·a1 + 2·a2 + 2·a3) / 7 (kapalıyken (p + 2·a1 + 2·a2) / 5) |
| OZ b9 | düzeltme tablosu (yukarıda) |
| OZ b10 | kodon modeli (yukarıda) |

Hata ortalaması: kodlanan her bitte e ← e + ((|y·65536 − p| − e) >> HAR) (uzun) ve HAR2 (kısa), başlangıç 26214; sınıf =
eşiklerden (HAE, HAE2) küçük kaldığı ilk aralık. GC ortalaması: her bazda g ← g + ((C/G ise 65535, değilse 0) − g) >> GCR,
başlangıç 26870; sınıf GCE'ye göre. Sınıflar bazın başında hesaplanır ve o bazın bütün bitlerinde kullanılır. Bütün
kaydırmalar aritmetiktir. Tam tanım: `visionc.c`, `run` ve `kova_al`.

Başlıktan sonra boş olmayan akışların sıkışık verisi sırayla, ardından DNA akışı dosya sonuna kadar.
Açıcı başlıktaki her alanı sınır denetiminden geçirir; tutarsız dosya "bozuk" (çıkış 1) sayılır.

## 2. Satırlar (kip 0)

Dosya `\n` ile satırlara bölünür; `\n`'den hemen önceki `\r` satır sonuna aittir (başka yerdeki `\r` içeriktir).
Dosya `\n` ile bitmiyorsa son satırın satır sonu yoktur (bayrak b0 = 0). `>` ile başlayan satır **metin satırıdır**;
diğerleri (boş satırlar dahil) **dizi satırıdır**. Dizi satırlarının baytlarına **kalıntı** denir.

## 3. Akışlar (ham biçimleri; her biri §4 metin modeliyle ayrı sıkıştırılır)

- **başlıklar:** her metin satırının `>`'dan sonraki içeriği + `\n`, dosyadaki sırayla.
- **düzen:** `vu T` (metin satırı sayısı); ardından T + 1 blok (ilk metin satırından önceki dizi satırları, sonra her metin
  satırından sonrakiler). Her blok: `vu koşu sayısı`, her koşu `vu satır uzunluğu, vu (tekrar − 1)`: satır uzunluklarının
  koşu uzunluğu kodlaması. Ardından `vu sapma sayısı` ve sapmaların satır sıra numaraları (artan, ilk değer 0'dan, sonra
  farklar). Sapma: satır sonu türü (LF/CRLF) bayrak b1'den farklı olan satır. Satır sırası metin + dizi satırlarını sayar.
- **istisnalar:** ACGT/acgt olmayan kalıntı baytlarının koşuları: `vu boşluk` (önceki koşunun sonundan bu yana kalıntı
  sayısı), `u8 bayt`, `vu (uzunluk − 1)`. Konumlar bütün kalıntılar üzerinde sayılır.
- **maske:** DNA bazlarının (yalnız ACGT/acgt) büyük/küçük harf koşuları, büyük harfle başlayarak sırayla
  (ilk koşu 0 olabilir). Son koşu yazılmaz (dizinin sonuna kadar sürer); akış boşsa her şey büyük harf.
- **DNA:** n baz, 2 bitlik kodlar A=0 C=1 G=2 T=3, VisionC DNA modeliyle (`visionc.c`, `run`; b4 = 1 ise `hk_calis`) kodlanır.

Geri kurma: bloklar ve metin satırları sırayla yazılır; her dizi satırı için düzen uzunluğu kadar kalıntı: kalıntı bir
istisna koşusundaysa o bayt, değilse sıradaki baz (maskeye göre büyük ya da küçük). Satır sonu: son satırda b0 = 0 ise
yok; değilse b1 ve sapma listesine göre `\n` ya da `\r\n`. Açıcı bütün akışların tam tüketildiğini, sayıların tuttuğunu
ve sonunda özetin aynı olduğunu denetler; tutmazsa çıktı yazılmaz (çıkış 2). Çıktı önce `<hedef>.vctmp`'ye yazılır,
başarıda adı değiştirilir.

## 4. Metin modeli

Bayt düzeyinde, bit bit (en anlamlı bit önce) bağlam karıştırma; bütün hesaplar tamsayı:
0, 1, 2, 3, 4, 6 baytlık bağlamlar (karma tablolar, 2^bit giriş; bit = log2(2 × ham boy), 10..22 arası), sayaç sınırı 30,
karıştırıcı ağırlıkları bayttaki bit önekiyle (256) seçilir, öğrenme hızı 0,015; SSE (256 × 33), son olasılık
(p + 3·SSE) / 4. Aritmetik kodlayıcı DNA akışıyla aynı (32 bit; bitişte en çok 1 bayt; açıcı eksik baytları 0 okur).

## 5. Denetim

- `src/test/portability.sh`: 12 derleme/mimari varyantı × 192 dosya (12 girdi × `-5`, `-0`, `-1`, `-2` ve `-3`; 44 ayar kümesi × 3 girdi: seviyeler, `-M` bütçesi, hızlı çekirdeğin ve güçlü hızlı çekirdeğin açık ayarları, model bileşenleri kapalı ayarlar, doğrulama alanları, tohum desenleri); bütün dosyalar referansla bayt bayt aynı olmalı ve her varyant referans dosyaları doğru açmalı.
- `src/test/fuzz.py`: rastgele FASTA/ikili dosyaların gidiş-dönüşü ve bozulmuş .vc dosyaları (temizleyicili derleme).
