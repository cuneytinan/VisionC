# VisionC

**English** · [Türkçe](#visionc-türkçe)

[Measurements](#measurements-on-our-machine) · [Comparison](#comparison-with-other-tools) · [Build and usage](#build-and-usage) · [How it works](#how-it-works) · [Verification](#verification) · [Whole-genome record](#whole-genome-record-visionc-with-a-neural-network)

A lossless DNA compressor. One C file, no dependencies, no floating point.

- Compresses FASTA files (multi-record, soft-masked lowercase, N/IUPAC letters, CRLF line endings) and plain sequences so
  that they come back **byte for byte**. Files that are not DNA (protein, text, binary) go through a general text model.
- The core is integer-only: in 13 compiler/processor variants (gcc and clang, -O0…-O3, -ffast-math; x86-64, ARM64,
  big-endian s390x, 32-bit x86 and ARM) the same input gives a **byte-identical file**. A file compressed on one machine
  opens on another.
- Six levels, from `-0` (2 bits per base without pattern search, at disk speed) to `-5` (best ratio). The default `-2`
  brings the whole human genome to 1.458 bits/base in about 7 minutes with 1.5 GiB of memory, `-3` to 1.413 bits/base in about
  14 minutes; `-5` reaches 1.367 bits/base with 11.3 GiB: 1.22% smaller than JARVIS3's file on the same machine, in 337 minutes
  instead of 413 (measured with 0.18; faster since then, see the note below).
- Recognizes protein-coding sequence (codon model): it tracks the reading frame and the strand. Bacterial genomes shrink by
  2.4–3.3%; no effect on human DNA.
- Version: **0.21**.

## Measurements on our machine

All measurements on one machine: an HP Victus laptop, AMD Ryzen 7 8845HS (8 cores, 16 threads), 32 GB RAM;
WSL2 on Windows (Ubuntu, 23 GB of memory given to WSL), gcc 15.2.0 (`-O3 -march=native`). VisionC runs on a single thread.
Every row: compress, decompress, compare byte for byte with the original; all identical. Kit in `kit_levels/`, raw rows in
`results/level_table_v018.csv`.

**The tables and comparisons below were measured with 0.18 and have not been re-measured yet.** Since then:

- **0.19:** `-4` and `-5` are 1.5–2.3 times as fast and use less memory; the files are the same. Measured on the same laptop, as
  compression / decompression / peak memory (0.18 in the same run in parentheses): E. coli, `-4` 5.6 s / 5.6 s / 604 MB (10.3 s /
  8.6 s / 605 MB); chromosome 21, `-4` 56 s / 57 s / 612 MB (115 s / 108 s / 621 MB) and `-5` 67 s / 68 s / 740 MB (152 s / 156 s
  / 749 MB); whole genome, `-4` 100 min / 103 min / 2.8 GiB (0.18: 175 min / 174 min / 3.5 GiB). These runs were made with other
  programs open on the machine.
- **0.20, speed and memory (same files):** `-4` and `-5` are faster again. Measured on this laptop by interleaving the code of
  0.19 and 0.20 block by block in one run, with other programs running: on chromosome 21 `-4` takes 14% less time, compressing and
  decompressing, and `-5` 12% less (compression); on E. coli `-4` takes 16% less (compression); on the first 20 M bases of the
  genome with the whole-genome table sizes `-4` takes 9% less and `-5` 8% less, compressing and decompressing. `-2` and `-3` no
  longer keep a second copy of the sequence: on the whole genome their peak memory falls from 1.5 to 0.8 GiB and from 1.7 to 1.0
  GiB (measured on a 2-core virtual machine).
- **0.21, speed on long sequences (same files):** from 2^25 (33.6 M) bases on, `-4` and `-5` prefetch their context tables in a
  different order. Measured on this laptop in the same way: on the first 20 M bases of the genome with the whole-genome table
  sizes `-4` takes another 6% less time than 0.20 to compress and 5% less to decompress, `-5` 5% less to compress; on chromosome
  21 `-4` takes 2% less to compress.
- **0.20, `-4` on long sequences:** above 2^28 (268 M) bases `-4` now uses 64 pointers and 16 index slots instead of 32 and 8. The
  whole human genome goes from 541,699,580 to **538,445,646 bytes** (1.3818 bits/base, 0.60% smaller; 0.13% smaller than JARVIS3's
  file in the comparison below) with 2.9 GiB of memory; decompressed and compared with the original on the virtual machine. Its
  time on this laptop has not been measured yet. On shorter sequences `-4` writes the same files as before.
- The whole-genome `-5` run has not been repeated since 0.18; the code of 0.19, 0.20 and 0.21 writes the same `-5` files on
  every dataset tried (up to the first 40 M bases of the genome with the whole-genome table sizes).

**Whole human genome** (T2T-CHM13 v2.0, 3,117,292,120 bases):

| Level | Bytes | bits/base | Compression | Decompression | Peak memory |
|---|---|---|---|---|---|
| `-0` (2 bits, no pattern search) | 779,323,069 | 2.0000 | 11 s | 9 s | 0.7 GiB |
| `-1` | 636,067,490 | 1.6324 | 2.5 min | 2.6 min | 0.8 GiB |
| **`-2` (default)** | **568,136,179** | **1.4580** | **6.7 min** | **6.9 min** | **1.5 GiB** |
| `-3` | 550,706,116 | 1.4133 | 14.3 min | 14.9 min | 1.7 GiB |
| `-4` | 541,699,580 | 1.3902 | 175.4 min | 173.5 min | 3.5 GiB |
| **`-5`** | **532,563,940** | **1.3667** | **336.6 min** | **336.0 min** | **11.3 GiB** |

All rows were measured with 0.18 (`-5` with the build just before it, which did not change the code of that level), with nothing
else running on the machine. Since then `-4` and `-5` became faster, `-2` to `-5` use less memory and the whole-genome `-4` file
became smaller (note above).

**Ratio per level on other data** (bits/base; file sizes do not depend on the machine):

| Level | SARS-CoV-2 (30 K bases) | E. coli (4.6 M) | Human chr21 (38 M) | Mouse chr19 (58 M) | Fly genome (143 M) |
|---|---|---|---|---|---|
| `-0` | 2.0091 | 2.0001 | 2.0000 | 2.0000 | 2.0000 |
| `-1` | 1.9409 | 1.9343 | 1.7373 | 1.7816 | 1.8000 |
| `-2` | 1.9356 | 1.8888 | 1.5538 | 1.6507 | 1.5986 |
| `-3` | 1.9037 | 1.8169 | 1.5258 | 1.6246 | 1.5878 |
| `-4` | 1.9323 | 1.8057 | 1.5026 | 1.6034 | 1.5699 |
| `-5` | 1.9125 | 1.8048 | 1.5004 | 1.5999 | 1.5682 |

**The two ends: almost no repeats and almost only repeats** (bytes, bits/base):

| Level | Bundibugyo ebolavirus (18,940 bases) | Human Y chromosome (62,460,029 bases) |
|---|---|---|
| `-0` | 4,768 · 2.0139 | 15,615,044 · 2.0000 |
| `-1` | 4,674 · 1.9742 | 6,894,933 · 0.8831 |
| `-2` | 4,672 · 1.9734 | 3,892,254 · 0.4985 |
| `-3` | 4,675 · 1.9747 | 3,725,341 · 0.4771 |
| `-4` | 4,734 · 1.9996 | 3,623,583 · 0.4641 |
| `-5` | 4,660 · 1.9683 | 3,625,978 · 0.4644 |

The virus stays near 2 bits at every level; the 33-byte file header is what lifts `-0` above 2. The Y is the complete one of
T2T-CHM13 v2.0, compressed on its own. Its last 30 M bases are almost all satellite DNA and take 0.06 bits/base alone (`-5`);
its first 27 M bases take 0.99. Following repeats is what pays here: `-2` is already below 0.5, and `-4` is 2,395 bytes smaller
than `-5`. The Y was measured with 0.21 on a 2-core virtual machine, the virus with the rows above; every file was decompressed
and compared with the original.

Time and memory on chromosome 21 (compression / decompression / peak memory): `-0` 0.1 s / 0.1 s / 11 MB · `-1` 2.0 s /
2.2 s / 42 MB · `-2` 4.7 s / 5.0 s / 116 MB · `-3` 8.5 s / 8.7 s / 310 MB · `-4` 105 s / 122 s / 621 MB · `-5` 175 s /
168 s / 749 MB. Decompression takes about as long as compression.

The table covers 32 datasets: our own set, the 17 sequences of DNAcorpus, the fly genome and the whole human genome. Over the
24 datasets longer than 1 M bases, the file of `-3` is 2.2% smaller than that of `-2` (median; 0.45–4.5%) in 1.95× the time
(median; 1.6–2.4×), and `-4` is another 1.1% smaller (median; 0.25–2.3%) in about 11× the time of `-3`. Times are single
measurements and vary from dataset to dataset.

**Which level?**
- **Very small files** (≲120 KB: viruses, mitochondria, phages, plasmids): the levels are within a few percent of each other
  and all take under a second; `-3` or `-5` gives the smallest file (on these files `-4` can be larger than `-3`).
- **Bacteria and archaea** (genomes longer than 1 M bases): `-3` (with the codon model) is 3.2–4.5% smaller than `-2` in about
  twice the time. `-4` adds 0.25–0.7% at 8–13× the time of `-3`; `-5` changes less than 0.1%.
- **Eukaryotic chromosomes and genomes:** `-2` is clearly smaller than `-1` (7.7–10.6% in human, ~2.5× the time). `-3` takes
  human another 1.8–1.9% down on chromosomes and 3.1% on the whole genome, in about twice the time; `-4` another 1.5–1.6%
  (10–14× the time of `-3`); `-5` adds 0.1–0.3% on chromosomes (~1.6× the time) and 1.7% on the whole genome.
- **Why `-2` is the default:** within minutes and with little memory, a file 8–11% smaller than `-1`. `-3` is the next step:
  about twice the time and, on large data, about twice the memory. From `-3` to the main model (`-4`) the time grows 8–14-fold
  (12× on the whole genome).
- **Memory (`-M`):** at chromosome size the default tables are close to saturation: on chromosome 21, `-M 4G` makes `-4` only
  0.03% smaller while using several times the memory. On sequences longer than 268 M bases a budget is set automatically
  ([Build and usage](#build-and-usage)).

## Comparison with other tools

The aim is not to race tools against each other but to show where each level stands. VisionC tries to keep ratio, CPU time,
memory and disk in balance. In the tables each VisionC level sits next to the setting of another tool that stands closest
to it on these axes. Mostly that tool is JARVIS3 (cobilab, University of Aveiro), because among the tools we measured it has
the widest range of levels and the best ratio.

### Whole human genome, same machine

JARVIS3 was run on the same laptop with the script of the best reproducible entry in the HumanGenome table (Run56), the
release of that date and the same preprocessing, and reproduced its published result.

| Tool and level | Bytes | bits/base | Compression | Peak memory |
|---|---|---|---|---|
| VisionC `-2` | 568,136,179 | 1.4580 | 6.7 min | 1.5 GiB |
| VisionC `-3` | 550,706,116 | 1.4133 | 14.3 min | 1.7 GiB |
| VisionC `-4` | 541,699,580 | 1.3902 | 175 min | 3.5 GiB |
| JARVIS3 (Run56 setting; published 539,129,963 bytes) | 539,137,262 | 1.3836 | 413 min | 13.8 GiB |
| **VisionC `-5`** | **532,563,940** | **1.3667** | **337 min** | **11.3 GiB** |

- **Closest level, `-5`:** in file size JARVIS3 sits between `-4` and `-5`; it takes more time and memory than `-5`. The `-5`
  file is 1.22% smaller than JARVIS3's, compression takes 18% less time and 18% less memory. It is 1.04% smaller than the best
  entry in the HumanGenome table (538,155,679 bytes).
- **Fast end:** the `-2` file is 5.4% larger than JARVIS3's, in ~1/60 of the time and with a ninth of the memory; the `-3`
  file is 2.1% larger, in ~1/29 of the time and with an eighth of the memory.
- **Since 0.20** the `-4` file is 538,445,646 bytes with 2.9 GiB of memory: 0.13% smaller than JARVIS3's. Its time on this machine
  has not been measured yet, so the table keeps the 0.18 row.
- JARVIS3 was measured on a different day with a browser open, so its times are approximate
  (`results/t2t_kit_result.txt`). Byte counts do not depend on the machine.

### Chromosome 21, all tools on the same machine

Human chromosome 21 (38 M bases). All tools were measured one after another on the same machine: a 2-core virtual machine with
nothing else running, 23 December 2026. Every VisionC and JARVIS3 level was run at least twice; the table gives the fastest
time. Rows are sorted by file size so that the closest levels sit next to each other; the VisionC rows were decompressed and
compared with the original:

| Tool and level | Bytes | bits/base | Compression | Memory |
|---|---|---|---|---|
| VisionC `-0` (2 bits, no pattern search) | 9,509,679 | 2.0000 | 0.1 s | 11 MB |
| VisionC `-1` | 8,260,447 | 1.7373 | 1.9 s | 42 MB |
| JARVIS3 -l 16 | 7,776,574 | 1.6355 | 10.7 s | 206 MB |
| JARVIS3 -l 26 | 7,425,925 | 1.5618 | 38.8 s | 3,960 MB |
| **VisionC `-2` (default)** | **7,387,885** | **1.5538** | **5.7 s** | **117 MB** |
| VisionC `-3` | 7,254,945 | 1.5258 | 9.8 s | 310 MB |
| JARVIS3 -l 33 | 7,228,868 | 1.5203 | 144 s | 1,294 MB |
| JARVIS3 -l 36 (its best level) | 7,208,796 | 1.5161 | 432 s | 5,338 MB |
| VisionC `-4` | 7,144,494 | 1.5026 | 126 s | 621 MB |
| **VisionC `-5`** | **7,133,955** | **1.5004** | **197 s** | **749 MB** |

- **`-2` ↔ JARVIS3 -l 26:** the `-2` file is 0.5% smaller; ~7× faster, ~34× less memory. It is 5.0% smaller than -l 16, in about
  half the time.
- **`-3` ↔ JARVIS3 -l 33:** the `-3` file is 0.36% larger; ~15× faster, ~4× less memory.
- **`-4` / `-5` ↔ JARVIS3 -l 36:** `-4` is 0.89% smaller, ~3.4× faster with ~9× less memory; `-5` is 1.04% smaller, ~2.2× faster
  with ~7× less memory.
- Other tools (bits/base, compression time, one run each): GeCo3 -l 8 1.5806 (83 s); NAF --level 22 1.7755 (20 s); zstd -19
  1.7752 (45 s); xz -9e 1.7757 (66 s); bzip2 -9 2.0590 (2.4 s). The memory of `-0` and `-1` comes from the level table (at such
  small values the comparison script shows its own ~90 MB baseline).
- Raw rows, slower runs included: `results/comparison.csv` (rows of 23 December 2026).

### Other data

VisionC `-5` next to the best of the JARVIS3 levels tried on each dataset. All VisionC files were decompressed and compared
with the original. The first five are the main development data; some of the others were also used when the seed patterns
were chosen:

| Data | Bases | VisionC `-5` (bytes) | bits/base | JARVIS3 (bytes) | bits/base | Difference |
|---|---|---|---|---|---|---|
| E. coli | 4,638,690 | **1,046,481** | 1.8048 | 1,085,264 (-l 36) | 1.8717 | −3.57% |
| Human chr20, 8 M bases | 8,000,000 | **1,515,755** | 1.5158 | 1,529,466 (-l 36) | 1.5295 | −0.90% |
| Human chr21, 5 M bases | 5,000,000 | **749,329** | 1.1989 | 758,979 (-l 36) | 1.2144 | −1.27% |
| Human chr21, 1 M bases | 1,000,000 | **215,081** | 1.7206 | 215,907 (-l 33) | 1.7273 | −0.38% |
| Moth mitochondrion | 15,354 | **3,192** | 1.6631 | 3,279 (-l 26) | 1.7085 | −2.65% |
| *Bacteroides fragilis* | 5,248,938 | **1,205,626** | 1.8375 | 1,263,933 (-l 20) | 1.9264 | −4.61% |
| *Haemophilus influenzae* | 1,890,469 | **416,128** | 1.7610 | 438,686 (-l 24) | 1.8564 | −5.14% |
| *Candidatus* Portiera (endosymbiont) | 358,242 | **76,870** | 1.7166 | 80,491 (-l 20) | 1.7975 | −4.50% |
| Plasmid pUTI89 | 114,230 | **26,665** | 1.8675 | 27,350 (-l 20) | 1.9154 | −2.50% |
| SARS-CoV-2 | 29,829 | **7,131** | 1.9125 | 7,275 (-l 16) | 1.9511 | −1.98% |
| Yeast chromosome I | 230,218 | **51,596** | 1.7929 | 52,562 (-l 16) | 1.8265 | −1.84% |
| Kiwi chromosome 1 (plant) | 6,999,598 | **1,360,729** | 1.5552 | 1,376,879 (-l 36) | 1.5737 | −1.17% |
| Human chromosome 22 (GRCh38) | 37,237,030 | **6,774,428** | 1.4554 | 6,838,176 (-l 36) | 1.4691 | −0.93% |
| Mouse chromosome 19 | 58,220,004 | **11,643,265** | 1.5999 | 11,745,341 (-l 36) | 1.6139 | −0.87% |

- **Mouse chromosome 19, other levels:** `-2` gives 12,013,041 bytes, 4.1% smaller than JARVIS3 -l 16 (12,530,076); `-4` gives
  11,668,830 bytes, 0.65% smaller than JARVIS3 -l 36.
- **Codon model:** it makes the file 2.4–3.3% smaller in bacteria (1.5% in the small endosymbiont genome), about 1% in the
  virus and the plasmid, 0.4% in yeast, and has no effect in the plant and human chromosomes: the gain follows gene density.
  Measured by turning the model off (`DNACM_OZ=1023`), without counting the difference in the header.
- JARVIS3 levels tried: -l 12, 16, 20, 24 on the small genomes, plus -l 26, 33, 36 on kiwi and human chromosome 22; -l 16 and 36
  on mouse; -l 7, 16, 26, 33, 36 on the first five. Data: nf-core/test-datasets and the Canterbury corpus (pinned commits,
  `data/MANIFEST.md`).

**FASTA.** The FASTA file of mouse chromosome 19 (62,648,412 bytes; 3.2 M N, 39% of the bases soft-masked) goes down to 12,234,750
bytes with `-2` and comes back byte for byte.

**Whole genome as FASTA.** `-0` packs the 3.16 GB FASTA file of the whole genome into 804,464,920 bytes in 11 seconds (2.065
bits/base: 779 MB of bases + 25 MB of mask, N runs and headers stored raw) and unpacks it byte for byte in 13 seconds.

Raw measurements are in `results/`: VisionC in `level_table_v018.txt`; JARVIS3 and the other tools in `comparison.csv`,
`t2t_kit_result.txt`, `external_test_mm_chr19.txt` and `v014_measurement.txt`.

## Build and usage

```
gcc -O3 -march=native -o visionc src/visionc.c
```

clang works too. `-march=native` is only for speed; the output file does not depend on build options. Since 0.19 the main
model (`-4`, `-5`) uses AVX2 when the build enables it (64-bit x86, gcc or clang; `-march=native` or `-mavx2`); otherwise it
runs plain C and writes the same files. Tested on Linux
x86-64, and cross-compiled and run under emulation for ARM64, big-endian s390x and 32-bit x86/ARM. Works on Windows through
WSL; not tested with native Windows compilers or on macOS.

```
visionc c [options] input output.vc     compress
visionc d output.vc restored            decompress (stops with an error and writes nothing if the checksum does not match)
```

| Option | Meaning |
|---|---|
| `-0` … `-5` | Speed/ratio level, default `-2`. `-0` 2 bits per base without pattern search, at disk speed (N, mask and headers kept); `-1` fast core, context models only; `-2` default: fast core + repeat pointers; `-3` strong fast core (more repeat candidates, a second mixer, probability refinement; codon model in coding sequence); `-4` main model, codon model included; `-5` best ratio. Time and memory: [measurements](#measurements-on-our-machine). |
| `-M budget` | Memory budget (`13.7G`, `14000M` or bytes; G and M are binary units: 1G = 2^30 bytes). Table sizes grow to the largest values that fit; the budget covers the sequence itself and all tables. If not given, tables are sized by sequence length; on sequences longer than 268 M bases ~0.75 bytes per base go to the tables (`-5`: a budget of ~4.4 bytes per base, plus a direct seed index on sequences longer than 2^31 bases: ~11.3 GiB of real memory on the whole human genome; if the machine has less, lower it with `-M`, and the seed index then stays at its normal size). In `-1` and `-2` the tables are fixed; an insufficient budget is an error. |
| `-q` | Quiet: a single result line (`SONUC ...`). |
| `-H` / `-K` / `-T` | Bits of the context tables / k=20 index / match table (default: by sequence length, at most 22). |

Limits: input up to ~4.29 GB. The whole sequence is kept in memory at 2 bits per base: ~0.25 bytes per base, plus the tables of
the level (whole human genome: `-0` 0.7 GiB, `-1` 0.8 GiB, `-2` 0.8 GiB, `-3` 1.0 GiB, `-4` 2.9 GiB; `-5` 11.3 GiB with 0.18, not
re-measured since).

## How it works

Bit-level context mixing. Each base is split into two binary decisions; the probability of each decision comes from:

- 12 context orders from 1 to 24 (counters in hash tables),
- sets of pointers that follow long repeats: found in forward and reverse-complement direction through k=12 and k=20 seed
  indexes, realigned across small insertions and deletions,
- fast-adapting local composition models.

These predictions are combined in three mixers. The mixers pick their weight set by "regime": the model's recent error
level, the local GC content and the match state. The result goes through a three-stage probability refinement (SSE) and is
written by a 32-bit arithmetic coder. A small correction table learns which base actually follows, given the most likely
base of the repeat set, how confident the set is, and the last two bases; it feeds two more inputs to the mixers. The code
also contains a small corrective neural network (`DNACM_NN=1`); it is off in the published levels.

**Verified candidates and spaced seeds (`-4` and `-5`).** Before a repeat candidate found through a seed match enters the
pointer set, its last 32 bases are compared with the current position (packed 2 bits, one popcount; reverse strand
included). A candidate that is not similar enough is dropped (threshold from the sequence length: 16–20 matches); an
accepted one starts its hit counter and initial weight from that similarity, and if the set is full it replaces the weakest
pointer. The key of the 12-base seed is no longer 12 adjacent bases but 12 bases picked by a pattern from a 16–17-base
window, so copies damaged by mutations are found earlier. In coding-dense sequence (bacteria, viruses) the pattern skips the
third codon position; the pattern is chosen from the sequence's codon periodicity and written to the header. Together they
make the file smaller and the run shorter (useless candidates are dropped). On sequences shorter than 2^20 bases they have
no effect, so they are off there. The same idea was tried in `-2` (−0.80% on the whole genome), but it slowed compression by
25%, so it is off at the default level (it can be tried with `DNACM_HSP`); `-3` uses it.

**Codon model.** In protein-coding sequence the statistics of a base depend on its position in the codon and on the strand
the gene is on. The model races seven hypotheses (three reading frames × two strands + "non-coding"): for each it tracks how
cheaply the last bases would have been coded under it, and takes the cheapest as the class of the base. Small tables keyed
by the class and the last 2, 3 and 5 bases feed three inputs to the mixers. Every update is also written, reverse
complemented, to the class of the opposite strand, so what is learned from genes on one strand also predicts genes on the
other. Gene boundaries and frames are not stored: the decoder does the same tracking itself. In non-coding sequence the
inputs have no effect.

**Large sequences.** Candidates for the repeat pointers come from two seed indexes: 12-base seeds (the last 16 positions of
each) and 20-base seeds for long repeats. The budget given with `-M` (if not given, ~0.75 bytes per base on sequences longer
than 268 M bases) is shared between the context tables and the long-repeat index; `-M` does not enlarge the 12-base index.
`-5` without `-M` keeps the 12-base seeds in a direct index (2^24 buckets) instead of a hashed one on sequences longer than
2^31 bases (+0.75 GiB; 0.23% gain on the first 492 M bases of the genome). Index sizes can be set by hand for experiments with
`DNACM_RK` and `DNACM_R1B` and are written to the header.

**Fast core (`-1`, `-2`).** A lean model separate from the main model. `-1` has three context orders (1, 6 and 11 at
chromosome size; 8 bytes per slot) and a small mixer that picks its weights by how often the context has been seen. `-2`
uses four context orders (1, 4, 8, 11) and adds repeat pointers: the last position of every 12-base seed is kept in an index,
a candidate is checked against the bit mask of the last 32 bases, and up to six pointers are followed in forward and
reverse-complement direction. The reliability of each pointer is read from an adaptive table chosen by its recent hit/miss
history. A small correction table also learns which base actually follows, given the base predicted by the best pointer and
the last two bases (it catches the typical changes in diverged repeats).

**Strong fast core (`-3`).** `-3` keeps the context models of `-2` and strengthens the repeat side. Each index bucket
holds the last four positions of its seed, and the seed is spaced (chosen by the same codon-periodicity rule as in the main
model), so up to eight pointers are followed. A pointer that loses its alignment tries the alignments shifted by ±1 and ±2
(small insertions and deletions). A second mixer, whose weight set is chosen by the last base and the recent error level, is
averaged with the first, and two adaptive probability-refinement tables (keyed by the last six bases and by the state of the
best pointer) correct the result. In coding-dense sequence and on sequences shorter than 2^24 bases the codon model of the
main model is added. On the whole human genome `-3` is 3.07% smaller than `-2`, in 2.1× the time and with 1.7 GiB.

Levels `-0`…`-5` are meant to stay as they are; higher levels may be added later.

All arithmetic is fixed-point; log2, 2^x, division and the compression curves are tables built with integer algorithms.
That is why the result is the same everywhere. Full definition of the file format and the model: `src/FORMAT.md`
and `src/visionc.c`.

## Verification

- **Portability matrix** (`src/test/portability.sh`): 13 compiler/architecture variants × 192 files; the compressed files
  are byte-identical and all decompress correctly. In addition, on data longer than 2^20 bases the default path (verified
  candidates and pattern choice) gives the same file across compiler and architecture variants. One variant runs the AVX2
  path under the sanitizers; that path writes the same files as the plain C path. The files of 0.21 are those of 0.18, except
  `-4` on sequences longer than 2^28 bases. Latest result: `results/portability_v021.txt`.
- **Level table** (`kit_levels/`): 32 datasets × 6 levels; every measurement was decompressed and compared with the original.
- **Corrupt and random input test** (`src/test/fuzz.py`): with a UBSan + ASan build, random FASTA/binary files, random
  options and corrupted .vc files; 0 errors.

## Whole-genome record: VisionC with a neural network

A separate tool built on VisionC's model compressed T2T-CHM13 to **522,075,864 bytes** (1.3398 bits/base, weights included)
with a 9.9-million-parameter mixing network: 2.99% smaller than JARVIS3's best entry in the HumanGenome table and 2.0% smaller
than VisionC `-5`. Decompression was verified on a separate machine (0 differences; 47.8 hours on 8 cores). Details and
files: `rekor/README.md`.

## Repository layout

| Path | Contents |
|---|---|
| `src/visionc.c` | The whole program |
| `src/FORMAT.md` | File format (VSC7) |
| `src/test/` | Portability matrix, corrupt input test, test input generator |
| `src/compare.py`, `src/pareto.py`, `src/install_jarvis3.sh` | Comparison with other tools, Pareto page, installing JARVIS3 at a pinned version |
| `src/download_data.sh`, `src/download_extra_data.sh`, `src/prep.py` | Download and prepare the data at pinned versions (extra: fly genome, DNAcorpus) |
| `src/t2t_profile.py` | Per-chromosome comparison from the T2T kit's region logs |
| `kit_t2t/` | Kit for comparing with JARVIS3 on the whole human genome under the same memory budget (Windows + WSL2; carries its own, older copy of VisionC) |
| `kit_levels/` | Level table kit (Windows + WSL2): all levels, all datasets and the whole human genome |
| `results/` | Raw measurements: level table, comparisons, whole genome, portability matrix |
| `rekor/` | Whole-genome record: VisionC + neural network (weights, decoder source, sha256; the compressed file is attached to the GitHub release) |
| `data/MANIFEST.md` | Sources and summaries of the datasets (the data itself is not in the repository) |

## Acknowledgements

VisionC was written from scratch, but not in a vacuum. The published methods and code of open-source compressors were
studied: JARVIS2, JARVIS3 and GeCo3 (cobilab, University of Aveiro), the cmix and paq family, NAF, zstd and xz. Where they
gain and where they hit bottlenecks was measured, and the lessons shaped VisionC's design. The HumanGenome table, the yardstick
of the comparisons, is also cobilab's work.

## License

MIT. See `LICENSE`.

---

# VisionC (Türkçe)

[English](#visionc) · **Türkçe**

[Ölçümler](#kendi-makinemizde-ölçümler) · [Karşılaştırma](#başka-araçlarla-karşılaştırma) · [Derleme ve kullanım](#derleme-ve-kullanım) · [Nasıl çalışır](#nasıl-çalışır) · [Doğrulama](#doğrulama) · [Bütün genom rekoru](#bütün-genom-rekoru-sinir-ağıyla-visionc)

Kayıpsız DNA sıkıştırıcı. Tek C dosyası, bağımlılık yok, kayan nokta yok.

- FASTA dosyalarını (çok kayıtlı, küçük harf maskeli, N/IUPAC harfli, CRLF satır sonlu) ve düz dizileri **bayt bayt**
  geri getirecek şekilde sıkıştırır. DNA olmayan dosyaları (protein, metin, ikili) genel bir metin modeliyle sıkıştırır.
- Çekirdek tamamen tamsayıdır: 13 derleyici/işlemci varyantında (gcc ve clang, -O0…-O3, -ffast-math; x86-64, ARM64,
  büyük-endian s390x, 32 bit x86 ve ARM) aynı girdi **bayt bayt aynı dosyayı** üretir. Bir makinede sıkıştırılan dosya
  başka bir makinede açılır.
- Altı seviye: `-0` (desen aramadan 2 bit, disk hızında) ile `-5` (en iyi oran) arası. Varsayılan `-2` bütün insan
  genomunu yaklaşık 7 dakikada ve 1,5 GiB bellekle 1,458 bit/baza indirir, `-3` yaklaşık 14 dakikada 1,413 bit/baza; `-5`
  1,367 bit/baza, 11,3 GiB bellekle: JARVIS3'ün aynı makinedeki dosyasından %1,22 küçük, 413 yerine 337 dakikada (0.18 ile
  ölçüldü; o günden beri daha hızlı, aşağıdaki nota bakın).
- Protein kodlayan diziyi tanır (kodon modeli): okuma çerçevesini ve zinciri izler. Bakteri genomlarında dosya %2,4–3,3
  küçülür; insan DNA'sında etkisizdir.
- Sürüm: **0.21**.

## Kendi makinemizde ölçümler

Bütün ölçümler tek makinede: HP Victus dizüstü bilgisayar, AMD Ryzen 7 8845HS (8 çekirdek, 16 iş parçacığı),
32 GB RAM; Windows'ta WSL2 (Ubuntu, WSL'ye 23 GB bellek), gcc 15.2.0 (`-O3 -march=native`). VisionC tek iş parçacığıyla
çalışır. Her satır: sıkıştır, aç, özgün diziyle bayt bayt karşılaştır; hepsi aynı çıktı. Kit `kit_levels/`, ham satırlar
`results/level_table_v018.csv`.

**Aşağıdaki tablolar ve karşılaştırmalar 0.18 ile ölçüldü, henüz yeniden ölçülmedi.** O günden beri:

- **0.19:** `-4` ve `-5` 1,5–2,3 kat hızlı ve daha az bellek kullanıyor; dosyalar aynı. Aynı dizüstünde ölçülenler, sıkıştırma /
  açma / tepe bellek olarak (parantez içinde aynı koşudaki 0.18): E. coli, `-4` 5,6 s / 5,6 s / 604 MB (10,3 s / 8,6 s / 605 MB);
  21. kromozom, `-4` 56 s / 57 s / 612 MB (115 s / 108 s / 621 MB) ve `-5` 67 s / 68 s / 740 MB (152 s / 156 s / 749 MB); bütün
  genom, `-4` 100 dk / 103 dk / 2,8 GiB (0.18: 175 dk / 174 dk / 3,5 GiB). Bu ölçümler makinede başka programlar açıkken yapıldı.
- **0.20, hız ve bellek (dosyalar aynı):** `-4` ve `-5` bir kez daha hızlandı. Bu dizüstünde, 0.19 ile 0.20'nin kodu tek koşuda
  blok blok dönüşümlü çalıştırılarak, başka programlar açıkken ölçüldü: 21. kromozomda `-4` sıkıştırırken ve açarken %14, `-5`
  sıkıştırırken %12 daha kısa sürüyor; E. coli'de `-4` sıkıştırırken %16; genomun ilk 20 M bazında, bütün genomun tablo
  boylarıyla, sıkıştırırken ve açarken `-4` %9, `-5` %8. `-2` ve `-3` artık dizinin ikinci bir kopyasını tutmuyor: bütün genomda
  tepe bellekleri 1,5'ten 0,8 GiB'a ve 1,7'den 1,0 GiB'a iniyor (2 çekirdekli bir sanal makinede ölçüldü).
- **0.21, uzun dizide hız (dosyalar aynı):** 2^25 (33,6 M) bazdan başlayarak `-4` ve `-5` bağlam tablolarını önceden isterken
  başka bir sıra kullanıyor. Bu dizüstünde aynı yolla ölçüldü: genomun ilk 20 M bazında, bütün genomun tablo boylarıyla `-4`,
  0.20'ye göre sıkıştırırken %6, açarken %5, `-5` sıkıştırırken %5 daha kısa sürüyor; 21. kromozomda `-4` sıkıştırırken %2.
- **0.20, uzun dizide `-4`:** 2^28 (268 M) bazdan uzun dizide `-4` artık 32 işaretçi ve 8 dizin yuvası yerine 64 işaretçi ve 16
  yuva kullanıyor. Bütün insan genomu 541.699.580 bayttan **538.445.646 bayta** iniyor (1,3818 bit/baz, %0,60 küçük; aşağıdaki
  karşılaştırmada JARVIS3'ün dosyasından %0,13 küçük), 2,9 GiB bellekle; sanal makinede açılıp özgün diziyle karşılaştırıldı. Bu
  dizüstündeki süresi henüz ölçülmedi. Daha kısa dizide `-4` eskisiyle aynı dosyaları yazıyor.
- Bütün genomun `-5` koşusu 0.18'den beri yinelenmedi; 0.19, 0.20 ve 0.21'in kodu denenen her veride aynı `-5` dosyasını yazıyor
  (en büyüğü: bütün genomun tablo boylarıyla genomun ilk 40 M bazı).

**Bütün insan genomu** (T2T-CHM13 v2.0, 3.117.292.120 baz):

| Seviye | Bayt | bit/baz | Sıkıştırma | Açma | Tepe bellek |
|---|---|---|---|---|---|
| `-0` (2 bit, desen aramaz) | 779.323.069 | 2,0000 | 11 s | 9 s | 0,7 GiB |
| `-1` | 636.067.490 | 1,6324 | 2,5 dk | 2,6 dk | 0,8 GiB |
| **`-2` (varsayılan)** | **568.136.179** | **1,4580** | **6,7 dk** | **6,9 dk** | **1,5 GiB** |
| `-3` | 550.706.116 | 1,4133 | 14,3 dk | 14,9 dk | 1,7 GiB |
| `-4` | 541.699.580 | 1,3902 | 175,4 dk | 173,5 dk | 3,5 GiB |
| **`-5`** | **532.563.940** | **1,3667** | **336,6 dk** | **336,0 dk** | **11,3 GiB** |

Bütün satırlar 0.18 ile (`-5`, ondan hemen önceki derlemeyle; 0.18 o seviyenin kodunu değiştirmedi), makinede başka iş yokken
ölçüldü. O günden beri `-4` ve `-5` hızlandı, `-2`–`-5` daha az bellek kullanıyor ve bütün genomun `-4` dosyası küçüldü
(yukarıdaki not).

**Seviye başına oran, başka verilerde** (bit/baz; dosya boyu makineden bağımsızdır):

| Seviye | SARS-CoV-2 (30 K baz) | E. coli (4,6 M) | İnsan chr21 (38 M) | Fare chr19 (58 M) | Sinek genomu (143 M) |
|---|---|---|---|---|---|
| `-0` | 2,0091 | 2,0001 | 2,0000 | 2,0000 | 2,0000 |
| `-1` | 1,9409 | 1,9343 | 1,7373 | 1,7816 | 1,8000 |
| `-2` | 1,9356 | 1,8888 | 1,5538 | 1,6507 | 1,5986 |
| `-3` | 1,9037 | 1,8169 | 1,5258 | 1,6246 | 1,5878 |
| `-4` | 1,9323 | 1,8057 | 1,5026 | 1,6034 | 1,5699 |
| `-5` | 1,9125 | 1,8048 | 1,5004 | 1,5999 | 1,5682 |

**İki uç: neredeyse hiç tekrar yok ve neredeyse hep tekrar** (bayt, bit/baz):

| Seviye | Bundibugyo ebolavirüsü (18.940 baz) | İnsan Y kromozomu (62.460.029 baz) |
|---|---|---|
| `-0` | 4.768 · 2,0139 | 15.615.044 · 2,0000 |
| `-1` | 4.674 · 1,9742 | 6.894.933 · 0,8831 |
| `-2` | 4.672 · 1,9734 | 3.892.254 · 0,4985 |
| `-3` | 4.675 · 1,9747 | 3.725.341 · 0,4771 |
| `-4` | 4.734 · 1,9996 | 3.623.583 · 0,4641 |
| `-5` | 4.660 · 1,9683 | 3.625.978 · 0,4644 |

Virüs her seviyede 2 bitin yakınında kalıyor; `-0`'ı 2'nin üstüne çıkaran, 33 baytlık dosya başlığı. Y, T2T-CHM13 v2.0'ın eksiksiz Y
kromozomu, tek başına sıkıştırıldı. Son 30 M bazının neredeyse tamamı uydu DNA; bu bölüm tek başına 0,06 bit/baz tutuyor (`-5`), ilk
27 M bazı 0,99. Burada kazandıran, tekrarları izlemek: `-2` şimdiden 0,5'in altında, `-4` de `-5`'ten 2.395 bayt küçük. Y, 0.21 ile 2
çekirdekli bir sanal makinede ölçüldü, virüs yukarıdaki satırlarla birlikte; her dosya açılıp özgün diziyle karşılaştırıldı.

Kromozom 21'de süre ve bellek (sıkıştırma / açma / tepe bellek): `-0` 0,1 s / 0,1 s / 11 MB · `-1` 2,0 s / 2,2 s / 42 MB ·
`-2` 4,7 s / 5,0 s / 116 MB · `-3` 8,5 s / 8,7 s / 310 MB · `-4` 105 s / 122 s / 621 MB · `-5` 175 s / 168 s / 749 MB.
Açma süresi sıkıştırmayla aynı düzeydedir.

Tablo 32 veriyi kapsıyor: bizim veri setimiz, DNAcorpus'un 17 dizisi, sinek genomu ve bütün insan genomu. 1 M bazdan uzun 24
veride `-3`'ün dosyası `-2`'ninkinden %2,2 küçük (ortanca; %0,45–4,5), süresi 1,95 kat (ortanca; 1,6–2,4 kat); `-4` bir %1,1
daha küçük (ortanca; %0,25–2,3), süresi `-3`'ün yaklaşık 11 katı. Süreler tek ölçüm; veriden veriye oynuyor.

**Hangi seviye?**
- **Çok küçük dosyalar** (≲120 KB: virüs, mitokondri, faj, plazmit): seviyeler arasındaki fark birkaç yüzde; hepsi bir
  saniyenin altında; en küçük dosyayı `-3` ya da `-5` veriyor (bu dosyalarda `-4`, `-3`'ten büyük çıkabiliyor).
- **Bakteri ve arke** (1 M bazdan uzun genomlar): `-3` (kodon modeliyle) `-2`'den %3,2–4,5 küçük, süre yaklaşık iki kat. `-4`
  %0,25–0,7 ekliyor, süresi `-3`'ün 8–13 katı; `-5` %0,1'den az değiştiriyor.
- **Ökaryot kromozomları ve genomları:** `-2`, `-1`'den belirgin biçimde küçük (insanda %7,7–10,6; süre ~2,5 kat). `-3` insanda
  kromozomlarda %1,8–1,9, bütün genomda %3,1 daha küçültüyor, süre yaklaşık iki kat; `-4` bir %1,5–1,6 daha (süresi `-3`'ün
  10–14 katı); `-5` kromozomlarda %0,1–0,3 (süre ~1,6 kat), bütün genomda %1,7 ekliyor.
- **Neden varsayılan `-2`:** dakikalar içinde ve az bellekle `-1`'den %8–11 küçük dosya. Sonraki basamak `-3`: süre yaklaşık iki
  kat, büyük veride bellek de yaklaşık iki kat. `-3`'ten ana modele (`-4`) geçişte süre 8–14 kat artıyor (bütün genomda 12 kat).
- **Bellek (`-M`):** kromozom boyunda varsayılan tablolar doyuma yakın: kromozom 21'de `-M 4G`, `-4`'ü yalnız %0,03 küçültüyor,
  belleği ise birkaç kat artırıyor. 268 M bazdan büyük dizide bütçe kendiliğinden ayrılır
  ([Derleme ve kullanım](#derleme-ve-kullanım)).

## Başka araçlarla karşılaştırma

Amaç araçları yarıştırmak değil, her seviyenin nerede durduğunu göstermek. VisionC'de oran, işlemci süresi, bellek ve disk
birlikte, olabildiğince dengede tutulmaya çalışıldı. Tablolarda her VisionC seviyesi, bu eksenlerde ona en yakın duran başka
bir aracın ayarıyla yan yana. Çoğu yerde bu araç JARVIS3 (cobilab, Aveiro Üniversitesi), çünkü ölçtüğümüz araçlar arasında en
geniş seviye yelpazesine ve en iyi orana sahip olan o.

### Bütün insan genomu, aynı makinede

JARVIS3, HumanGenome tablosundaki tekrar üretilebilir en iyi sonucunun (Run56) betiğiyle, o tarihteki sürümüyle ve aynı ön
işlemeyle aynı dizüstünde koşturuldu ve yayımlanan sonucunu tekrar üretti.

| Araç ve seviye | Bayt | bit/baz | Sıkıştırma | Tepe bellek |
|---|---|---|---|---|
| VisionC `-2` | 568.136.179 | 1,4580 | 6,7 dk | 1,5 GiB |
| VisionC `-3` | 550.706.116 | 1,4133 | 14,3 dk | 1,7 GiB |
| VisionC `-4` | 541.699.580 | 1,3902 | 175 dk | 3,5 GiB |
| JARVIS3 (Run56 ayarı; yayımlanan 539.129.963 bayt) | 539.137.262 | 1,3836 | 413 dk | 13,8 GiB |
| **VisionC `-5`** | **532.563.940** | **1,3667** | **337 dk** | **11,3 GiB** |

- **En yakın seviye `-5`:** JARVIS3 dosya boyunda `-4` ile `-5` arasında duruyor; süresi ve belleği `-5`'ten fazla. `-5`'in
  dosyası JARVIS3'ünkünden %1,22 küçük, sıkıştırması %18 kısa, belleği %18 az. HumanGenome tablosundaki en iyi sonuçtan
  (538.155.679 bayt) %1,04 küçük.
- **Hızlı uç:** `-2`'nin dosyası JARVIS3'ünkünden %5,4 büyük; buna karşılık ~60'ta bir sürede ve dokuzda bir bellekle. `-3`'ün
  dosyası %2,1 büyük; ~29'da bir sürede ve sekizde bir bellekle.
- **0.20'den beri** `-4`'ün dosyası 2,9 GiB bellekle 538.445.646 bayt: JARVIS3'ünkünden %0,13 küçük. Bu makinedeki süresi henüz
  ölçülmedi; tabloda 0.18 satırı duruyor.
- JARVIS3 ayrı bir günde, makinede tarayıcı açıkken ölçüldü; süreleri yaklaşık (`results/t2t_kit_result.txt`). Bayt sayıları
  makineden bağımsızdır.

### Kromozom 21, bütün araçlar aynı makinede

İnsan kromozomu 21 (38 M baz). Bütün araçlar aynı makinede art arda ölçüldü: 2 çekirdekli sanal makine, makinede başka iş
yokken, 23 Aralık 2026. VisionC'nin ve JARVIS3'ün her seviyesi en az iki kez koşturuldu; tabloda en kısa süre var. Satırlar, en
yakın seviyeler yan yana gelecek biçimde dosya boyuna göre sıralı; VisionC satırları açılıp özgün diziyle karşılaştırıldı:

| Araç ve seviye | Bayt | bit/baz | Sıkıştırma | Bellek |
|---|---|---|---|---|
| VisionC `-0` (2 bit, desen aramaz) | 9.509.679 | 2,0000 | 0,1 s | 11 MB |
| VisionC `-1` | 8.260.447 | 1,7373 | 1,9 s | 42 MB |
| JARVIS3 -l 16 | 7.776.574 | 1,6355 | 10,7 s | 206 MB |
| JARVIS3 -l 26 | 7.425.925 | 1,5618 | 38,8 s | 3.960 MB |
| **VisionC `-2` (varsayılan)** | **7.387.885** | **1,5538** | **5,7 s** | **117 MB** |
| VisionC `-3` | 7.254.945 | 1,5258 | 9,8 s | 310 MB |
| JARVIS3 -l 33 | 7.228.868 | 1,5203 | 144 s | 1.294 MB |
| JARVIS3 -l 36 (en iyi seviyesi) | 7.208.796 | 1,5161 | 432 s | 5.338 MB |
| VisionC `-4` | 7.144.494 | 1,5026 | 126 s | 621 MB |
| **VisionC `-5`** | **7.133.955** | **1,5004** | **197 s** | **749 MB** |

- **`-2` ↔ JARVIS3 -l 26:** `-2`'nin dosyası %0,5 küçük; ~7 kat hızlı, ~34 kat az bellek. -l 16'dan %5,0 küçük, yaklaşık yarı
  sürede.
- **`-3` ↔ JARVIS3 -l 33:** `-3`'ün dosyası %0,36 büyük; ~15 kat hızlı, ~4 kat az bellek.
- **`-4` / `-5` ↔ JARVIS3 -l 36:** `-4` %0,89 küçük, ~3,4 kat hızlı, ~9 kat az bellek; `-5` %1,04 küçük, ~2,2 kat hızlı, ~7 kat
  az bellek.
- Öteki araçlar (bit/baz, sıkıştırma süresi, birer koşu): GeCo3 -l 8 1,5806 (83 s); NAF --level 22 1,7755 (20 s); zstd -19
  1,7752 (45 s); xz -9e 1,7757 (66 s); bzip2 -9 2,0590 (2,4 s). `-0` ve `-1`'in belleği seviye tablosundan (kıyas betiğinin
  ölçümü bu kadar küçük değerlerde kendi ~90 MB'lık tabanını gösteriyor).
- Ham satırlar, yavaş koşular dahil: `results/comparison.csv` (23 Aralık 2026 satırları).

### Başka veriler

VisionC `-5` ile, her veride denenen JARVIS3 seviyelerinin en iyisi yan yana. VisionC'nin bütün dosyaları açılıp özgün diziyle
karşılaştırıldı. İlk beşi asıl geliştirme verileri; ötekilerin bir bölümü de tohum desenleri seçilirken kullanıldı:

| Veri | Baz | VisionC `-5` (bayt) | bit/baz | JARVIS3 (bayt) | bit/baz | Fark |
|---|---|---|---|---|---|---|
| E. coli | 4.638.690 | **1.046.481** | 1,8048 | 1.085.264 (-l 36) | 1,8717 | −%3,57 |
| İnsan chr20, 8 M baz | 8.000.000 | **1.515.755** | 1,5158 | 1.529.466 (-l 36) | 1,5295 | −%0,90 |
| İnsan chr21, 5 M baz | 5.000.000 | **749.329** | 1,1989 | 758.979 (-l 36) | 1,2144 | −%1,27 |
| İnsan chr21, 1 M baz | 1.000.000 | **215.081** | 1,7206 | 215.907 (-l 33) | 1,7273 | −%0,38 |
| Güve mitokondrisi | 15.354 | **3.192** | 1,6631 | 3.279 (-l 26) | 1,7085 | −%2,65 |
| *Bacteroides fragilis* | 5.248.938 | **1.205.626** | 1,8375 | 1.263.933 (-l 20) | 1,9264 | −%4,61 |
| *Haemophilus influenzae* | 1.890.469 | **416.128** | 1,7610 | 438.686 (-l 24) | 1,8564 | −%5,14 |
| *Candidatus* Portiera (iç ortakyaşar) | 358.242 | **76.870** | 1,7166 | 80.491 (-l 20) | 1,7975 | −%4,50 |
| Plazmit pUTI89 | 114.230 | **26.665** | 1,8675 | 27.350 (-l 20) | 1,9154 | −%2,50 |
| SARS-CoV-2 | 29.829 | **7.131** | 1,9125 | 7.275 (-l 16) | 1,9511 | −%1,98 |
| Maya kromozom I | 230.218 | **51.596** | 1,7929 | 52.562 (-l 16) | 1,8265 | −%1,84 |
| Kivi kromozom 1 (bitki) | 6.999.598 | **1.360.729** | 1,5552 | 1.376.879 (-l 36) | 1,5737 | −%1,17 |
| İnsan kromozom 22 (GRCh38) | 37.237.030 | **6.774.428** | 1,4554 | 6.838.176 (-l 36) | 1,4691 | −%0,93 |
| Fare kromozom 19 | 58.220.004 | **11.643.265** | 1,5999 | 11.745.341 (-l 36) | 1,6139 | −%0,87 |

- **Fare kromozom 19, öteki seviyeler:** `-2` 12.013.041 bayt, JARVIS3 -l 16'dan (12.530.076) %4,1 küçük; `-4` 11.668.830 bayt,
  JARVIS3 -l 36'dan %0,65 küçük.
- **Kodon modeli:** dosyayı bakterilerde %2,4–3,3 (küçük iç ortakyaşar genomunda %1,5), virüs ve plazmitte yaklaşık %1, mayada
  %0,4 küçültüyor; bitki ve insan kromozomunda etkisiz: kazanç gen yoğunluğuyla orantılı. Model
  kapatılarak ölçüldü (`DNACM_OZ=1023`); başlıktaki boy farkı sayılmadı.
- Denenen JARVIS3 seviyeleri: küçük genomlarda -l 12, 16, 20, 24; kivi ve insan kromozom 22'de ayrıca -l 26, 33, 36; farede -l 16
  ve 36; ilk beş veride -l 7, 16, 26, 33, 36. Veriler: nf-core/test-datasets ve Canterbury derlemi (sabit kayıtlar,
  `data/MANIFEST.md`).

**FASTA.** Fare kromozom 19'un FASTA dosyası (62.648.412 bayt; 3,2 M N, bazların %39'u küçük harf maskeli) `-2` ile 12.234.750
bayta iniyor ve bayt bayt geri açılıyor.

**FASTA ile bütün genom.** `-0`, bütün genomun 3,16 GB'lık FASTA dosyasını 11 saniyede 804.464.920 bayta paketliyor (2,065
bit/baz: 779 MB baz + 25 MB ham saklanan maske, N bölgeleri ve başlıklar), 13 saniyede bayt bayt geri açıyor.

Ham ölçümler `results/`'ta: VisionC `level_table_v018.txt`; JARVIS3 ve öteki araçlar `comparison.csv`, `t2t_kit_result.txt`,
`external_test_mm_chr19.txt` ve `v014_measurement.txt`.

## Derleme ve kullanım

```
gcc -O3 -march=native -o visionc src/visionc.c
```

clang da olur. `-march=native` yalnız hız içindir; çıktı dosyası derleme seçeneklerinden etkilenmez. 0.19'dan beri ana model
(`-4`, `-5`), derleme açıyorsa AVX2 kullanır (64 bit x86, gcc ya da clang; `-march=native` ya da `-mavx2`); açmıyorsa düz C
ile koşar ve aynı dosyaları yazar. Linux x86-64'te, ayrıca
ARM64, büyük-endian s390x ve 32 bit x86/ARM için çapraz derlenip öykünücüde sınandı. Windows'ta WSL ile çalışır; Windows'un kendi
derleyicileriyle ve macOS'ta sınanmadı.

```
visionc c [seçenekler] girdi cikti.vc     sıkıştır
visionc d cikti.vc geri                   aç (özet tutmazsa hata verir ve dosya yazmaz)
```

| Seçenek | Anlamı |
|---|---|
| `-0` … `-5` | Hız/oran seviyesi, varsayılan `-2`. `-0` desen aramadan 2 bit/baz, disk hızında (N, maske, başlıklar korunur); `-1` hızlı çekirdek, yalnız bağlam modelleri; `-2` varsayılan: hızlı çekirdek + tekrar işaretçileri; `-3` güçlü hızlı çekirdek (daha çok tekrar adayı, ikinci karıştırıcı, olasılık düzeltmesi; kodlayan dizide kodon modeli); `-4` ana model, kodon modeli dahil; `-5` en iyi oran. Süre ve bellek: [ölçümler](#kendi-makinemizde-ölçümler). |
| `-M bütçe` | Bellek bütçesi (`13.7G`, `14000M` ya da bayt; G ve M ikili birimlerdir: 1G = 2^30 bayt). Tablo boyları bütçeye sığacak en büyük değerlere çıkarılır; bütçe dizinin kendisini ve bütün tabloları kapsar. Verilmezse tablolar dizi boyuna göre seçilir; 268 M bazdan büyük dizide tablolar için baz başına ~0,75 bayt ayrılır (`-5`'te bütçe baz başına ~4,4 bayt, 2^31 bazdan uzun dizide ayrıca doğrudan tohum dizini: bütün insan genomunda gerçek bellek ~11,3 GiB; makinede bu kadar bellek yoksa `-M` ile küçültün, o zaman tohum dizini büyütülmez). `-1` ve `-2`'de tablolar sabittir; bütçe yetmezse hata verir. |
| `-q` | Sessiz: yalnız tek satır sonuç (`SONUC ...`). |
| `-H` / `-K` / `-T` | Bağlam tabloları / k=20 dizini / eşleşme tablosu bit sayısı (varsayılan: dizi boyuna göre, en çok 22). |

Sınırlar: girdi en fazla ~4,29 GB. Dizinin tamamı bellekte 2 bit/baz tutulur: baz başına ~0,25 bayt, üstüne seviyenin tabloları
(bütün insan genomu: `-0` 0,7 GiB, `-1` 0,8 GiB, `-2` 0,8 GiB, `-3` 1,0 GiB, `-4` 2,9 GiB; `-5` 0.18 ile 11,3 GiB, o günden beri
yeniden ölçülmedi).

## Nasıl çalışır

Bit düzeyinde bağlam karıştırma (context mixing). Her baz iki ikili karara bölünür; her karar için olasılık şu kaynaklardan
gelir:

- 1'den 24'e 12 bağlam derecesi (karma tablolarda sayaçlar),
- uzun tekrarları izleyen işaretçi kümeleri: ileri ve ters tümleyen yönde, k=12 ve k=20 tohum dizinleriyle bulunur, küçük
  ekleme/silmelerde yeniden hizalanır,
- hızlı uyarlanan yerel bileşim modelleri.

Bu tahminler üç karıştırıcıda birleşir. Karıştırıcılar ağırlık kümesini "rejime" göre seçer: modelin yakın geçmişteki hata
düzeyi, yerel GC oranı, eşleşme durumu. Sonra üç aşamalı bir olasılık düzeltmesinden (SSE) geçer ve 32 bit aritmetik
kodlayıcıyla yazılır. Küçük bir düzeltme tablosu, tekrar kümesinin en olası bazına, ona ne kadar güvendiğine ve son iki baza
göre gerçekte hangi bazın geldiğini öğrenir; karıştırıcılara iki ek girdi verir. Kodda ayrıca küçük bir düzeltici sinir ağı var
(`DNACM_NN=1`); yayımlanan seviyelerde kapalı.

**Doğrulamalı aday ve aralıklı tohum (`-4` ve `-5`).** Tohum eşleşmesiyle bulunan bir tekrar adayı, işaretçi kümesine
girmeden önce son 32 bazda şimdiki konumla karşılaştırılır (paketli 2 bit, tek popcount; ters zincir dahil). Yeterince
benzemeyen aday atılır (eşik dizi boyundan: 16–20 eşleşme); kabul edilenin isabet sayacı ve ilk ağırlığı bu benzerlikten
başlar; küme doluysa aday en zayıf işaretçinin yerine girer. 12 bazlık tohumun anahtarı da bitişik 12 baz yerine 16–17 bazlık
bir pencereden desenle seçilen 12 baz: mutasyonla bozulmuş kopyalar daha erken bulunur. Kodlama yoğun dizide (bakteri, virüs)
desen kodonun üçüncü konumunu atlar; desen dizinin kodon dönemselliğinden seçilir ve başlığa yazılır. İkisi birlikte dosyayı
küçültüp süreyi kısaltıyor (gereksiz adaylar elendiği için). 2^20 bazdan kısa dizide etkisiz olduğu için orada kapalı. Aynı
fikir `-2`'de de denendi (bütün genomda −%0,80) ama sıkıştırmayı %25 yavaşlattığı için varsayılan seviyede kapalı
(`DNACM_HSP` ile denenebilir); `-3` kullanıyor.

**Kodon modeli.** Protein kodlayan dizide bir bazın istatistiği kodondaki konumuna ve genin hangi zincirde olduğuna bağlıdır.
Model yedi hipotezi yarıştırır (üç okuma çerçevesi × iki zincir + "kodlamıyor"): her hipotez için son bazların o hipotezle ne
kadar ucuza kodlanacağını izler, en ucuzunu o bazın sınıfı sayar. Sınıfa ve son 2, 3, 5 baza bağlı küçük tablolar
karıştırıcılara üç girdi verir. Her güncelleme karşı zincirin sınıfına ters tümleyen olarak da yazılır; böylece bir zincirdeki
genlerden öğrenilen, öteki zincirdeki genleri de tahmin eder. Gen sınırları ya da çerçeve dosyaya yazılmaz: açıcı aynı izlemeyi
kendisi yapar. Kodlamayan dizide girdiler etkisiz kalır.

**Büyük diziler.** Tekrar işaretçilerinin adayları iki tohum dizininden gelir: 12 bazlık tohumlar (her birinin son 16 konumu)
ve uzun tekrarlar için 20 bazlık tohumlar. `-M` ile verilen bütçe (verilmezse 268 M bazdan büyük dizide baz başına ~0,75 bayt)
bağlam tablolarına ve uzun tekrar dizinine dağıtılır; `-M` 12 bazlık dizini büyütmez. `-5`, `-M` verilmezse 2^31 bazdan uzun
dizide 12 bazlık tohumları karma yerine doğrudan bir dizinde (2^24 kova) tutar (+0,75 GiB; bütün genomun ilk 492 M bazında
%0,23 kazanç). Dizin boyları deney için `DNACM_RK` ve `DNACM_R1B` ile elle seçilebilir ve başlığa yazılır.

**Hızlı çekirdek (`-1`, `-2`).** Ana modelden ayrı, yalın bir model. `-1` üç bağlam derecesi (kromozom boyunda 1, 6 ve 11; yuva
başına 8 bayt) ve küçük bir karıştırıcı; karıştırıcı ağırlıklarını bağlamın kaç kez görüldüğüne göre seçer. `-2` dört bağlam
derecesi (1, 4, 8, 11) kullanır ve tekrar işaretçileri ekler: her 12 bazlık tohumun son konumu bir dizinde tutulur, aday son 32
bazın bit maskesiyle doğrulanır, ileri ve ters tümleyen yönde en çok altı işaretçi izlenir. Her işaretçinin güvenilirliği, son
isabet/ıska geçmişiyle seçilen uyarlanır bir tablodan okunur. Ayrıca küçük bir düzeltme tablosu, en iyi işaretçinin tahmin
ettiği baza ve son iki baza göre gerçekte hangi bazın geldiğini öğrenir (ıraksamış tekrarlardaki tipik değişimleri yakalar).

**Güçlü hızlı çekirdek (`-3`).** `-3`, `-2`'nin bağlam modellerini korur ve tekrar tarafını güçlendirir. Dizinin her
gözü tohumunun son dört konumunu tutar; tohum aralıklıdır (ana modeldeki kodon dönemselliği kuralıyla seçilir), böylece en çok
sekiz işaretçi izlenir. Hizasını kaybeden işaretçi ±1 ve ±2 kaydırılmış hizaları dener (küçük eklemeler ve silmeler). Ağırlık
kümesini son baza ve yakın geçmişteki hata düzeyine göre seçen ikinci bir karıştırıcı birincisiyle ortalanır; iki uyarlanır
olasılık düzeltme tablosu (son altı baza ve en iyi işaretçinin durumuna göre) sonucu düzeltir. Kodlama yoğun dizide ve 2^24
bazdan kısa dizide ana modelin kodon modeli eklenir. Bütün insan genomunda `-3`, `-2`'den %3,07 küçük; süresi 2,1 kat, belleği
1,7 GiB.

`-0`…`-5` seviyelerinin böyle kalması amaçlanıyor; üst seviyeler ileride eklenebilir.

Bütün hesaplar sabit noktalıdır; log2, 2^x, bölme ve sıkıştırma eğrileri tamsayı algoritmalarıyla kurulmuş tablolardır. Bu
yüzden sonuç her yerde aynıdır. Dosya biçiminin ve modelin tam tanımı: `src/FORMAT.md` ve `src/visionc.c`.

## Doğrulama

- **Taşınabilirlik matrisi** (`src/test/portability.sh`): 13 derleme/mimari varyantı × 192 dosya; sıkıştırılmış dosyalar
  bayt bayt aynı ve hepsi doğru açılıyor. Ayrıca 2^20 bazdan uzun verilerde varsayılan yol (doğrulamalı aday ve desen seçimi)
  derleyici ve mimari varyantları arasında aynı dosyayı veriyor. Varyantlardan biri AVX2 yolunu temizleyicilerle koşar; bu
  yol düz C yoluyla aynı dosyaları yazıyor. 0.21'in dosyaları 0.18'inkilerle aynı; tek fark 2^28 bazdan uzun dizide `-4`.
  Son sonuç: `results/portability_v021.txt`.
- **Seviye tablosu** (`kit_levels/`): 32 veri × 6 seviye; her ölçüm açılıp özgün diziyle karşılaştırıldı.
- **Bozuk ve rastgele girdi testi** (`src/test/fuzz.py`): UBSan + ASan derlemesiyle rastgele FASTA/ikili dosyalar, rastgele
  seçenekler ve bozulmuş .vc dosyaları; hata 0.

## Bütün genom rekoru: sinir ağıyla VisionC

VisionC'nin modelini taban alan ayrı bir araç, 9,9 milyon parametreli bir karıştırıcı ağla T2T-CHM13'ü **522.075.864 bayta**
(1,3398 bit/baz, ağırlıklar dahil) sıkıştırdı: JARVIS3'ün HumanGenome tablosundaki en iyi sonucundan %2,99, VisionC `-5`'ten
%2,0 küçük. Açma ayrı bir makinede doğrulandı (fark 0; 8 çekirdekte 47,8 saat). Ayrıntılar ve dosyalar: `rekor/README.md`.

## Depo düzeni

| Yol | İçerik |
|---|---|
| `src/visionc.c` | Programın tamamı |
| `src/FORMAT.md` | Dosya biçimi (VSC7) |
| `src/test/` | Taşınabilirlik matrisi, bozuk girdi testi, test girdisi üreteci |
| `src/compare.py`, `src/pareto.py`, `src/install_jarvis3.sh` | Başka araçlarla karşılaştırma, Pareto sayfası, JARVIS3'ü sabit sürümüyle kurma |
| `src/download_data.sh`, `src/download_extra_data.sh`, `src/prep.py` | Verileri sabit sürümleriyle indirip hazırlar (ek: sinek genomu, DNAcorpus) |
| `src/t2t_profile.py` | T2T kitinin bölge bölge kayıtlarından kromozom başına karşılaştırma |
| `kit_t2t/` | Bütün insan genomunda JARVIS3 ile aynı bellek bütçesinde karşılaştırma kiti (Windows + WSL2; kendi içinde VisionC'nin daha eski bir kopyası var) |
| `kit_levels/` | Seviye tablosu kiti (Windows + WSL2): bütün seviyeler, bütün veriler ve bütün insan genomu |
| `results/` | Ham ölçümler: seviye tablosu, karşılaştırmalar, bütün genom, taşınabilirlik matrisi |
| `rekor/` | Bütün genom rekoru: VisionC + sinir ağı (ağırlıklar, açıcı kaynağı, sha256; sıkıştırılmış dosya GitHub sürüm ekinde) |
| `data/MANIFEST.md` | Veri setlerinin kaynakları ve özetleri (veriler depoda yok) |

## Teşekkür

VisionC sıfırdan yazıldı, ama boşlukta doğmadı. JARVIS2, JARVIS3 ve GeCo3 (cobilab, Aveiro Üniversitesi), cmix ve paq ailesi,
NAF, zstd ve xz gibi açık kaynak sıkıştırıcıların yayımlanmış yöntemleri ve kodları incelendi. Nerede kazandıkları ve nerede
darboğaza girdikleri ölçüldü; çıkan dersler VisionC'nin tasarımına yansıdı. Karşılaştırmaların ölçütü olan HumanGenome tablosu
da cobilab'ın emeği.

## Lisans

MIT. Bkz. `LICENSE`.
