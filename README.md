# VisionC

**English** · [Türkçe](#visionc-türkçe)

> **Note (22 December 2026):** part of the 0.17 whole-genome measurement (levels `-4` … `-0`) is still running. Rows marked
> "measuring" show the earlier 0.15.2/0.16 numbers for now and will be updated soon.

[Measurements](#measurements-on-our-machine) · [Comparison](#comparison-with-other-tools) · [Build and usage](#build-and-usage) · [How it works](#how-it-works) · [Verification](#verification) · [Whole-genome record](#whole-genome-record-visionc-with-a-neural-network)

A lossless DNA compressor. One C file, no dependencies, no floating point.

- Compresses FASTA files (multi-record, soft-masked lowercase, N/IUPAC letters, CRLF line endings) and plain sequences so
  that they come back **byte for byte**. Files that are not DNA (protein, text, binary) go through a general text model.
- The core is integer-only: in 12 compiler/processor variants (gcc and clang, -O0…-O3, -ffast-math; x86-64, ARM64,
  big-endian s390x, 32-bit x86 and ARM) the same input gives a **byte-identical file**. A file compressed on one machine
  opens on another.
- Six levels, from `-0` (2 bits per base without pattern search, at disk speed) to `-5` (best ratio). The default `-2`
  brings the whole human genome to 1.458 bits/base in about 6 minutes with 1.5 GiB of memory; `-5` reaches 1.367 bits/base with
  11.3 GiB: 1.22% smaller than JARVIS3's file on the same machine, in 337 minutes instead of 413.
- Recognizes protein-coding sequence (codon model): it tracks the reading frame and the strand. Bacterial genomes shrink by
  2.4–3.3%; no effect on human DNA.
- Version: **0.17**.

## Measurements on our machine

All measurements on one machine: an HP Victus laptop, AMD Ryzen 7 8845HS (8 cores, 16 threads), 32 GB RAM;
WSL2 on Windows (Ubuntu, 23 GB of memory given to WSL), gcc 15.2.0 (`-O3 -march=native`). VisionC runs on a single thread.
Every row: compress, decompress, compare byte for byte with the original; all identical. Kit in `kit_tablo/`, raw rows in
`sonuclar/seviye_tablosu_v017.csv`.

**Whole human genome** (T2T-CHM13 v2.0, 3,117,292,120 bases):

| Level | Bytes | bits/base | Compression | Decompression | Peak memory |
|---|---|---|---|---|---|
| `-0` (2 bits, no pattern search) ¹ | 779,323,069 | 2.0000 | 11 s | 10 s | 0.7 GiB |
| `-1` ¹ | 636,067,490 | 1.6324 | 2.4 min | 2.7 min | 0.8 GiB |
| **`-2` (default)** ¹ | **568,136,179** | **1.4580** | **6.4 min** | **6.9 min** | **1.5 GiB** |
| `-3` (measuring) ² | 557,333,579 | 1.4303 | 86 min | 82 min | 3.3 GiB |
| `-4` (measuring) ² | 548,239,825 | 1.4070 | 183 min | 195 min | 3.5 GiB |
| **`-5`** | **532,563,940** | **1.3667** | **336.6 min** | **336.0 min** | **11.3 GiB** |

The `-5` row is 0.17, measured with nothing else running on the machine. ¹ 0.17 writes the same files as 0.16 and 0.15.2
at these levels; the numbers are the 0.15.2 measurement (a browser was open on the machine), the 0.17 run is in progress.
² 0.16 numbers (0.15.2 measurement); 0.17 is being measured now (on the other datasets it is 0.4–0.5% smaller at these
levels, see below). This table will be updated soon.

**Ratio per level on other data** (bits/base; file sizes do not depend on the machine):

| Level | SARS-CoV-2 (30 K bases) | E. coli (4.6 M) | Human chr21 (38 M) | Mouse chr19 (58 M) | Fly genome (143 M) |
|---|---|---|---|---|---|
| `-0` | 2.0091 | 2.0001 | 2.0000 | 2.0000 | 2.0000 |
| `-1` | 1.9409 | 1.9343 | 1.7373 | 1.7816 | 1.8000 |
| `-2` | 1.9356 | 1.8888 | 1.5538 | 1.6507 | 1.5986 |
| `-3` | 1.9329 | 1.8074 | 1.5179 | 1.6205 | 1.5895 |
| `-4` | 1.9323 | 1.8057 | 1.5026 | 1.6034 | 1.5699 |
| `-5` | 1.9125 | 1.8048 | 1.5004 | 1.5999 | 1.5682 |

Time and memory on chromosome 21 (compression / decompression / peak memory): `-0` 0.1 s / 0.1 s / 11 MB · `-1` 2.0 s /
2.2 s / 42 MB · `-2` 4.7 s / 5.0 s / 116 MB · `-3` 52 s / 54 s / 161 MB · `-4` 105 s / 122 s / 621 MB · `-5` 175 s / 168 s /
749 MB. Decompression takes about as long as compression.

The table covers 32 datasets: our own set, the 17 sequences of DNAcorpus, the fly genome and the whole human genome. It was
measured side by side with 0.16 on the same machine over the same days. At no level and on no dataset is a 0.17 file larger
than the 0.16 one; `-0`, `-1`, `-2` and sequences shorter than 2^20 bases are byte-identical. Median over the 23 datasets
longer than 1 M bases: file `-3` −0.52%, `-4` −0.41%, `-5` −0.41% (whole genome `-5` −1.83%); compression time −4.5%, −1.2%,
−10.3% respectively; memory unchanged. Times vary from dataset to dataset (single measurements). The older table (0.15.2):
`sonuclar/seviye_tablosu_v0152.txt`.

**Which level?**
- **Very small files** (≲120 KB: viruses, mitochondria, phages, plasmids): the levels are within 1.3–3.9% of each other;
  all take under a second; `-5` gives the smallest file.
- **Bacteria and archaea** (genomes longer than 1 M bases): `-3` (codon model) is 3.8–4.7% smaller than `-2`, in a few
  seconds. `-4` adds only 0.05–0.24%, `-5` less than 0.1% on top of that.
- **Eukaryotic chromosomes and genomes:** `-2` is clearly smaller than `-1` (7.7–10.6% in human, ~2.5× the time). `-3` takes
  human another 2.2–2.4% down but needs ~11× the time; `-4` another 1.0–1.8% (~2× the time); `-5` adds 0.1–0.5% on
  chromosomes (~1.6× the time); on the whole genome `-5` has the largest lead (0.17 numbers for `-4` are being measured).
- **Why `-2` is the default:** within minutes and with little memory, a file 8–11% smaller than `-1`; going from `-2` to `-3`
  costs more than ten times the time (two separate cores: the fast core and the main model).
- **Memory (`-M`):** at chromosome size the default tables are close to saturation: on chromosome 21, `-M 4G` makes `-3`
  0.26% and `-4` 0.05% smaller while using 5–19× the memory (0.15.2 measurement). On sequences longer than 268 M bases a
  budget is set automatically ([Build and usage](#build-and-usage)).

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
| VisionC `-2` | 568,136,179 | 1.4580 | 6.4 min | 1.5 GiB |
| VisionC `-3` (0.16; 0.17 being measured) | 557,333,579 | 1.4303 | 86 min | 3.3 GiB |
| VisionC `-4` (0.16; 0.17 being measured) | 548,239,825 | 1.4070 | 183 min | 3.5 GiB |
| JARVIS3 (Run56 setting; published 539,129,963 bytes) | 539,137,262 | 1.3836 | 413 min | 13.8 GiB |
| **VisionC `-5`** | **532,563,940** | **1.3667** | **337 min** | **11.3 GiB** |

- **Closest level, `-5`:** in time and memory JARVIS3 sits between `-4` and `-5`. The `-5` file is 1.22% smaller than
  JARVIS3's, compression takes 18% less time and 18% less memory. It is 1.04% smaller than the best entry in the HumanGenome
  table (538,155,679 bytes).
- **Fast end:** the `-2` file is 5.4% larger than JARVIS3's, in ~1/65 of the time and with a ninth of the memory.
- JARVIS3 was measured on a different day with a browser open, so its times are approximate. Byte counts do not depend on
  the machine.
- The `-5` of 0.16 gave 542,468,480 bytes (10.5 GiB, 358 min). The gain of 0.17 comes from how repeat candidates are chosen
  ([How it works](#how-it-works)). The difference to JARVIS3 is spread evenly over the chromosomes (0.13 measurement,
  `sonuclar/t2t_kit_sonuc.txt`).

### Chromosome 21, all tools in the same run

Human chromosome 21 (38 M bases). All tools were measured on the same machine in the same run: a 2-core virtual machine with
nothing else running, 15 December 2026. VisionC's file sizes are those of 0.17 (from the level table; byte counts do not
depend on the machine); time and memory are those of 0.16 in that run: in 0.17 memory is the same, and on the laptop `-3`
takes the same time, `-4` 16% and `-5` 10% less. Rows are sorted by file size so that the closest levels sit next to each
other; the VisionC rows were decompressed and compared with the original:

| Tool and level | Bytes | bits/base | Compression | Memory |
|---|---|---|---|---|
| VisionC `-0` (2 bits, no pattern search) | 9,509,679 | 2.0000 | 0.1 s | 11 MB |
| VisionC `-1` | 8,260,447 | 1.7373 | 2.4 s | 42 MB |
| JARVIS3 -l 16 | 7,776,574 | 1.6355 | 12.1 s | 206 MB |
| JARVIS3 -l 26 | 7,425,925 | 1.5618 | 43.6 s | 3,960 MB |
| **VisionC `-2` (default)** | **7,387,885** | **1.5538** | **6.3 s** | **117 MB** |
| JARVIS3 -l 33 | 7,228,868 | 1.5203 | 155 s | 1,294 MB |
| VisionC `-3` | 7,217,345 | 1.5179 | 69 s | 162 MB |
| JARVIS3 -l 36 (its best level) | 7,208,796 | 1.5161 | 456 s | 5,338 MB |
| VisionC `-4` | 7,144,494 | 1.5026 | 161 s | 621 MB |
| **VisionC `-5`** | **7,133,955** | **1.5004** | **258 s** | **749 MB** |

- **`-2` ↔ JARVIS3 -l 26:** the `-2` file is 0.5% smaller; ~7× faster, ~34× less memory. 5.0% smaller than -l 16.
- **`-3` ↔ JARVIS3 -l 33:** the `-3` file is 0.16% smaller; ~2× faster, ~8× less memory.
- **`-4` / `-5` ↔ JARVIS3 -l 36:** `-4` is 0.89% and `-5` 1.04% smaller; `-5` is ~1.8× faster with ~7× less memory.
- Other tools in the same run (bits/base, compression time): GeCo3 -l 8 1.5806 (92 s); NAF --level 22 1.7755 (32 s); zstd
  -19 1.7752 (57 s); xz -9e 1.7757 (66 s); bzip2 -9 2.0590 (3.1 s). The memory of `-0` and `-1` comes from the level table
  (at such small values the comparison script shows its own ~89 MB baseline). Times vary by ±10% from run to run.
- Raw rows: `sonuclar/kiyas.csv` (with the level names of that run: today's `-4` is `-5` there, `-5` is `-6`); Pareto page:
  `sonuclar/pareto.html`.

### Special comparisons

**Development data** (VisionC `-5`; the JARVIS3 column is its best level we measured; on sequences shorter than 2^20 bases
0.16 and 0.17 give the same file):

| Data | VisionC 0.16 bits/base | VisionC 0.17 bits/base | JARVIS3 bits/base |
|---|---|---|---|
| Human chr20, 8 M bases | 1.5215 | 1.5158 | 1.5295 |
| Human chr21, 5 M bases | 1.2059 | 1.1989 | 1.2144 |
| Human chr21, 1 M bases | 1.7206 | 1.7206 | 1.7273 |
| E. coli (4.6 M bases) | 1.8122 | 1.8048 | 1.8717 |
| Moth mitochondrion (15 KB) | 1.6632 | 1.6632 | 1.7085 |

**Codon model (0.14), on data never used in development.** On E. coli the file shrank by 2.7% from 0.13 (1,080,385 →
1,050,776 bytes). Single measurements (`-5`, the same file from 0.14 to 0.16; "no codon" is the same program with the codon
model off; the JARVIS3 column is the best of the levels tried: -l 12, 16, 20, 24 on small genomes, plus -l 26, 33, 36 on kiwi
and human chromosomes):

| Data | Bases | No codon (bytes) | VisionC -5 (bytes, bits/base) | Difference | JARVIS3 (bytes) |
|---|---|---|---|---|---|
| *Bacteroides fragilis* | 5,248,938 | 1,241,930 | **1,212,076** (1.8474) | −2.40% | 1,263,933 |
| *Haemophilus influenzae* | 1,890,469 | 430,570 | **416,433** (1.7622) | −3.28% | 438,686 |
| *Candidatus* Portiera (endosymbiont) | 358,242 | 78,052 | **76,870** (1.7166) | −1.51% | 80,491 |
| Plasmid pUTI89 | 114,230 | 26,931 | **26,665** (1.8675) | −0.99% | 27,350 |
| SARS-CoV-2 | 29,829 | 7,192 | **7,131** (1.9125) | −0.85% | 7,275 |
| Yeast chromosome I | 230,218 | 51,818 | **51,596** (1.7929) | −0.43% | 52,562 |
| Kiwi chromosome 1 (plant) | 6,999,598 | 1,371,329 | 1,371,398 (1.5674) | +0.005% | 1,376,879 |
| Human chromosome 22 (GRCh38) | 37,237,030 | 6,826,049 | 6,825,982 (1.4665) | −0.001% | 6,838,176 |

The gain follows gene density: 2.4–3.3% in bacteria, about 1% in the virus and the plasmid, 0.4% in yeast; zero in the plant
and human chromosomes. All decompressed and compared with the original. Data: nf-core/test-datasets (pinned commit); raw rows
`sonuclar/v014_olcum.txt`. In 0.17 the `-5` file of the four datasets longer than 2^20 bases shrank further (independently of
the codon model): *B. fragilis* 1,205,626, *H. influenzae* 416,128, kiwi 1,360,729, human chr22 6,774,428 bytes.

**External test (mouse chr19, 58 M bases).** Never used during development; measured once with VisionC 0.10.1 (level names
are that release's: -7 corresponds to today's -5, -9 was that release's largest setting and no longer exists; the -1 of
0.10.1 was a light setting removed later):

| Tool and level | Bytes | bits/base | Compression | Decompression | Memory | Round trip |
|---|---|---|---|---|---|---|
| VisionC -0 (2 bits) | 14,555,037 | 2.0000 | 0.2 s | 0.3 s | 58 MB | OK |
| VisionC 0.10.1 -1 | 12,331,686 | 1.6945 | 67 s | 70 s | 183 MB | OK |
| JARVIS3 -l 16 | 12,530,076 | 1.7218 | 40 s | — | 210 MB | — |
| **VisionC -7 (that release's default; today's -5)** | 11,734,030 | 1.6124 | 508 s | 454 s | 801 MB | OK |
| VisionC -9 | 11,719,722 | 1.6104 | 863 s | 854 s | 2,257 MB | OK |
| JARVIS3 -l 36 (its best level) | 11,745,341 | 1.6139 | 749 s | — | 5,417 MB | — |

The FASTA file of the same chromosome (62,648,412 bytes; 3.2 M N, 39% of the bases soft-masked) goes down to 11,955,739 bytes
with VisionC 0.10.1 -7 and comes back byte for byte. The VisionC times were measured on a 2-core machine with another run
beside it (approximate); JARVIS3 -l 36 ran alone. The same data in the level table (0.17): `-2` 12,013,041 bytes (1.6507
bits/base; 4.1% smaller than JARVIS3 -l 16), `-4` 11,668,830 (1.6034; 0.65% smaller than JARVIS3 -l 36), `-5` 11,643,265
(1.5999; 0.87% smaller).

**Whole genome as FASTA.** `-0` packs the 3.16 GB FASTA file of the whole genome into 804,464,920 bytes in 11 seconds (2.065
bits/base: 779 MB of bases + 25 MB of mask, N runs and headers stored raw) and unpacks it byte for byte in 13 seconds.

Raw measurements: `sonuclar/` (`seviye_tablosu_v017.txt`, `kiyas.csv`, `pareto.html`, `dis_test_mm_chr19.txt`,
`t2t_ilk_olcum.txt`, `t2t_kit_sonuc.txt`, `seviye0_olcum.txt`, `seviye12_olcum.txt`, `v013_olcum.txt`, `v014_olcum.txt`).

## Build and usage

```
gcc -O3 -march=native -o visionc kod/visionc.c
```

clang works too. `-march=native` is only for speed; the output file does not depend on build options. Tested on Linux
x86-64, and cross-compiled and run under emulation for ARM64, big-endian s390x and 32-bit x86/ARM. Works on Windows through
WSL; not tested with native Windows compilers or on macOS.

```
visionc c [options] input output.vc     compress
visionc d output.vc restored            decompress (stops with an error and writes nothing if the checksum does not match)
```

| Option | Meaning |
|---|---|
| `-0` … `-5` | Speed/ratio level, default `-2`. `-0` 2 bits per base without pattern search, at disk speed (N, mask and headers kept); `-1` fast core, context models only; `-2` default: fast core + repeat pointers; `-3` light setting of the main model, codon model included; `-4` medium setting; `-5` best ratio. Time and memory: [measurements](#measurements-on-our-machine). |
| `-M budget` | Memory budget (`13.7G`, `14000M` or bytes; G and M are binary units: 1G = 2^30 bytes). Table sizes grow to the largest values that fit; the budget covers the sequence itself and all tables. If not given, tables are sized by sequence length; on sequences longer than 268 M bases ~0.75 bytes per base go to the tables (`-5`: a budget of ~4.4 bytes per base, plus a direct seed index on sequences longer than 2^31 bases: ~11.3 GiB of real memory on the whole human genome; if the machine has less, lower it with `-M`, and the seed index then stays at its normal size). In `-1` and `-2` the tables are fixed; an insufficient budget is an error. |
| `-q` | Quiet: a single result line (`SONUC ...`). |
| `-H` / `-K` / `-T` | Bits of the context tables / k=20 index / match table (default: by sequence length, at most 22). |

Limits: input up to ~4.29 GB. The whole sequence is kept in memory at 2 bits per base: ~0.25 bytes per base (`-0`, `-1`),
~0.5 bytes + tables in the main model and in `-2` (whole human genome: `-0` 0.7 GiB, `-2` 1.5 GiB, `-3` 3.3 GiB, `-4` 3.5 GiB,
`-5` 11.3 GiB).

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

**Verified candidates and spaced seeds (0.17, `-3`…`-5`).** Before a repeat candidate found through a seed match enters the
pointer set, its last 32 bases are compared with the current position (packed 2 bits, one popcount; reverse strand
included). A candidate that is not similar enough is dropped (threshold from the sequence length: 16–20 matches); an
accepted one starts its hit counter and initial weight from that similarity, and if the set is full it replaces the weakest
pointer. The key of the 12-base seed is no longer 12 adjacent bases but 12 bases picked by a pattern from a 16–17-base
window, so copies damaged by mutations are found earlier. In coding-dense sequence (bacteria, viruses) the pattern skips the
third codon position; the pattern is chosen from the sequence's codon periodicity and written to the header. Together they
make the file smaller and the run shorter (useless candidates are dropped). On sequences shorter than 2^20 bases they have
no effect, so they are off there (the file is identical to 0.16's). The same idea was tried in `-2` (−0.80% on the whole
genome), but it slowed compression by 25%, so it is off at the default level (it can be tried with `DNACM_HSP`).

**Codon model.** In protein-coding sequence the statistics of a base depend on its position in the codon and on the strand
the gene is on. The model races seven hypotheses (three reading frames × two strands + "non-coding"): for each it tracks how
cheaply the last bases would have been coded under it, and takes the cheapest as the class of the base. Small tables keyed
by the class and the last 2, 3 and 5 bases feed three inputs to the mixers. Every update is also written, reverse
complemented, to the class of the opposite strand, so what is learned from genes on one strand also predicts genes on the
other. Gene boundaries and frames are not stored: the decoder does the same tracking itself. In non-coding sequence the
inputs have no effect.

**Large sequences.** Candidates for the repeat pointers come from two seed indexes: 12-base seeds (the last 16 positions of
each) and 20-base seeds for long repeats. The budget given with `-M` (if not given, ~0.75 bytes per base on sequences longer
than 268 M bases) is shared between the context tables and the long-repeat index; `-M` does not enlarge the 12-base index. In
0.17, `-5` without `-M` keeps the 12-base seeds in a direct index (2^24 buckets) instead of a hashed one on sequences longer
than 2^31 bases (+0.75 GiB; 0.23% gain on the first 492 M bases of the genome). In 0.14 a larger index with 13-base seeds was
tried: it gained on chromosomes 1 and 2 but not on the whole genome (a cumulative loss in the second half of the genome;
`sonuclar/v014_olcum.txt`); since then table and index rules are changed only after measuring the whole genome. Index sizes
can be set by hand for experiments with `DNACM_RK` and `DNACM_R1B` and are written to the header.

**Fast core (`-1`, `-2`).** A lean model separate from the main model. `-1` has three context orders (1, 6 and 11 at
chromosome size; 8 bytes per slot) and a small mixer that picks its weights by how often the context has been seen. `-2`
uses four context orders (1, 4, 8, 11) and adds repeat pointers: the last position of every 12-base seed is kept in an index,
a candidate is checked against the bit mask of the last 32 bases, and up to six pointers are followed in forward and
reverse-complement direction. The reliability of each pointer is read from an adaptive table chosen by its recent hit/miss
history. A small correction table also learns which base actually follows, given the base predicted by the best pointer and
the last two bases (it catches the typical changes in diverged repeats).

**Future levels.** 0.17 has six levels. An intermediate level between `-2` and `-3` is being worked on (between the two
separate cores the time jumps more than tenfold; no setting of today's models fills the gap). A boundary level that ignores
time (0.15 had a `-7` that tried several settings and kept the smallest) is off for now.

All arithmetic is fixed-point; log2, 2^x, division and the compression curves are tables built with integer algorithms.
That is why the result is the same everywhere. Full definition of the file format and the model: `kod/BICIM.md` (Turkish)
and `kod/visionc.c`.

## Verification

- **Portability matrix** (`kod/test/tasinabilirlik.sh`): 12 compiler/architecture variants × 159 files; the compressed files
  are byte-identical and all decompress correctly. In addition, on data longer than 2^20 bases the default path (verified
  candidates and pattern choice) gives the same file across compiler and architecture variants. Latest result:
  `sonuclar/tasinabilirlik_v017.txt`.
- **Level table** (`kit_tablo/`): 32 datasets × 6 levels, 0.16 and 0.17 side by side; all 187 measurements of 0.17 so far
  were decompressed and compared with the original (the whole-genome levels `-4` … `-0` are still running). The whole-genome files of 0.15.2 were byte-identical on two different machines.
- **Corrupt and random input test** (`kod/test/bulanik.py`): with a UBSan + ASan build, random FASTA/binary files, random
  options and corrupted .vc files; 0 errors.

## Whole-genome record: VisionC with a neural network

A separate tool built on VisionC's model compressed T2T-CHM13 to **522,075,864 bytes** (1.3398 bits/base, weights included)
with a 9.9-million-parameter mixing network: 2.99% smaller than JARVIS3's best entry in the HumanGenome table and 2.0% smaller
than VisionC 0.17 `-5`. Decompression was verified on a separate machine (0 differences; 47.8 hours on 8 cores). Details and
files: `rekor/README.md`.

## Repository layout

| Path | Contents |
|---|---|
| `kod/visionc.c` | The whole program |
| `kod/BICIM.md` | File format (VSC7) |
| `kod/test/` | Portability matrix, corrupt input test, test input generator |
| `kod/kiyas.py`, `kod/pareto.py`, `kod/jarvis3_kur.sh` | Comparison with other tools, Pareto page, installing JARVIS3 at a pinned version |
| `kod/veri_indir.sh`, `kod/veri_ek_indir.sh`, `kod/prep.py` | Download and prepare the data at pinned versions (extra: fly genome, DNAcorpus) |
| `kod/t2t_profil.py` | Per-chromosome comparison from the T2T kit's region logs |
| `kit_t2t/` | Kit for comparing with JARVIS3 on the whole human genome under the same memory budget (Windows + WSL2; with 0.14) |
| `kit_tablo/` | Level table kit (Windows + WSL2): all levels, all datasets and the whole human genome (its copy of the program is still 0.16 while the current measurement runs; it moves to 0.17 afterwards) |
| `sonuclar/` | Raw measurements, level tables, Pareto page, external test, T2T measurements, portability matrix |
| `rekor/` | Whole-genome record: VisionC + neural network (weights, decoder source, sha256; the compressed file is attached to the GitHub release) |
| `veri/MANIFEST.md` | Sources and summaries of the datasets (the data itself is not in the repository) |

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

> **Not (22 Aralık 2026):** 0.17'nin bütün genom ölçümünün bir kısmı (`-4` … `-0` seviyeleri) sürüyor. "Ölçülüyor" diye
> işaretli satırlarda şimdilik önceki 0.15.2/0.16 sayıları var; yakında güncellenecek.

[Ölçümler](#kendi-makinemizde-ölçümler) · [Karşılaştırma](#başka-araçlarla-karşılaştırma) · [Derleme ve kullanım](#derleme-ve-kullanım) · [Nasıl çalışır](#nasıl-çalışır) · [Doğrulama](#doğrulama) · [Bütün genom rekoru](#bütün-genom-rekoru-sinir-ağıyla-visionc)

Kayıpsız DNA sıkıştırıcı. Tek C dosyası, bağımlılık yok, kayan nokta yok.

- FASTA dosyalarını (çok kayıtlı, küçük harf maskeli, N/IUPAC harfli, CRLF satır sonlu) ve düz dizileri **bayt bayt**
  geri getirecek şekilde sıkıştırır. DNA olmayan dosyaları (protein, metin, ikili) genel bir metin modeliyle sıkıştırır.
- Çekirdek tamamen tamsayıdır: 12 derleyici/işlemci varyantında (gcc ve clang, -O0…-O3, -ffast-math; x86-64, ARM64,
  büyük-endian s390x, 32 bit x86 ve ARM) aynı girdi **bayt bayt aynı dosyayı** üretir. Bir makinede sıkıştırılan dosya
  başka bir makinede açılır.
- Altı seviye: `-0` (desen aramadan 2 bit, disk hızında) ile `-5` (en iyi oran) arası. Varsayılan `-2` bütün insan
  genomunu yaklaşık 6 dakikada ve 1,5 GiB bellekle 1,458 bit/baza indirir; `-5` 1,367 bit/baza, 11,3 GiB bellekle: JARVIS3'ün aynı
  makinedeki dosyasından %1,22 küçük, 413 yerine 337 dakikada.
- Protein kodlayan diziyi tanır (kodon modeli): okuma çerçevesini ve zinciri izler. Bakteri genomlarında dosya %2,4–3,3
  küçülür; insan DNA'sında etkisizdir.
- Sürüm: **0.17**.

## Kendi makinemizde ölçümler

Bütün ölçümler tek makinede: HP Victus dizüstü bilgisayar, AMD Ryzen 7 8845HS (8 çekirdek, 16 iş parçacığı),
32 GB RAM; Windows'ta WSL2 (Ubuntu, WSL'ye 23 GB bellek), gcc 15.2.0 (`-O3 -march=native`). VisionC tek iş parçacığıyla
çalışır. Her satır: sıkıştır, aç, özgün diziyle bayt bayt karşılaştır; hepsi aynı çıktı. Kit `kit_tablo/`, ham satırlar
`sonuclar/seviye_tablosu_v017.csv`.

**Bütün insan genomu** (T2T-CHM13 v2.0, 3.117.292.120 baz):

| Seviye | Bayt | bit/baz | Sıkıştırma | Açma | Tepe bellek |
|---|---|---|---|---|---|
| `-0` (2 bit, desen aramaz) ¹ | 779.323.069 | 2,0000 | 11 s | 10 s | 0,7 GiB |
| `-1` ¹ | 636.067.490 | 1,6324 | 2,4 dk | 2,7 dk | 0,8 GiB |
| **`-2` (varsayılan)** ¹ | **568.136.179** | **1,4580** | **6,4 dk** | **6,9 dk** | **1,5 GiB** |
| `-3` (ölçülüyor) ² | 557.333.579 | 1,4303 | 86 dk | 82 dk | 3,3 GiB |
| `-4` (ölçülüyor) ² | 548.239.825 | 1,4070 | 183 dk | 195 dk | 3,5 GiB |
| **`-5`** | **532.563.940** | **1,3667** | **336,6 dk** | **336,0 dk** | **11,3 GiB** |

`-5` satırı 0.17'nin, makinede başka iş yokken ölçüldü. ¹ Bu seviyelerde 0.17, 0.16 ve 0.15.2 ile aynı dosyayı yazar;
sayılar 0.15.2 ölçümü (makinede tarayıcı açıktı), 0.17 ölçümü sürüyor. ² 0.16'nın sayıları (0.15.2 ölçümü); 0.17 şu an
ölçülüyor (öteki verilerde bu seviyelerde %0,4–0,5 küçük, aşağıda). Tablo yakında güncellenecek.

**Seviye başına oran, başka verilerde** (bit/baz; dosya boyu makineden bağımsızdır):

| Seviye | SARS-CoV-2 (30 K baz) | E. coli (4,6 M) | İnsan chr21 (38 M) | Fare chr19 (58 M) | Sinek genomu (143 M) |
|---|---|---|---|---|---|
| `-0` | 2,0091 | 2,0001 | 2,0000 | 2,0000 | 2,0000 |
| `-1` | 1,9409 | 1,9343 | 1,7373 | 1,7816 | 1,8000 |
| `-2` | 1,9356 | 1,8888 | 1,5538 | 1,6507 | 1,5986 |
| `-3` | 1,9329 | 1,8074 | 1,5179 | 1,6205 | 1,5895 |
| `-4` | 1,9323 | 1,8057 | 1,5026 | 1,6034 | 1,5699 |
| `-5` | 1,9125 | 1,8048 | 1,5004 | 1,5999 | 1,5682 |

Kromozom 21'de süre ve bellek (sıkıştırma / açma / tepe bellek): `-0` 0,1 s / 0,1 s / 11 MB · `-1` 2,0 s / 2,2 s / 42 MB ·
`-2` 4,7 s / 5,0 s / 116 MB · `-3` 52 s / 54 s / 161 MB · `-4` 105 s / 122 s / 621 MB · `-5` 175 s / 168 s / 749 MB.
Açma süresi sıkıştırmayla aynı düzeydedir.

Tablo 32 veriyi kapsıyor: bizim veri setimiz, DNAcorpus'un 17 dizisi, sinek genomu ve bütün insan genomu. 0.16 ile aynı
makinede, aynı günlerde yan yana ölçüldü. 0.17'nin hiçbir veride ve seviyede dosyası 0.16'nınkinden büyük değil; `-0`,
`-1`, `-2` ve 2^20 bazdan kısa diziler bayt bayt aynı. 1 M bazdan uzun 23 verinin ortancası: dosya `-3` −%0,52, `-4` −%0,41,
`-5` −%0,41 (bütün genomda `-5` −%1,83); sıkıştırma süresi sırasıyla −%4,5, −%1,2, −%10,3; bellek aynı. Süre veriden veriye
oynuyor (tek ölçüm). Eski tablo (0.15.2): `sonuclar/seviye_tablosu_v0152.txt`.

**Hangi seviye?**
- **Çok küçük dosyalar** (≲120 KB: virüs, mitokondri, faj, plazmit): seviyeler arasındaki fark %1,3–3,9; hepsi bir saniyenin
  altında; en küçük dosyayı `-5` veriyor.
- **Bakteri ve arke** (1 M bazdan uzun genomlar): `-3` (kodon modeli) `-2`'den %3,8–4,7 küçük, birkaç saniyede. `-4` yalnız
  %0,05–0,24 ekliyor, `-5` onun üstüne %0,1'den az.
- **Ökaryot kromozomları ve genomları:** `-2`, `-1`'den belirgin biçimde küçük (insanda %7,7–10,6; süre ~2,5 kat). `-3` insanda
  %2,2–2,4 daha küçültüyor ama süre ~11 kat; `-4` bir %1,0–1,8 daha (süre ~2 kat); `-5` kromozomlarda %0,1–0,5 ekliyor (süre
  ~1,6 kat); bütün genomda `-5`'in farkı en büyük (`-4`'ün 0.17 sayıları ölçülüyor).
- **Neden varsayılan `-2`:** dakikalar içinde ve az bellekle `-1`'den %8–11 küçük dosya; `-2`'den `-3`'e geçiş süreyi on kattan
  fazla uzatıyor (iki ayrı çekirdek: hızlı çekirdek ve ana model).
- **Bellek (`-M`):** kromozom boyunda varsayılan tablolar doyuma yakın: kromozom 21'de `-M 4G`, `-3`'ü %0,26, `-4`'ü %0,05
  küçültüyor, belleği ise 5–19 kat artırıyor (0.15.2 ölçümü). 268 M bazdan büyük dizide bütçe kendiliğinden ayrılır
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
| VisionC `-2` | 568.136.179 | 1,4580 | 6,4 dk | 1,5 GiB |
| VisionC `-3` (0.16; 0.17 ölçülüyor) | 557.333.579 | 1,4303 | 86 dk | 3,3 GiB |
| VisionC `-4` (0.16; 0.17 ölçülüyor) | 548.239.825 | 1,4070 | 183 dk | 3,5 GiB |
| JARVIS3 (Run56 ayarı; yayımlanan 539.129.963 bayt) | 539.137.262 | 1,3836 | 413 dk | 13,8 GiB |
| **VisionC `-5`** | **532.563.940** | **1,3667** | **337 dk** | **11,3 GiB** |

- **En yakın seviye `-5`:** JARVIS3 süre ve bellekte `-4` ile `-5` arasında duruyor. `-5`'in dosyası JARVIS3'ünkünden %1,22
  küçük, sıkıştırması %18 kısa, belleği %18 az. HumanGenome tablosundaki en iyi sonuçtan (538.155.679 bayt) %1,04 küçük.
- **Hızlı uç:** `-2`'nin dosyası JARVIS3'ünkünden %5,4 büyük; buna karşılık ~65'te bir sürede ve dokuzda bir bellekle.
- JARVIS3 ayrı bir günde, makinede tarayıcı açıkken ölçüldü; süreleri yaklaşık. Bayt sayıları makineden bağımsızdır.
- 0.16'nın `-5`'i 542.468.480 bayttı (10,5 GiB, 358 dk). 0.17'nin kazancı tekrar adaylarının seçiminden geliyor
  ([Nasıl çalışır](#nasıl-çalışır)). Fark kromozomlara düzgün dağılıyor (0.13 ölçümü, `sonuclar/t2t_kit_sonuc.txt`).

### Kromozom 21, bütün araçlar aynı koşuda

İnsan kromozomu 21 (38 M baz). Bütün araçlar aynı makinede, aynı koşuda ölçüldü: 2 çekirdekli sanal makine, makinede başka iş
yokken, 15 Aralık 2026. VisionC'nin dosya boyları 0.17'nin (seviye tablosundan; bayt sayıları makineden bağımsız); süre ve
bellek o koşudaki 0.16'nın: 0.17'de bellek aynı; dizüstünde `-3` aynı sürede, `-4` %16, `-5` %10 kısa. Satırlar, en yakın
seviyeler yan yana gelecek biçimde dosya boyuna göre sıralı; VisionC satırları açılıp özgün diziyle karşılaştırıldı:

| Araç ve seviye | Bayt | bit/baz | Sıkıştırma | Bellek |
|---|---|---|---|---|
| VisionC `-0` (2 bit, desen aramaz) | 9.509.679 | 2,0000 | 0,1 s | 11 MB |
| VisionC `-1` | 8.260.447 | 1,7373 | 2,4 s | 42 MB |
| JARVIS3 -l 16 | 7.776.574 | 1,6355 | 12,1 s | 206 MB |
| JARVIS3 -l 26 | 7.425.925 | 1,5618 | 43,6 s | 3.960 MB |
| **VisionC `-2` (varsayılan)** | **7.387.885** | **1,5538** | **6,3 s** | **117 MB** |
| JARVIS3 -l 33 | 7.228.868 | 1,5203 | 155 s | 1.294 MB |
| VisionC `-3` | 7.217.345 | 1,5179 | 69 s | 162 MB |
| JARVIS3 -l 36 (en iyi seviyesi) | 7.208.796 | 1,5161 | 456 s | 5.338 MB |
| VisionC `-4` | 7.144.494 | 1,5026 | 161 s | 621 MB |
| **VisionC `-5`** | **7.133.955** | **1,5004** | **258 s** | **749 MB** |

- **`-2` ↔ JARVIS3 -l 26:** `-2`'nin dosyası %0,5 küçük; ~7 kat hızlı, ~34 kat az bellek. -l 16'dan %5,0 küçük.
- **`-3` ↔ JARVIS3 -l 33:** `-3`'ün dosyası %0,16 küçük; ~2 kat hızlı, ~8 kat az bellek.
- **`-4` / `-5` ↔ JARVIS3 -l 36:** `-4` %0,89, `-5` %1,04 küçük; `-5` ~1,8 kat hızlı, ~7 kat az bellek.
- Aynı koşuda öteki araçlar (bit/baz, sıkıştırma süresi): GeCo3 -l 8 1,5806 (92 s); NAF --level 22 1,7755 (32 s); zstd -19
  1,7752 (57 s); xz -9e 1,7757 (66 s); bzip2 -9 2,0590 (3,1 s). `-0` ve `-1`'in belleği seviye tablosundan (kıyas betiğinin
  ölçümü bu kadar küçük değerlerde kendi ~89 MB'lık tabanını gösteriyor). Süreler koşudan koşuya ±%10 oynar.
- Ham satırlar: `sonuclar/kiyas.csv` (o koşunun seviye adlarıyla: bugünkü `-4` orada `-5`, `-5` orada `-6`); Pareto:
  `sonuclar/pareto.html`.

### Özel karşılaştırmalar

**Geliştirme verileri** (VisionC `-5`; JARVIS3 sütunu ölçtüğümüz en iyi seviyesi; 2^20 bazdan kısa dizilerde 0.16 ve 0.17 aynı
dosyayı veriyor):

| Veri | VisionC 0.16 bit/baz | VisionC 0.17 bit/baz | JARVIS3 bit/baz |
|---|---|---|---|
| İnsan chr20, 8 M baz | 1,5215 | 1,5158 | 1,5295 |
| İnsan chr21, 5 M baz | 1,2059 | 1,1989 | 1,2144 |
| İnsan chr21, 1 M baz | 1,7206 | 1,7206 | 1,7273 |
| E. coli (4,6 M baz) | 1,8122 | 1,8048 | 1,8717 |
| Güve mitokondrisi (15 KB) | 1,6632 | 1,6632 | 1,7085 |

**Kodon modeli (0.14), geliştirmede hiç kullanılmamış verilerde.** E. coli'de dosya 0.13'e göre %2,7 küçüldü (1.080.385 →
1.050.776 bayt). Tek ölçüm (`-5`, 0.14'ten 0.16'ya aynı dosya; "kodonsuz" aynı programın kodon modeli kapalı hâli; JARVIS3
sütunu denenen seviyelerin en iyisi: küçük genomlarda -l 12, 16, 20, 24; kivi ve insan kromozomunda ayrıca -l 26, 33, 36):

| Veri | Baz | Kodonsuz (bayt) | VisionC -5 (bayt, bit/baz) | Fark | JARVIS3 (bayt) |
|---|---|---|---|---|---|
| *Bacteroides fragilis* | 5.248.938 | 1.241.930 | **1.212.076** (1,8474) | −%2,40 | 1.263.933 |
| *Haemophilus influenzae* | 1.890.469 | 430.570 | **416.433** (1,7622) | −%3,28 | 438.686 |
| *Candidatus* Portiera (iç ortakyaşar) | 358.242 | 78.052 | **76.870** (1,7166) | −%1,51 | 80.491 |
| Plazmit pUTI89 | 114.230 | 26.931 | **26.665** (1,8675) | −%0,99 | 27.350 |
| SARS-CoV-2 | 29.829 | 7.192 | **7.131** (1,9125) | −%0,85 | 7.275 |
| Maya kromozom I | 230.218 | 51.818 | **51.596** (1,7929) | −%0,43 | 52.562 |
| Kivi kromozom 1 (bitki) | 6.999.598 | 1.371.329 | 1.371.398 (1,5674) | +%0,005 | 1.376.879 |
| İnsan kromozom 22 (GRCh38) | 37.237.030 | 6.826.049 | 6.825.982 (1,4665) | −%0,001 | 6.838.176 |

Kazanç gen yoğunluğuyla orantılı: bakterilerde %2,4–3,3, virüs ve plazmitte yaklaşık %1, mayada %0,4; bitki ve insan
kromozomunda sıfır. Hepsi açılıp özgün diziyle karşılaştırıldı. Veriler: nf-core/test-datasets (sabit kayıt); ham satırlar
`sonuclar/v014_olcum.txt`. 0.17'de 2^20 bazdan uzun dört veride `-5`'in dosyası ayrıca küçüldü (kodon modelinden bağımsız):
*B. fragilis* 1.205.626, *H. influenzae* 416.128, kivi 1.360.729, insan chr22 6.774.428 bayt.

**Dış test (fare chr19, 58 M baz).** Geliştirme boyunca hiç kullanılmadı; VisionC 0.10.1 ile bir kez ölçüldü (seviye adları o
sürümün numaralarıyla: -7 bugünkü -5'in karşılığı, -9 o sürümün en büyük ayarı, bugün yok; 0.10.1'in -1'i sonradan kaldırılan
bir hafif ayar):

| Araç ve seviye | Bayt | bit/baz | Sıkıştırma | Açma | Bellek | Geri açma |
|---|---|---|---|---|---|---|
| VisionC -0 (2 bit) | 14.555.037 | 2,0000 | 0,2 s | 0,3 s | 58 MB | OK |
| VisionC 0.10.1 -1 | 12.331.686 | 1,6945 | 67 s | 70 s | 183 MB | OK |
| JARVIS3 -l 16 | 12.530.076 | 1,7218 | 40 s | — | 210 MB | — |
| **VisionC -7 (o sürümün varsayılanı; bugünkü -5)** | 11.734.030 | 1,6124 | 508 s | 454 s | 801 MB | OK |
| VisionC -9 | 11.719.722 | 1,6104 | 863 s | 854 s | 2.257 MB | OK |
| JARVIS3 -l 36 (en iyi seviyesi) | 11.745.341 | 1,6139 | 749 s | — | 5.417 MB | — |

Aynı kromozomun FASTA dosyası (62.648.412 bayt; 3,2 M N, bazların %39'u küçük harf maskeli) VisionC 0.10.1 -7 ile 11.955.739
bayta iniyor ve bayt bayt geri açılıyor. VisionC süreleri 2 çekirdekli bir makinede yanında başka bir koşu varken ölçüldü
(yaklaşık); JARVIS3 -l 36 tek başına koşturuldu. Seviye tablosunda (0.17) aynı veri: `-2` 12.013.041 bayt (1,6507 bit/baz;
JARVIS3 -l 16'dan %4,1 küçük), `-4` 11.668.830 (1,6034; JARVIS3 -l 36'dan %0,65 küçük), `-5` 11.643.265 (1,5999; %0,87 küçük).

**FASTA ile bütün genom.** `-0`, bütün genomun 3,16 GB'lık FASTA dosyasını 11 saniyede 804.464.920 bayta paketliyor (2,065
bit/baz: 779 MB baz + 25 MB ham saklanan maske, N bölgeleri ve başlıklar), 13 saniyede bayt bayt geri açıyor.

Ham ölçümler: `sonuclar/` (`seviye_tablosu_v017.txt`, `kiyas.csv`, `pareto.html`, `dis_test_mm_chr19.txt`, `t2t_ilk_olcum.txt`,
`t2t_kit_sonuc.txt`, `seviye0_olcum.txt`, `seviye12_olcum.txt`, `v013_olcum.txt`, `v014_olcum.txt`).

## Derleme ve kullanım

```
gcc -O3 -march=native -o visionc kod/visionc.c
```

clang da olur. `-march=native` yalnız hız içindir; çıktı dosyası derleme seçeneklerinden etkilenmez. Linux x86-64'te, ayrıca
ARM64, büyük-endian s390x ve 32 bit x86/ARM için çapraz derlenip öykünücüde sınandı. Windows'ta WSL ile çalışır; Windows'un kendi
derleyicileriyle ve macOS'ta sınanmadı.

```
visionc c [seçenekler] girdi cikti.vc     sıkıştır
visionc d cikti.vc geri                   aç (özet tutmazsa hata verir ve dosya yazmaz)
```

| Seçenek | Anlamı |
|---|---|
| `-0` … `-5` | Hız/oran seviyesi, varsayılan `-2`. `-0` desen aramadan 2 bit/baz, disk hızında (N, maske, başlıklar korunur); `-1` hızlı çekirdek, yalnız bağlam modelleri; `-2` varsayılan: hızlı çekirdek + tekrar işaretçileri; `-3` ana modelin hafif ayarı, kodon modeli dahil; `-4` orta ayar; `-5` en iyi oran. Süre ve bellek: [ölçümler](#kendi-makinemizde-ölçümler). |
| `-M bütçe` | Bellek bütçesi (`13.7G`, `14000M` ya da bayt; G ve M ikili birimlerdir: 1G = 2^30 bayt). Tablo boyları bütçeye sığacak en büyük değerlere çıkarılır; bütçe dizinin kendisini ve bütün tabloları kapsar. Verilmezse tablolar dizi boyuna göre seçilir; 268 M bazdan büyük dizide tablolar için baz başına ~0,75 bayt ayrılır (`-5`'te bütçe baz başına ~4,4 bayt, 2^31 bazdan uzun dizide ayrıca doğrudan tohum dizini: bütün insan genomunda gerçek bellek ~11,3 GiB; makinede bu kadar bellek yoksa `-M` ile küçültün, o zaman tohum dizini büyütülmez). `-1` ve `-2`'de tablolar sabittir; bütçe yetmezse hata verir. |
| `-q` | Sessiz: yalnız tek satır sonuç (`SONUC ...`). |
| `-H` / `-K` / `-T` | Bağlam tabloları / k=20 dizini / eşleşme tablosu bit sayısı (varsayılan: dizi boyuna göre, en çok 22). |

Sınırlar: girdi en fazla ~4,29 GB. Dizinin tamamı bellekte 2 bit/baz tutulur: baz başına ~0,25 bayt (`-0`, `-1`), ana modelde ve
`-2`'de ~0,5 bayt + tablolar (bütün insan genomu: `-0` 0,7 GiB, `-2` 1,5 GiB, `-3` 3,3 GiB, `-4` 3,5 GiB, `-5` 11,3 GiB).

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

**Doğrulamalı aday ve aralıklı tohum (0.17, `-3`…`-5`).** Tohum eşleşmesiyle bulunan bir tekrar adayı, işaretçi kümesine
girmeden önce son 32 bazda şimdiki konumla karşılaştırılır (paketli 2 bit, tek popcount; ters zincir dahil). Yeterince
benzemeyen aday atılır (eşik dizi boyundan: 16–20 eşleşme); kabul edilenin isabet sayacı ve ilk ağırlığı bu benzerlikten
başlar; küme doluysa aday en zayıf işaretçinin yerine girer. 12 bazlık tohumun anahtarı da bitişik 12 baz yerine 16–17 bazlık
bir pencereden desenle seçilen 12 baz: mutasyonla bozulmuş kopyalar daha erken bulunur. Kodlama yoğun dizide (bakteri, virüs)
desen kodonun üçüncü konumunu atlar; desen dizinin kodon dönemselliğinden seçilir ve başlığa yazılır. İkisi birlikte dosyayı
küçültüp süreyi kısaltıyor (gereksiz adaylar elendiği için). 2^20 bazdan kısa dizide etkisiz olduğu için orada kapalı (dosya
0.16'nınkiyle aynı). Aynı fikir `-2`'de de denendi (bütün genomda −%0,80) ama sıkıştırmayı %25 yavaşlattığı için varsayılan
seviyede kapalı (`DNACM_HSP` ile denenebilir).

**Kodon modeli.** Protein kodlayan dizide bir bazın istatistiği kodondaki konumuna ve genin hangi zincirde olduğuna bağlıdır.
Model yedi hipotezi yarıştırır (üç okuma çerçevesi × iki zincir + "kodlamıyor"): her hipotez için son bazların o hipotezle ne
kadar ucuza kodlanacağını izler, en ucuzunu o bazın sınıfı sayar. Sınıfa ve son 2, 3, 5 baza bağlı küçük tablolar
karıştırıcılara üç girdi verir. Her güncelleme karşı zincirin sınıfına ters tümleyen olarak da yazılır; böylece bir zincirdeki
genlerden öğrenilen, öteki zincirdeki genleri de tahmin eder. Gen sınırları ya da çerçeve dosyaya yazılmaz: açıcı aynı izlemeyi
kendisi yapar. Kodlamayan dizide girdiler etkisiz kalır.

**Büyük diziler.** Tekrar işaretçilerinin adayları iki tohum dizininden gelir: 12 bazlık tohumlar (her birinin son 16 konumu)
ve uzun tekrarlar için 20 bazlık tohumlar. `-M` ile verilen bütçe (verilmezse 268 M bazdan büyük dizide baz başına ~0,75 bayt)
bağlam tablolarına ve uzun tekrar dizinine dağıtılır; `-M` 12 bazlık dizini büyütmez. 0.17'de `-5`, `-M` verilmezse 2^31
bazdan uzun dizide 12 bazlık tohumları karma yerine doğrudan bir dizinde (2^24 kova) tutar (+0,75 GiB; bütün genomun ilk 492
M bazında %0,23 kazanç). 0.14'te 13 bazlık tohumla daha büyük bir dizin denendi: kromozom 1 ve 2'de kazandırdı, bütün genomda
kazandırmadı (genomun ikinci yarısında birikimli kayıp; `sonuclar/v014_olcum.txt`); tablo ve dizin kuralları o günden beri
bütün genomda ölçülerek değiştiriliyor. Dizin boyları deney için `DNACM_RK` ve `DNACM_R1B` ile elle seçilebilir ve başlığa yazılır.

**Hızlı çekirdek (`-1`, `-2`).** Ana modelden ayrı, yalın bir model. `-1` üç bağlam derecesi (kromozom boyunda 1, 6 ve 11; yuva
başına 8 bayt) ve küçük bir karıştırıcı; karıştırıcı ağırlıklarını bağlamın kaç kez görüldüğüne göre seçer. `-2` dört bağlam
derecesi (1, 4, 8, 11) kullanır ve tekrar işaretçileri ekler: her 12 bazlık tohumun son konumu bir dizinde tutulur, aday son 32
bazın bit maskesiyle doğrulanır, ileri ve ters tümleyen yönde en çok altı işaretçi izlenir. Her işaretçinin güvenilirliği, son
isabet/ıska geçmişiyle seçilen uyarlanır bir tablodan okunur. Ayrıca küçük bir düzeltme tablosu, en iyi işaretçinin tahmin
ettiği baza ve son iki baza göre gerçekte hangi bazın geldiğini öğrenir (ıraksamış tekrarlardaki tipik değişimleri yakalar).

**Seviyelerin geleceği.** 0.17'de altı seviye var. `-2` ile `-3` arasına bir ara seviye üzerinde çalışılıyor (iki ayrı çekirdeğin
arasında süre on kattan fazla atlıyor; bugünkü ayarlarla arayı dolduran bir ayar bulunmadı). Süreye bakmayan bir sınır seviyesi
(0.15'te birkaç ayarı deneyip en küçüğünü yazan `-7` vardı) şimdilik kapalı.

Bütün hesaplar sabit noktalıdır; log2, 2^x, bölme ve sıkıştırma eğrileri tamsayı algoritmalarıyla kurulmuş tablolardır. Bu
yüzden sonuç her yerde aynıdır. Dosya biçiminin ve modelin tam tanımı: `kod/BICIM.md` ve `kod/visionc.c`.

## Doğrulama

- **Taşınabilirlik matrisi** (`kod/test/tasinabilirlik.sh`): 12 derleme/mimari varyantı × 159 dosya; sıkıştırılmış dosyalar
  bayt bayt aynı ve hepsi doğru açılıyor. Ayrıca 2^20 bazdan uzun verilerde varsayılan yol (doğrulamalı aday ve desen seçimi)
  derleyici ve mimari varyantları arasında aynı dosyayı veriyor. Son sonuç: `sonuclar/tasinabilirlik_v017.txt`.
- **Seviye tablosu** (`kit_tablo/`): 32 veri × 6 seviye, 0.16 ve 0.17 yan yana; 0.17'nin şimdiye kadarki 187 ölçümünün hepsi
  açılıp özgün diziyle karşılaştırıldı (bütün genomda `-4` … `-0` sürüyor). 0.15.2'nin bütün insan genomu dosyaları iki farklı makinede bayt bayt aynı çıktı.
- **Bozuk ve rastgele girdi testi** (`kod/test/bulanik.py`): UBSan + ASan derlemesiyle rastgele FASTA/ikili dosyalar, rastgele
  seçenekler ve bozulmuş .vc dosyaları; hata 0.

## Bütün genom rekoru: sinir ağıyla VisionC

VisionC'nin modelini taban alan ayrı bir araç, 9,9 milyon parametreli bir karıştırıcı ağla T2T-CHM13'ü **522.075.864 bayta**
(1,3398 bit/baz, ağırlıklar dahil) sıkıştırdı: JARVIS3'ün HumanGenome tablosundaki en iyi sonucundan %2,99, VisionC 0.17 `-5`'ten
%2,0 küçük. Açma ayrı bir makinede doğrulandı (fark 0; 8 çekirdekte 47,8 saat). Ayrıntılar ve dosyalar: `rekor/README.md`.

## Depo düzeni

| Yol | İçerik |
|---|---|
| `kod/visionc.c` | Programın tamamı |
| `kod/BICIM.md` | Dosya biçimi (VSC7) |
| `kod/test/` | Taşınabilirlik matrisi, bozuk girdi testi, test girdisi üreteci |
| `kod/kiyas.py`, `kod/pareto.py`, `kod/jarvis3_kur.sh` | Başka araçlarla karşılaştırma, Pareto sayfası, JARVIS3'ü sabit sürümüyle kurma |
| `kod/veri_indir.sh`, `kod/veri_ek_indir.sh`, `kod/prep.py` | Verileri sabit sürümleriyle indirip hazırlar (ek: sinek genomu, DNAcorpus) |
| `kod/t2t_profil.py` | T2T kitinin bölge bölge kayıtlarından kromozom başına karşılaştırma |
| `kit_t2t/` | Bütün insan genomunda JARVIS3 ile aynı bellek bütçesinde karşılaştırma kiti (Windows + WSL2; 0.14 sürümüyle) |
| `kit_tablo/` | Seviye tablosu kiti (Windows + WSL2): bütün seviyeler, bütün veriler ve bütün insan genomu (içindeki program kopyası, süren ölçüm bitene kadar 0.16; ardından 0.17'ye geçer) |
| `sonuclar/` | Ham ölçümler, seviye tabloları, Pareto sayfası, dış test, T2T ölçümleri, taşınabilirlik matrisi |
| `rekor/` | Bütün genom rekoru: VisionC + sinir ağı (ağırlıklar, açıcı kaynağı, sha256; sıkıştırılmış dosya GitHub sürüm ekinde) |
| `veri/MANIFEST.md` | Veri setlerinin kaynakları ve özetleri (veriler depoda yok) |

## Teşekkür

VisionC sıfırdan yazıldı, ama boşlukta doğmadı. JARVIS2, JARVIS3 ve GeCo3 (cobilab, Aveiro Üniversitesi), cmix ve paq ailesi,
NAF, zstd ve xz gibi açık kaynak sıkıştırıcıların yayımlanmış yöntemleri ve kodları incelendi. Nerede kazandıkları ve nerede
darboğaza girdikleri ölçüldü; çıkan dersler VisionC'nin tasarımına yansıdı. Karşılaştırmaların ölçütü olan HumanGenome tablosu
da cobilab'ın emeği.

## Lisans

MIT. Bkz. `LICENSE`.
