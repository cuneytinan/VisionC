# VisionC

**English** · [Türkçe](#visionc-türkçe)

[Measurements](#measurements-on-our-machine) · [Comparison](#comparison-with-other-tools) · [Build and usage](#build-and-usage) · [How it works](#how-it-works) · [Verification](#verification) · [Whole-genome record](#whole-genome-record-visionc-with-a-neural-network)

A lossless DNA compressor. One C file, no dependencies, no floating point.

**[Try it in your browser](https://cuneytinan.github.io/VisionC/)**: nothing to install, and your file never leaves your computer.

- Compresses FASTA files (multi-record, soft-masked lowercase, N/IUPAC letters, CRLF line endings) and plain sequences so
  that they come back **byte for byte**. Files that are not DNA (protein, text, binary, RNA written with U) go through a
  general text model.
- The core is integer-only: in 13 compiler/processor variants (gcc and clang, -O0…-O3, -ffast-math; x86-64, ARM64,
  big-endian s390x, 32-bit x86 and ARM) the same input gives a **byte-identical file**. A file compressed on one machine
  opens on another.
- Six levels, from `-0` (2 bits per base without pattern search, at disk speed) to `-5` (best ratio). The default `-2`
  brings the whole human genome to 1.458 bits/base in about 6 minutes with 0.8 GiB of memory, `-3` to 1.413 bits/base in about
  13 minutes; `-5` reaches 1.367 bits/base with 10.5 GiB: 1.22% smaller than JARVIS3's file on the same machine, in 126 minutes
  instead of 413.
- Genomes with many chromosome copies shrink much further: the 10.4-billion-base genome of the hybrid sugarcane POJ2878 takes 0.264
  bits/base with `-5 -M 6G`.
- Recognizes protein-coding sequence (codon model): it tracks the reading frame and the strand. Bacterial genomes shrink by
  2.4–3.3%; no effect on human DNA.
- Version: **1.0** (30 December 2026). The file format is fixed: later versions will open the files of 1.0
  ([`src/FORMAT.md`](src/FORMAT.md)).

## Measurements on our machine

All measurements on one machine: an HP Victus laptop, AMD Ryzen 7 8845HS (8 cores, 16 threads), 32 GB RAM;
WSL2 on Windows (Ubuntu, 23 GB of memory given to WSL), gcc 15.2.0 (`-O3 -march=native`). VisionC runs on a single thread.
Every row: compress, decompress, compare byte for byte with the original; all identical. Kit in `kit_levels/`, raw rows in
`results/level_table_v021.csv`.

Unless noted otherwise, everything below was measured with 0.21 on 29–30 December 2026, with nothing else running on the machine.
Times are single measurements. 1.0 has the compression code of 0.21 and writes the same files; what changed are its messages
(now in English), `--help` and `--version`.

**Whole human genome** (T2T-CHM13 v2.0, 3,117,292,120 bases):

| Level | Bytes | bits/base | Compression | Decompression | Peak memory |
|---|---|---|---|---|---|
| `-0` (2 bits, no pattern search) | 779,323,069 | 2.0000 | 10 s | 9 s | 0.7 GiB |
| `-1` | 636,067,490 | 1.6324 | 2.2 min | 2.4 min | 0.8 GiB |
| **`-2` (default)** | **568,136,179** | **1.4580** | **6.1 min** | **6.4 min** | **0.8 GiB** |
| `-3` | 550,706,116 | 1.4133 | 12.7 min | 13.1 min | 1.0 GiB |
| `-4` | 538,445,646 | 1.3818 | 117.6 min | 119.0 min | 2.9 GiB |
| **`-5`** | **532,563,940** | **1.3667** | **126.3 min** | **125.4 min** | **10.5 GiB** |

On the whole genome `-4` and `-5` take almost the same time; what separates them is memory. On sequences longer than 2^28 (268 M)
bases `-4` uses 64 repeat pointers and 16 index slots instead of 32 and 8 (since 0.20): a smaller file for more time.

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
than `-5`. The Y was measured on a 2-core virtual machine, the virus with the rows above; every file was decompressed and
compared with the original.

**Very repetitive whole genomes** (bytes · bits/base):

| Level | Hybrid sugarcane POJ2878 (10,372,160,280 bases) | Beetle *Tribolium madens* (362,943,049 bases) | Parasite *Trichomonas vaginalis* (181,427,070 bases) |
|---|---|---|---|
| `-0` | 2,593,040,503 · 2.0000 | 90,735,802 · 2.0000 | 45,356,804 · 2.0000 |
| `-1` | 1,961,295,954 · 1.5127 | 40,454,634 · 0.8917 | 23,897,999 · 1.0538 |
| `-2` | 472,315,833 · 0.3643 | 30,607,872 · 0.6747 | 16,095,753 · 0.7097 |
| `-3` | 373,046,073 · 0.2877 | 29,659,229 · 0.6537 | 15,304,420 · 0.6748 |
| `-4` | 363,920,809 · 0.2807 | 29,282,428 · 0.6454 | 14,725,396 · 0.6493 |
| `-5` | 344,989,490 · 0.2661 | 29,276,936 · 0.6453 | 14,718,384 · 0.6490 |
| `-5 -M 6G` | 342,543,289 · 0.2642 | – | – |

POJ2878 is a polyploid hybrid of two species (*Saccharum officinarum* × *S. spontaneum*): its assembly has 118 chromosomes, with 10
to 13 similar copies in each chromosome group. That is why the value is so low; a single copy (8g1) on its own takes 1.05 bits/base
with `-2`. 0.2642 is the lowest value we have measured on the genome of a single organism. Because of the input limit (~4.29 GB),
the ten chromosome groups and the unplaced sequences were compressed as 11 separate files; the table gives the sum. Our lowest value
on a pure species is the wild sugarcane *S. spontaneum* Ss02 (9,322,940,696 bases): 344,525,227 bytes, 0.2956, with `-5` and 0.4089
with `-2`. Another hybrid, XTT22, takes 0.5008 with `-2` (other levels not measured).

**Side by side with JARVIS3 on one part**: chromosome group 4 of POJ2878, 1,042,252,777 bases in 12 similar copies, same laptop:

| | Bytes | bits/base | Peak memory |
|---|---|---|---|
| VisionC `-5 -M 6G` | 31,910,877 | 0.2449 | 4,932 MB |
| JARVIS3 -l 36 | 32,260,825 | 0.2476 | 5,726 MB |
| JARVIS3, Run56 setting | 32,707,028 | 0.2510 | 13,598 MB |
| VisionC `-5` | 32,807,291 | 0.2518 | 3,268 MB |
| VisionC `-4` | 34,051,232 | 0.2614 | 996 MB |
| VisionC `-3` | 34,875,956 | 0.2677 | 540 MB |

The two tools are close here. JARVIS3 -l 36 is 1.7% smaller than plain `-5`; with more memory (`-M 6G`) VisionC is 1.1% smaller than
JARVIS3 -l 36. Compression took roughly 45 minutes with `-5 -M 6G` and roughly 3 hours with either JARVIS3 setting. The rest of the
genome was not measured with JARVIS3, and its -l 37 was not tried: it did not fit into 15 GB in a small trial.

Only the letters A, C, G and T were compressed, without N and headers. Measured with 1.0 between 30 December 2026 and 2 January 2027
(Ss02 `-2` and XTT22 on a 2-core virtual machine). Every VisionC file and the JARVIS3 -l 36 file were decompressed and compared with
the original; the Run56 file was not. Other jobs were running at the same time, so the times are only rough. NCBI: GCA_060231685.1,
GCA_965279765.1, GCA_026262505.2, GCA_057375055.1, GCA_042768165.1; raw rows in `results/repetitive_genomes.csv`.

Time and memory on chromosome 21 (compression / decompression / peak memory): `-0` 0.2 s / 0.1 s / 12 MB · `-1` 1.7 s / 1.8 s / 43 MB ·
`-2` 4.1 s / 4.3 s / 107 MB · `-3` 7.7 s / 8.1 s / 300 MB · `-4` 44 s / 45 s / 612 MB · `-5` 58 s / 59 s / 740 MB.
Decompression takes about as long as compression.

The table covers 32 datasets: our own set, the 17 sequences of DNAcorpus, the fly genome and the whole human genome. Over the
24 datasets longer than 1 M bases, the file of `-3` is 2.2% smaller than that of `-2` (median; 0.45–4.5%) in twice the time
(median; 1.8–2.4×), and `-4` is another 1.1% smaller (median; 0.25–2.3%) in 5.5× the time of `-3` (median; 4.4–9.3×).

**Which level?**
- **Very small files** (≲120 KB: viruses, mitochondria, phages, plasmids): the levels are within a few percent of each other
  and all take under a second; `-3` or `-5` gives the smallest file (on these files `-4` can be larger than `-3`).
- **Bacteria and archaea** (genomes longer than 1 M bases): `-3` (with the codon model) is 3.2–4.5% smaller than `-2` in about
  twice the time. `-4` adds 0.25–0.7% at 5–6× the time of `-3`; `-5` changes less than 0.1%.
- **Eukaryotic chromosomes and genomes:** `-2` is clearly smaller than `-1` (7.7–10.7% in human, ~2.5× the time). `-3` takes
  human another 1.8–2.5% down on chromosomes and 3.1% on the whole genome, in about twice the time; `-4` another 1.4–1.6% on
  chromosomes (5.5–5.7× the time of `-3`) and 2.2% on the whole genome (9×); `-5` adds 0.1–0.5% on chromosomes (1.3–1.6× the
  time) and 1.1% on the whole genome (7% more time, 3.7× the memory).
- **Genomes with many chromosome copies** (polyploid plants): on sugarcane `-3` is 21% smaller than `-2`, and `-5` another 7.5%
  smaller than `-3`. Giving `-5` more memory can help: `-M 6G` took 0.7% off the whole genome, and up to 2.7% off a single
  chromosome group.
- **Why `-2` is the default:** within minutes and with little memory, a file 8–11% smaller than `-1` in human. `-3` is the next
  step: about twice the time; its memory grows from 107 to 300 MB on chromosome 21, but only from 0.8 to 1.0 GiB on the whole
  genome. From `-3` to the main model (`-4`) the time grows 4–6-fold (9× on the whole genome).
- **Memory (`-M`):** at chromosome size the default tables are close to saturation: on chromosome 21, `-M 4G` makes `-4` only
  0.03% smaller while using almost six times the memory. On sequences longer than 268 M bases a budget is set automatically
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
| VisionC `-2` | 568,136,179 | 1.4580 | 6.1 min | 0.8 GiB |
| VisionC `-3` | 550,706,116 | 1.4133 | 12.7 min | 1.0 GiB |
| JARVIS3 (Run56 setting; published 539,129,963 bytes) | 539,137,262 | 1.3836 | 413 min | 13.8 GiB |
| VisionC `-4` | 538,445,646 | 1.3818 | 118 min | 2.9 GiB |
| **VisionC `-5`** | **532,563,940** | **1.3667** | **126 min** | **10.5 GiB** |

- **Closest in size, `-4`:** the file is 0.13% smaller than JARVIS3's, compression is 3.5× faster with about a fifth of the
  memory.
- **Best ratio, `-5`:** the file is 1.22% smaller than JARVIS3's, compression is 3.3× faster with 23% less memory. It is 1.04%
  smaller than the best entry in the HumanGenome table (538,155,679 bytes); the `-4` file is 0.05% larger than that entry.
- **Fast end:** the `-2` file is 5.4% larger than JARVIS3's, in ~1/67 of the time and with a seventeenth of the memory; the `-3`
  file is 2.1% larger, in ~1/33 of the time and with a fourteenth of the memory.
- JARVIS3 was measured on a different day with a browser open, VisionC with nothing else running, so the time ratios are approximate
  (`results/t2t_kit_result.txt`). Byte counts do not depend on the machine.

### Chromosome 21, all tools on the same machine

Human chromosome 21 (38 M bases). All tools were measured one after another on the same machine: a 2-core virtual machine with
nothing else running, 30 December 2026. Every VisionC and JARVIS3 level was run at least twice; the table gives the fastest
time. Rows are sorted by file size so that the closest levels sit next to each other; the VisionC rows were decompressed and
compared with the original:

| Tool and level | Bytes | bits/base | Compression | Memory |
|---|---|---|---|---|
| VisionC `-0` (2 bits, no pattern search) | 9,509,679 | 2.0000 | 0.2 s | 12 MB |
| VisionC `-1` | 8,260,447 | 1.7373 | 2.2 s | 43 MB |
| JARVIS3 -l 16 | 7,776,574 | 1.6355 | 12.7 s | 206 MB |
| JARVIS3 -l 26 | 7,425,925 | 1.5618 | 45.4 s | 3,960 MB |
| **VisionC `-2` (default)** | **7,387,885** | **1.5538** | **6.2 s** | **108 MB** |
| VisionC `-3` | 7,254,945 | 1.5258 | 12.4 s | 301 MB |
| JARVIS3 -l 33 | 7,228,868 | 1.5203 | 165 s | 1,294 MB |
| JARVIS3 -l 36 (its best level) | 7,208,796 | 1.5161 | 471 s | 5,338 MB |
| VisionC `-4` | 7,144,494 | 1.5026 | 63 s | 612 MB |
| **VisionC `-5`** | **7,133,955** | **1.5004** | **76 s** | **740 MB** |

- **`-2` ↔ JARVIS3 -l 26:** the `-2` file is 0.5% smaller; ~7× faster, ~37× less memory. It is 5.0% smaller than -l 16, in about
  half the time.
- **`-3` ↔ JARVIS3 -l 33:** the `-3` file is 0.36% larger; ~13× faster, ~4× less memory.
- **`-4` / `-5` ↔ JARVIS3 -l 36:** `-4` is 0.89% smaller, ~7.4× faster with ~9× less memory; `-5` is 1.04% smaller, ~6.2× faster
  with ~7× less memory.
- Other tools (bits/base, compression time, one run each): GeCo3 -l 8 1.5806 (84 s); NAF --level 22 1.7755 (27 s); zstd -19
  1.7752 (49 s); xz -9e 1.7757 (65 s); bzip2 -9 2.0590 (2.9 s). The memory of `-0` and `-1` comes from the level table.
- Raw rows, slower runs included: `results/comparison.csv` (rows of 30 December 2026).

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

Raw measurements are in `results/`: VisionC in `level_table_v021.txt`; JARVIS3 and the other tools in `comparison.csv`,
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
| `-M budget` | Memory budget (`13.7G`, `14000M` or bytes; G and M are binary units: 1G = 2^30 bytes). Table sizes grow to the largest values that fit; the budget covers the sequence itself and all tables. If not given, tables are sized by sequence length; on sequences longer than 268 M bases ~0.75 bytes per base go to the tables (`-5`: a budget of ~4.4 bytes per base, plus a direct seed index on sequences longer than 2^31 bases: ~10.5 GiB of real memory on the whole human genome; if the machine has less, lower it with `-M`, and the seed index then stays at its normal size). In `-1` and `-2` the tables are fixed; an insufficient budget is an error. |
| `-q` | Quiet: a single result line (`RESULT ...`). |
| `--help`, `--version` | Print the help or the version. |
| `-H` / `-K` / `-T` | Bits of the context tables / k=20 index / match table (default: by sequence length, at most 22). |

Limits: input up to ~4.29 GB. The whole sequence is kept in memory at 2 bits per base: ~0.25 bytes per base, plus the tables of
the level (whole human genome: `-0` 0.7 GiB, `-1` 0.8 GiB, `-2` 0.8 GiB, `-3` 1.0 GiB, `-4` 2.9 GiB, `-5` 10.5 GiB).

### In the browser

https://cuneytinan.github.io/VisionC/ is the same C program compiled to WebAssembly, as a single page (`docs/index.html`, built by
`src/web/build.py`). It writes the same files: what the page compresses opens with the command-line program, and the other way
round. This was checked in Chrome 159 on 92 combinations of file and level, compressed and reopened. Nothing is uploaded: the
page's security policy blocks every network request, and a saved copy works offline.

It is two to five times slower than the native build. Human chromosome 21, compression, single runs on a shared virtual machine (Xeon 2.1 GHz):

| Level | C program | Chrome |
|---|---|---|
| `-1` | 2.8 s | 15.2 s |
| `-2` | 8.2 s | 30.4 s |
| `-3` | 17.3 s | 34.8 s |
| `-4` | 77 s | 318 s |

A browser tab can use at most 4 GB of memory, so very long sequences need a lower level or the C program; the whole human genome
at `-5` does not fit. Not tested in Firefox, in Safari or on phones.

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
main model is added. On the whole human genome `-3` is 3.07% smaller than `-2`, in 2.1× the time and with 1.0 GiB.

Levels `-0`…`-5` are meant to stay as they are; higher levels may be added later.

All arithmetic is fixed-point; log2, 2^x, division and the compression curves are tables built with integer algorithms.
That is why the result is the same everywhere. Full definition of the file format and the model: `src/FORMAT.md`
and `src/visionc.c`.

## Verification

- **Portability matrix** (`src/test/portability.sh`): 13 compiler/architecture variants × 192 files; the compressed files
  are byte-identical and all decompress correctly. In addition, on data longer than 2^20 bases the default path (verified
  candidates and pattern choice) gives the same file across compiler and architecture variants. One variant runs the AVX2
  path under the sanitizers; that path writes the same files as the plain C path. The files of 1.0 are those of 0.21;
  files written by 0.16–0.21 open as well. Latest result: `results/portability_v1.0.txt`.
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
| `docs/index.html`, `src/web/` | Browser version: the built page, and its sources and build script |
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

**[Tarayıcıda dene](https://cuneytinan.github.io/VisionC/#tr)**: kurulum gerekmez, dosya bilgisayarından çıkmaz.

- FASTA dosyalarını (çok kayıtlı, küçük harf maskeli, N/IUPAC harfli, CRLF satır sonlu) ve düz dizileri **bayt bayt**
  geri getirecek şekilde sıkıştırır. DNA olmayan dosyaları (protein, metin, ikili, U harfiyle yazılmış RNA) genel bir metin
  modeliyle sıkıştırır.
- Çekirdek tamamen tamsayıdır: 13 derleyici/işlemci varyantında (gcc ve clang, -O0…-O3, -ffast-math; x86-64, ARM64,
  büyük-endian s390x, 32 bit x86 ve ARM) aynı girdi **bayt bayt aynı dosyayı** üretir. Bir makinede sıkıştırılan dosya
  başka bir makinede açılır.
- Altı seviye: `-0` (desen aramadan 2 bit, disk hızında) ile `-5` (en iyi oran) arası. Varsayılan `-2` bütün insan
  genomunu yaklaşık 6 dakikada ve 0,8 GiB bellekle 1,458 bit/baza indirir, `-3` yaklaşık 13 dakikada 1,413 bit/baza; `-5`
  1,367 bit/baza, 10,5 GiB bellekle: JARVIS3'ün aynı makinedeki dosyasından %1,22 küçük, 413 yerine 126 dakikada.
- Çok kopyalı genomlarda dosya çok daha küçülür: melez şeker kamışı POJ2878'in 10,4 milyar bazlık genomu `-5 -M 6G` ile 0,264
  bit/baza iner.
- Protein kodlayan diziyi tanır (kodon modeli): okuma çerçevesini ve zinciri izler. Bakteri genomlarında dosya %2,4–3,3
  küçülür; insan DNA'sında etkisizdir.
- Sürüm: **1.0** (30 Aralık 2026). Dosya biçimi sabitlendi: sonraki sürümler 1.0'ın dosyalarını açacak
  ([`src/FORMAT.md`](src/FORMAT.md)).

## Kendi makinemizde ölçümler

Bütün ölçümler tek makinede: HP Victus dizüstü bilgisayar, AMD Ryzen 7 8845HS (8 çekirdek, 16 iş parçacığı),
32 GB RAM; Windows'ta WSL2 (Ubuntu, WSL'ye 23 GB bellek), gcc 15.2.0 (`-O3 -march=native`). VisionC tek iş parçacığıyla
çalışır. Her satır: sıkıştır, aç, özgün diziyle bayt bayt karşılaştır; hepsi aynı çıktı. Kit `kit_levels/`, ham satırlar
`results/level_table_v021.csv`.

Aksi yazılmadıkça aşağıdaki her şey 0.21 ile, 29–30 Aralık 2026'da, makinede başka iş yokken ölçüldü. Süreler tek ölçüm. 1.0'ın
sıkıştırma kodu 0.21'inkidir ve aynı dosyaları yazar; değişenler iletileri (artık İngilizce), `--help` ve `--version`.

**Bütün insan genomu** (T2T-CHM13 v2.0, 3.117.292.120 baz):

| Seviye | Bayt | bit/baz | Sıkıştırma | Açma | Tepe bellek |
|---|---|---|---|---|---|
| `-0` (2 bit, desen aramaz) | 779.323.069 | 2,0000 | 10 s | 9 s | 0,7 GiB |
| `-1` | 636.067.490 | 1,6324 | 2,2 dk | 2,4 dk | 0,8 GiB |
| **`-2` (varsayılan)** | **568.136.179** | **1,4580** | **6,1 dk** | **6,4 dk** | **0,8 GiB** |
| `-3` | 550.706.116 | 1,4133 | 12,7 dk | 13,1 dk | 1,0 GiB |
| `-4` | 538.445.646 | 1,3818 | 117,6 dk | 119,0 dk | 2,9 GiB |
| **`-5`** | **532.563.940** | **1,3667** | **126,3 dk** | **125,4 dk** | **10,5 GiB** |

Bütün genomda `-4` ile `-5` neredeyse aynı sürede bitiyor; aralarındaki fark bellek. 2^28 (268 M) bazdan uzun dizide `-4`, 32
işaretçi ve 8 dizin yuvası yerine 64 işaretçi ve 16 yuva kullanıyor (0.20'den beri): daha küçük dosya, daha uzun süre.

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
27 M bazı 0,99. Burada kazandıran, tekrarları izlemek: `-2` şimdiden 0,5'in altında, `-4` de `-5`'ten 2.395 bayt küçük. Y, 2
çekirdekli bir sanal makinede ölçüldü, virüs yukarıdaki satırlarla birlikte; her dosya açılıp özgün diziyle karşılaştırıldı.

**Çok tekrarlı bütün genomlar** (bayt · bit/baz):

| Seviye | Melez şeker kamışı POJ2878 (10.372.160.280 baz) | Böcek *Tribolium madens* (362.943.049 baz) | Parazit *Trichomonas vaginalis* (181.427.070 baz) |
|---|---|---|---|
| `-0` | 2.593.040.503 · 2,0000 | 90.735.802 · 2,0000 | 45.356.804 · 2,0000 |
| `-1` | 1.961.295.954 · 1,5127 | 40.454.634 · 0,8917 | 23.897.999 · 1,0538 |
| `-2` | 472.315.833 · 0,3643 | 30.607.872 · 0,6747 | 16.095.753 · 0,7097 |
| `-3` | 373.046.073 · 0,2877 | 29.659.229 · 0,6537 | 15.304.420 · 0,6748 |
| `-4` | 363.920.809 · 0,2807 | 29.282.428 · 0,6454 | 14.725.396 · 0,6493 |
| `-5` | 344.989.490 · 0,2661 | 29.276.936 · 0,6453 | 14.718.384 · 0,6490 |
| `-5 -M 6G` | 342.543.289 · 0,2642 | – | – |

POJ2878 iki türün (*Saccharum officinarum* × *S. spontaneum*) çok takımlı melezi: dizisinde 118 kromozom, her kromozom grubunda
10–13 benzer kopya var. Değerin düşük olmasının sebebi bu; tek bir kopya (8g1) kendi başına `-2` ile 1,05 bit/baz tutuyor. 0,2642,
tek bir canlının genomunda ölçtüğümüz en düşük değer. Girdi sınırı (~4,29 GB) yüzünden on kromozom grubu ve yerleşmemiş diziler 11
ayrı dosya olarak sıkıştırıldı; tablo toplamı veriyor. Saf türlerde en düşük ölçümümüz yabani şeker kamışı *S. spontaneum* Ss02
(9.322.940.696 baz): `-5` ile 344.525.227 bayt, 0,2956; `-2` ile 0,4089. Başka bir melez, XTT22, `-2` ile 0,5008 (öteki seviyeler
ölçülmedi).

**JARVIS3 ile bir parçada yan yana**: POJ2878'in 4. kromozom grubu, 12 benzer kopyada 1.042.252.777 baz, aynı dizüstü:

| | Bayt | bit/baz | Tepe bellek |
|---|---|---|---|
| VisionC `-5 -M 6G` | 31.910.877 | 0,2449 | 4.932 MB |
| JARVIS3 -l 36 | 32.260.825 | 0,2476 | 5.726 MB |
| JARVIS3, Run56 ayarı | 32.707.028 | 0,2510 | 13.598 MB |
| VisionC `-5` | 32.807.291 | 0,2518 | 3.268 MB |
| VisionC `-4` | 34.051.232 | 0,2614 | 996 MB |
| VisionC `-3` | 34.875.956 | 0,2677 | 540 MB |

İki araç burada birbirine yakın. JARVIS3 -l 36, ayarsız `-5`'ten %1,7 küçük; daha çok bellekle (`-M 6G`) VisionC, JARVIS3 -l 36'dan
%1,1 küçük. Sıkıştırma `-5 -M 6G` ile kabaca 45 dakika, JARVIS3'ün iki ayarıyla da kabaca 3 saat sürdü. Genomun kalanı JARVIS3 ile
ölçülmedi; -l 37 de denenmedi, küçük bir denemede 15 GB belleğe sığmadı.

Yalnız A, C, G, T harfleri sıkıştırıldı; N'ler ve başlıklar dışarıda. 1.0 ile, 30 Aralık 2026 – 2 Ocak 2027 arasında ölçüldü (Ss02
`-2` ve XTT22 2 çekirdekli bir sanal makinede). VisionC'nin bütün dosyaları ve JARVIS3 -l 36'nın dosyası açılıp özgün diziyle
karşılaştırıldı; Run56'nınki açılmadı. Aynı anda başka işler de koştuğu için süreler kabaca. NCBI: GCA_060231685.1, GCA_965279765.1,
GCA_026262505.2, GCA_057375055.1, GCA_042768165.1; ham satırlar `results/repetitive_genomes.csv`.

Kromozom 21'de süre ve bellek (sıkıştırma / açma / tepe bellek): `-0` 0,2 s / 0,1 s / 12 MB · `-1` 1,7 s / 1,8 s / 43 MB ·
`-2` 4,1 s / 4,3 s / 107 MB · `-3` 7,7 s / 8,1 s / 300 MB · `-4` 44 s / 45 s / 612 MB · `-5` 58 s / 59 s / 740 MB.
Açma süresi sıkıştırmayla aynı düzeydedir.

Tablo 32 veriyi kapsıyor: bizim veri setimiz, DNAcorpus'un 17 dizisi, sinek genomu ve bütün insan genomu. 1 M bazdan uzun 24
veride `-3`'ün dosyası `-2`'ninkinden %2,2 küçük (ortanca; %0,45–4,5), süresi iki kat (ortanca; 1,8–2,4 kat); `-4` bir %1,1
daha küçük (ortanca; %0,25–2,3), süresi `-3`'ün 5,5 katı (ortanca; 4,4–9,3 kat).

**Hangi seviye?**
- **Çok küçük dosyalar** (≲120 KB: virüs, mitokondri, faj, plazmit): seviyeler arasındaki fark birkaç yüzde; hepsi bir
  saniyenin altında; en küçük dosyayı `-3` ya da `-5` veriyor (bu dosyalarda `-4`, `-3`'ten büyük çıkabiliyor).
- **Bakteri ve arke** (1 M bazdan uzun genomlar): `-3` (kodon modeliyle) `-2`'den %3,2–4,5 küçük, süre yaklaşık iki kat. `-4`
  %0,25–0,7 ekliyor, süresi `-3`'ün 5–6 katı; `-5` %0,1'den az değiştiriyor.
- **Ökaryot kromozomları ve genomları:** `-2`, `-1`'den belirgin biçimde küçük (insanda %7,7–10,7; süre ~2,5 kat). `-3` insanda
  kromozomlarda %1,8–2,5, bütün genomda %3,1 daha küçültüyor, süre yaklaşık iki kat; `-4` kromozomlarda bir %1,4–1,6 daha (süresi
  `-3`'ün 5,5–5,7 katı), bütün genomda %2,2 (9 katı); `-5` kromozomlarda %0,1–0,5 (süre 1,3–1,6 kat), bütün genomda %1,1 ekliyor
  (süre %7 uzun, bellek 3,7 kat).
- **Çok kopyalı genomlar** (çok takımlı bitkiler): şeker kamışında `-3`, `-2`'den %21 küçük; `-5`, `-3`'ten %7,5 daha küçük. `-5`'e
  daha çok bellek vermek işe yarayabiliyor: `-M 6G` bütün genomda %0,7, tek bir kromozom grubunda en çok %2,7 kazandırdı.
- **Neden varsayılan `-2`:** dakikalar içinde ve az bellekle, insanda `-1`'den %8–11 küçük dosya. Sonraki basamak `-3`: süre
  yaklaşık iki kat; belleği kromozom 21'de 107'den 300 MB'a, bütün genomda ise yalnız 0,8'den 1,0 GiB'a çıkıyor. `-3`'ten ana
  modele (`-4`) geçişte süre 4–6 kat artıyor (bütün genomda 9 kat).
- **Bellek (`-M`):** kromozom boyunda varsayılan tablolar doyuma yakın: kromozom 21'de `-M 4G`, `-4`'ü yalnız %0,03 küçültüyor,
  belleği ise yaklaşık altı kat artırıyor. 268 M bazdan büyük dizide bütçe kendiliğinden ayrılır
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
| VisionC `-2` | 568.136.179 | 1,4580 | 6,1 dk | 0,8 GiB |
| VisionC `-3` | 550.706.116 | 1,4133 | 12,7 dk | 1,0 GiB |
| JARVIS3 (Run56 ayarı; yayımlanan 539.129.963 bayt) | 539.137.262 | 1,3836 | 413 dk | 13,8 GiB |
| VisionC `-4` | 538.445.646 | 1,3818 | 118 dk | 2,9 GiB |
| **VisionC `-5`** | **532.563.940** | **1,3667** | **126 dk** | **10,5 GiB** |

- **Boyca en yakın, `-4`:** dosyası JARVIS3'ünkünden %0,13 küçük, sıkıştırması 3,5 kat hızlı, belleği yaklaşık beşte bir.
- **En iyi oran, `-5`:** dosyası JARVIS3'ünkünden %1,22 küçük, sıkıştırması 3,3 kat hızlı, belleği %23 az. HumanGenome
  tablosundaki en iyi sonuçtan (538.155.679 bayt) %1,04 küçük; `-4`'ün dosyası o sonuçtan %0,05 büyük.
- **Hızlı uç:** `-2`'nin dosyası JARVIS3'ünkünden %5,4 büyük; buna karşılık ~67'de bir sürede ve on yedide bir bellekle. `-3`'ün
  dosyası %2,1 büyük; ~33'te bir sürede ve on dörtte bir bellekle.
- JARVIS3 ayrı bir günde, makinede tarayıcı açıkken ölçüldü, VisionC ise başka iş yokken; süre oranları yaklaşık (`results/t2t_kit_result.txt`). Bayt sayıları
  makineden bağımsızdır.

### Kromozom 21, bütün araçlar aynı makinede

İnsan kromozomu 21 (38 M baz). Bütün araçlar aynı makinede art arda ölçüldü: 2 çekirdekli sanal makine, makinede başka iş
yokken, 30 Aralık 2026. VisionC'nin ve JARVIS3'ün her seviyesi en az iki kez koşturuldu; tabloda en kısa süre var. Satırlar, en
yakın seviyeler yan yana gelecek biçimde dosya boyuna göre sıralı; VisionC satırları açılıp özgün diziyle karşılaştırıldı:

| Araç ve seviye | Bayt | bit/baz | Sıkıştırma | Bellek |
|---|---|---|---|---|
| VisionC `-0` (2 bit, desen aramaz) | 9.509.679 | 2,0000 | 0,2 s | 12 MB |
| VisionC `-1` | 8.260.447 | 1,7373 | 2,2 s | 43 MB |
| JARVIS3 -l 16 | 7.776.574 | 1,6355 | 12,7 s | 206 MB |
| JARVIS3 -l 26 | 7.425.925 | 1,5618 | 45,4 s | 3.960 MB |
| **VisionC `-2` (varsayılan)** | **7.387.885** | **1,5538** | **6,2 s** | **108 MB** |
| VisionC `-3` | 7.254.945 | 1,5258 | 12,4 s | 301 MB |
| JARVIS3 -l 33 | 7.228.868 | 1,5203 | 165 s | 1.294 MB |
| JARVIS3 -l 36 (en iyi seviyesi) | 7.208.796 | 1,5161 | 471 s | 5.338 MB |
| VisionC `-4` | 7.144.494 | 1,5026 | 63 s | 612 MB |
| **VisionC `-5`** | **7.133.955** | **1,5004** | **76 s** | **740 MB** |

- **`-2` ↔ JARVIS3 -l 26:** `-2`'nin dosyası %0,5 küçük; ~7 kat hızlı, ~37 kat az bellek. -l 16'dan %5,0 küçük, yaklaşık yarı
  sürede.
- **`-3` ↔ JARVIS3 -l 33:** `-3`'ün dosyası %0,36 büyük; ~13 kat hızlı, ~4 kat az bellek.
- **`-4` / `-5` ↔ JARVIS3 -l 36:** `-4` %0,89 küçük, ~7,4 kat hızlı, ~9 kat az bellek; `-5` %1,04 küçük, ~6,2 kat hızlı, ~7 kat
  az bellek.
- Öteki araçlar (bit/baz, sıkıştırma süresi, birer koşu): GeCo3 -l 8 1,5806 (84 s); NAF --level 22 1,7755 (27 s); zstd -19
  1,7752 (49 s); xz -9e 1,7757 (65 s); bzip2 -9 2,0590 (2,9 s). `-0` ve `-1`'in belleği seviye tablosundan.
- Ham satırlar, yavaş koşular dahil: `results/comparison.csv` (30 Aralık 2026 satırları).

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

Ham ölçümler `results/`'ta: VisionC `level_table_v021.txt`; JARVIS3 ve öteki araçlar `comparison.csv`, `t2t_kit_result.txt`,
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
| `-M bütçe` | Bellek bütçesi (`13.7G`, `14000M` ya da bayt; G ve M ikili birimlerdir: 1G = 2^30 bayt). Tablo boyları bütçeye sığacak en büyük değerlere çıkarılır; bütçe dizinin kendisini ve bütün tabloları kapsar. Verilmezse tablolar dizi boyuna göre seçilir; 268 M bazdan büyük dizide tablolar için baz başına ~0,75 bayt ayrılır (`-5`'te bütçe baz başına ~4,4 bayt, 2^31 bazdan uzun dizide ayrıca doğrudan tohum dizini: bütün insan genomunda gerçek bellek ~10,5 GiB; makinede bu kadar bellek yoksa `-M` ile küçültün, o zaman tohum dizini büyütülmez). `-1` ve `-2`'de tablolar sabittir; bütçe yetmezse hata verir. |
| `-q` | Sessiz: yalnız tek satır sonuç (`RESULT ...`). |
| `--help`, `--version` | Yardımı ya da sürümü yazar. Programın iletileri İngilizcedir. |
| `-H` / `-K` / `-T` | Bağlam tabloları / k=20 dizini / eşleşme tablosu bit sayısı (varsayılan: dizi boyuna göre, en çok 22). |

Sınırlar: girdi en fazla ~4,29 GB. Dizinin tamamı bellekte 2 bit/baz tutulur: baz başına ~0,25 bayt, üstüne seviyenin tabloları
(bütün insan genomu: `-0` 0,7 GiB, `-1` 0,8 GiB, `-2` 0,8 GiB, `-3` 1,0 GiB, `-4` 2,9 GiB, `-5` 10,5 GiB).

### Tarayıcıda

https://cuneytinan.github.io/VisionC/#tr aynı C programının WebAssembly'ye derlenmiş hâli, tek sayfa (`docs/index.html`; `src/web/build.py`
üretir). Aynı dosyaları yazar: sayfada sıkıştırılan dosya komut satırı programıyla açılır, tersi de geçerli. Chrome 159'da 92
dosya ve seviye birleşimi sıkıştırılıp geri açılarak denetlendi. Hiçbir şey yüklenmez: sayfanın güvenlik kuralı bütün ağ
isteklerini engeller; kaydedilen kopyası internetsiz de çalışır.

Yerel derlemeden iki ila beş kat yavaştır. İnsan 21. kromozomu, sıkıştırma, paylaşımlı bir sanal makinede tek koşu (Xeon 2,1 GHz):

| Seviye | C programı | Chrome |
|---|---|---|
| `-1` | 2,8 s | 15,2 s |
| `-2` | 8,2 s | 30,4 s |
| `-3` | 17,3 s | 34,8 s |
| `-4` | 77 s | 318 s |

Bir sekme en çok 4 GB bellek kullanabilir; çok uzun dizilerde daha düşük bir seviye ya da C programı gerekir, bütün insan genomu
`-5` ile sığmaz. Firefox'ta, Safari'de ve telefonda sınanmadı.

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
1,0 GiB.

`-0`…`-5` seviyelerinin böyle kalması amaçlanıyor; üst seviyeler ileride eklenebilir.

Bütün hesaplar sabit noktalıdır; log2, 2^x, bölme ve sıkıştırma eğrileri tamsayı algoritmalarıyla kurulmuş tablolardır. Bu
yüzden sonuç her yerde aynıdır. Dosya biçiminin ve modelin tam tanımı: `src/FORMAT.md` ve `src/visionc.c`.

## Doğrulama

- **Taşınabilirlik matrisi** (`src/test/portability.sh`): 13 derleme/mimari varyantı × 192 dosya; sıkıştırılmış dosyalar
  bayt bayt aynı ve hepsi doğru açılıyor. Ayrıca 2^20 bazdan uzun verilerde varsayılan yol (doğrulamalı aday ve desen seçimi)
  derleyici ve mimari varyantları arasında aynı dosyayı veriyor. Varyantlardan biri AVX2 yolunu temizleyicilerle koşar; bu
  yol düz C yoluyla aynı dosyaları yazıyor. 1.0'ın dosyaları 0.21'inkilerle aynı;
  0.16–0.21'in yazdığı dosyalar da açılıyor. Son sonuç: `results/portability_v1.0.txt`.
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
| `docs/index.html`, `src/web/` | Tarayıcı sürümü: üretilmiş sayfa; kaynakları ve üretme betiği |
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
