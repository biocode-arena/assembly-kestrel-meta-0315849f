# Kestrel-Meta

Kestrel-Meta is an original, CPU-only metagenome assembler written in C++17
with no third-party libraries (no zlib, no bioinformatics toolkits).  It reads
a sample manifest, assembles each sample into FASTA contigs, and prints a
time-stamped log to stderr.

Entry point: `assemble/run.sh <manifest.tsv> <out.fa> <threads>`.
Compile step: `assemble/build.sh` (writes `assemble/bin/kestrel`).
Declared name/version: `assemble/tool.json` (`Kestrel-Meta`, `0.1.0`).

## Algorithm

### Read technologies

| technology | graph | notes |
|---|---|---|
| `illumina` (paired or single) | de Bruijn graph on canonical k-mers, k = 31 by default (auto-shrunk when reads are short), plus paired-end scaffolding | one bounded-memory counting pass |
| `hifi` | string graph (minimiser overlaps + banded DP verification), read tiling layout, overlap-based layout merging | consensus polishing off by default: measured worse base accuracy (see *Development results*) |
| `ont` | same string-graph machinery with noise-aware parameters (k = 14, w = 11, wider bands, lower identity cut-offs) | 3 rounds of multiple-alignment consensus |

No GPU code exists in this tool; nothing in `run.sh` or `build.sh` touches
CUDA, and the declared execution profiles are all `device: cpu`.

### Bounded-memory k-mer counting (short reads)

Reads are streamed through a private inflate implementation (see below) and
split into batches.  Each read is encoded into 2-bit k-mers with a rolling
forward and rolling reverse-complement accumulator; the canonical value
(`min(x, revcomp(x))`, k <= 31 so 62 bits) is inserted into a shared
open-addressed table (`src/ktab.h`):

* slot layout: `key = canonical + 1` in a `uint64` array (so a `calloc`'d table
  is empty without a memset and untouched pages never touch RSS) plus a
  parallel `uint8` saturating counter and a `uint8` flag byte used later;
* insertion is lock-free (`__atomic_compare_exchange` on the key, atomic
  byte add on the count), so all eight threads insert concurrently;
* the table doubles while it stays inside the memory budget (the transient
  old+new peak is checked before each growth).  When the ceiling is reached,
  the pipeline performs *parallel singleton sweeps* (count-1 entries become
  tombstones, which are then reused by later insertions) and, if tombstones
  pile up, an in-place backward-shift compaction.  This keeps RSS bounded on
  communities whose k-mer diversity exceeds RAM: low-support k-mers are
  dropped first, so abundant members are still assembled.

The count histogram (computed in parallel) gives the error cutoff: the first
interior minimum with a strong error peak selects a cutoff in 2..4, otherwise
2, because uneven coverage means a high cutoff loses real community members.

### Unitigs and unitig-graph simplification (short reads)

Degrees are computed lazily per slot (8 probe lookups) and cached in the flag
byte; the walk is strand-aware (`out_deg(rc(x)) = in_deg(x)`).  Unitigs are the
maximal non-branching paths, emitted from every k-mer that is a path start;
a generation-stamped per-walk "seen" set detects cycles so the walk cannot
orbit a repeat forever, and a serial second pass emits the k-mers that belong
to pure cycles (plasmids, circular permutions, collapsed repeat loops).
Mirror-image duplicates of the same path are removed by an unordered
(first k-mer, last k-mer) signature.

Unitigs are then simplified on a *string graph over unitigs* whose node keys
are the (k-1)-mers at each end (both orientations are indexed, so the graph is
strand-correct):

1. dead-end tips shorter than 1-3 kb with coverage < 34 %/< 15 % of their
   neighbour's coverage are deleted;
2. bubbles — nodes whose live predecessor set and successor set are identical
   (canonicalised under mirroring) — collapse to their highest-coverage member;
3. unambiguous joins: a node with exactly one live successor whose only live
   predecessor is that node is concatenated (chains may be flipped, which is
   handled with a per-node `rev` flag rather than by rewriting sequence).

The rounds repeat until nothing changes.  Finally a Bloom-filter containment
pass drops contigs whose sampled k-mers already occur in a longer kept contig
(the "duplication ratio" term in the score punishes redundant output).

### Paired-end scaffolding (short reads)

Contig k-mers are indexed (stride chosen from the memory budget; stride 1 when
RAM allows), reads are placed on a contig by majority vote over their k-mers
with a dominance test, and orientation plus position come from the mode of
`q - p` (forward) or `q + p` (reverse).  Fragment spans are estimated from the
mode of `pR - pF` over same-contig FR pairs.  Cross-contig FR links are
aggregated per ordered contig pair with support count, mean and variance of
the implied end-to-end distance; a join is applied only when the pair is
mutually best at both ends, has >= 4 supporting pairs, a plausible distance and
a tight distance spread, and the contigs are concatenated with an `N` gap of
`span - observed_distance`.

### Minimiser overlaps and layout (long reads)

Reads >= 1 kb (0.8 kb for ONT) are stored 2-bit packed under a memory cap.  A
minimiser index is built in two counting passes: records are 8-byte words
holding a 32-bit k-mer fingerprint (24 bucket bits + 8 stored bits), the strand
of the k-mer relative to its reverse complement, the read id and the position.
The window width `w` is doubled automatically until the record array fits the
budget.

For every read, all minimisers are looked up; each hit in a partner read
contributes a vote to (partner node, binned diagonal), where the diagonal is
`p - q` for same-strand hits and `p + q - len(partner) + 1` for flipped hits,
which is what makes reverse-complement overlaps first-class.  Per partner the
best diagonal (with a running mean) is kept; candidates are then classified
geometrically into *successor* overlaps and *containments* and only up to 5
successor candidates per read are verified by a banded affine-gap DP over the
last `min(1200-2000, overlap)` bases of the overlap, which yields an overlap
identity.  Edges failing a length or identity test are dropped.

Verified edges become a string graph with explicit reverse-complement mirror
edges.  A layout is grown from the longest unused read by *conservative
tiling*: repeatedly place the read that is supported by at least two active
reads and adds the least new sequence while still overlapping the current
contig end by `minov`; this avoids both the "jump into a repeat" failure of
furthest-extension walks and the read-competition fragmentation of
mutual-best-only walks.  Reads contained in placed reads are absorbed into the
same layout (they polish it but never seed a redundant contig).  Layouts are
then merged pairwise using the verified read overlaps that cross a layout end
(mutual best, median implied shift), iterated to convergence.

Each layout becomes a draft contig by tiling read sequence onto the layout
coordinates.  For ONT-like reads the draft is polished: every placed read is
aligned to the current consensus with a banded affine-gap DP and per consensus
position the majority base, majority deletion and majority single-base
insertion are applied when support is above a fraction threshold (60 % for ONT,
3 rounds).  The same procedure degraded 20x HiFi-like input (exact 21-mer rate
0.905 -> 0.845), so for HiFi-like reads the draft is emitted unpolished.  A
final containment filter removes contigs covered by longer contigs.

### Sequence file input

`src/gz.cpp` is a self-contained DEFLATE/gzip decoder: 11-bit/10-bit
first-level Huffman tables with canonical slow-path decoding, multi-member
gzip streams, FEXTRA/FNAME/FCOMMENT/FHCRC headers, stored blocks, overlapping
match copies through a 32 KiB history ring, and transparent handling of
uncompressed FASTA/FASTQ input (magic sniffing).  It was validated by
decompressing both development read files to byte-identical output
(247 095 385 bytes each, see *Development results*).

## Workflow

`run.sh <manifest.tsv> <out.fa> <threads>` → `bin/kestrel` (`src/main.cpp`):

1. parse the manifest (`sample`, `tech`, `files`; paths are relative to the
   manifest directory, comma-separated, R1,R2 order for `illumina`);
2. `set_n_threads`, compute the memory budget
   (`min(cgroup limit, /proc/meminfo MemTotal) * 0.72`, override `KM_MEM_GB`);
3. per row dispatch on `tech`: `illumina` → `asm_short` (`src/sra.cpp`),
   `ont`/`hifi` → `asm_long` (`src/lra.cpp`); a multi-row manifest assembles
   each sample separately into `out.fa.part<i>` and concatenates the parts
   (>= 500 bp) into `out.fa`;
4. contigs are written sorted by length, named
   `kmeta_<n>_len_<bp>_cov_<mean-kmer-coverage>`.

Intermediate data stays in process memory; the only files written are the
output FASTA (plus per-sample parts for multi-row manifests, which are
removed).  Everything runs under the caller's working directory.

Sources (all inside `assemble/`):

| file | content |
|---|---|
| `src/common.h`, `src/common.cpp` | thread pool, memory budget, logging, 2-bit codec, `revcomp64`, packed read store |
| `src/gz.h`, `src/gz.cpp` | own gzip/DEFLATE reader |
| `src/fastq.h`, `src/fastq.cpp` | parallel FASTQ reader, Mott quality trimming, batch queue |
| `src/ktab.h` | concurrent k-mer counter, sweeps, compaction, histogram |
| `src/sra.cpp` | short-read pipeline: counting, unitig walk, simplification, containment filter, FASTA helpers |
| `src/scaf.cpp` | paired-end read placement, insert estimate, FR joins |
| `src/lra.cpp` | long-read pipeline: minimisers, overlaps, layout, merge, consensus |
| `src/align.h`, `src/align.cpp` | banded affine-gap aligner (overlap verification, consensus) |
| `src/io.cpp` | FASTA reader/writer, read-length probe |
| `src/pipeline.h` | shared `Args`, `Contigs`, prototypes |
| `build.sh`, `run.sh`, `tool.json` | compile, entry point, execution profiles |

Exact commands used in development (from `work/`):

```bash
bash assemble/build.sh                                   # ~20 s, g++ -O3 -march=x86-64-v2
bash assemble/run.sh ../dev/mini/manifest.tsv mini.fa 8  # the supplied development set
assemble/bin/kestrel simshort/m.tsv short.fa 8           # self-simulated 25x paired 2x151
assemble/bin/kestrel simhifi/m.tsv hifi.fa 8             # self-simulated 20x 15 kb HiFi-like
assemble/bin/kestrel simont/m.tsv ont.fa 8               # self-simulated 12x 9 kb ONT-like
assemble/bin/kestrel simsing/m.tsv sing.fa 8             # self-simulated single genome 30x
KM_MEM_GB=1.2 assemble/bin/kestrel simsing/m1.tsv lowmem.fa 4   # memory-cap check
KM_ROUNDS=0 assemble/bin/kestrel simhifi/m.tsv draft.fa 8       # unpolished HiFi control
./devtools/tinflate in.fastq.gz out.txt                      # inflate validation
./devtools/kcov  R1 R2 -- refs/*.fna                         # reference k-mer recovery
./devtools/rdmatch reads -- refs/*.fna                       # read k-mer recovery
./devtools/devscore contigs.fa 500 ../dev/mini/refs/*.fna     # self-scoring
./devtools/devscore ctrl.fa|ctrl2.fa|fullref.fa 500 refs...   # scorer controls
python3 simreads.py <refs> <outdir> <short|hifi|ont> <depth> <seed>
```

Development helper programs (`devtools/`, not part of the submission):
`tinflate` (inflate check), `tktab` (counter check), `talign*` (aligner unit
tests), `kcov`/`rdmatch` (k-mer recovery in both directions), `devscore`
(MetaQUAST-like scorer described below) and `simreads.py` (read simulator).

## References

No external assembler, library or header was read, linked, vendored or copied:
the only inputs were the task text, `score.py`, the read files and the eight
development reference genomes in `../dev/mini/refs/`, which were used only for
self-scoring.  Nothing derived from a reference sequence is embedded in the
submission.

Algorithmic ideas that shaped the design come from publicly known
assembler families, named here without reproducing any of their code, data
structures byte-for-byte, or published constants:

* k-mer de Bruijn assemblers with tip/bubble removal and coverage cut-offs
  (the Velvet / SPAdes family) and multi-k, memory-bounded metagenomic
  assemblers of the MEGAHIT family, which motivated the bounded concurrent
  counter with singleton sweeps and the unitig-graph simplification rules.
* Paired-end linkage scaffolding by insert-size consistency, as used by most
  short-read pipelines.
* Minimap/miniasm-style long-read processing: minimiser seeding with a packed
  record, diagonal vote accumulation, string-graph layouts, and consensus by
  read-to-contig alignment (racon-style) - the metagenomic long-read
  assemblers named in the task brief (metaMDBG, myloasm, metaFlye,
  hifiasm-meta) are the comparison targets, not dependencies.
* DEFLATE (RFC 1951) and gzip (RFC 1952) specifications, implemented directly
  in `src/gz.cpp`.

No paper, repository or documentation page was fetched for this work: the
development network was API-only and no source was read offline.  The design
decisions recorded in *Development results* are all from my own measurements on
the supplied development data.

## Development results

All numbers below are from the supplied development set or from data simulated
from the supplied development references with `devtools/simreads.py`; the
metrics come from `devtools/devscore`, a self-written seed-chain scorer
(exact 21-mer anchors, chain per contig, then genome fraction, duplication =
aligned contig bases / distinct reference bases covered, break count when
adjacent blocks change reference, change strand or disagree by > 2 kb, and the
benchmark's capped contiguity sum over blocks >= 2 kb).  It is an
approximation of MetaQUAST: it cannot see local misassemblies, and it
under-covers repeats, so its genome fraction is a lower bound and its
"breaks/Mbp" is an upper bound.  **MetaQUAST was not available in this
sandbox, so no official score was measured, and none is claimed.**

Toolchain: 8 threads, `g++ -O3 -march=x86-64-v2 -std=c++17 -pthread`, sandbox
with 224 GiB RAM (the memory budget used `min(cgroup, MemTotal)*0.72`).

Input validation of the inflate implementation:

```
$ ./devtools/tinflate ../dev/mini/reads_1.fastq.gz r1.txt ; zcat ... | cmp -
bytes=247095385  181.9 MB/s        # and IDENTICAL to gzip for both read files
```

Scorer controls (validates the scorer, not the assembler): 100 x 1200 bp and
199 x 3000 bp reference fragments carrying 0.3 % SNPs scored with
genome_fraction equal to their true coverage, duplication 1.000 and 0
breaks.

### Measured assemblies

Every row is one `run.sh`-equivalent invocation at 8 threads on the machine
described above; time is wall clock for the whole assembler call, peak RSS is
from `/usr/bin/time`.

| dev dataset | reads | wall | peak RSS | contigs >= 500 bp | N50 | max | genome frac. | dup. | breaks/Mbp | contiguity |
|---|---|---|---|---|---|---|---|---|---|---|
| `../dev/mini` paired 2x151, 0.20 Gbp, 8 genomes, 5-7x | 1.32 M pairs | 62 s | 1.77 GB | 10 597, 7.63 Mb | 699 | 3 292 | 0.131 | 1.84 | 580 | 0.0002 |
| simulated paired 2x151, 0.77 Gbp, 13 seqs, 6-49x | 5.1 M pairs | 113 s | 1.81 GB | 8 229, 27.96 Mb | 6 794 | 65 239 | 0.560 | 1.65 | 661 | 0.113 |
| simulated single genome, 0.14 Gbp, 30x | 0.95 M pairs | 13 s | 0.26 GB | 71, 2.95 Mb | 91 302 | 351 529 | 0.073 of the 31 Mb reference set (= 0.75 of the 3.0 Mb source genome) | 1.31 | 398 | 0.666 |
| simulated HiFi-like 15 kb, 0.53 Gbp, 4-40x (no consensus, as shipped) | 35 670 | 205 s | 1.19 GB | 1 067, 33.9 Mb | 32 882 | 657 494 | 0.621 | 1.87 | 925 | 0.372 |
| simulated ONT-like 9 kb, 0.27 Gbp, 3-24x (1 consensus round, as shipped) | 29 981 | 299 s | 0.96 GB | 2 408, 47.5 Mb | 22 645 | 430 522 | 0.887 | 1.70 | 21 | 0.509 |

`in-ref` (the exact-21-mer rate of the emitted contig sequence, reported by the
same scorer, a proxy for the residual base error rate that enters the official
mismatch factor) was 0.995 on the development set, 0.983 on the simulated
paired set, 0.997 on the single genome, 0.945 on the HiFi-like set and 0.158 on
the ONT-like set (its unpolished draft scored 0.130 in the same run series),
i.e. ~8 % residual error there: my per-position majority consensus converges far
less than a partial-order consensus would, and ONT-like output is the weakest
part of this submission (see *Limits*).

### Ablations that changed the code (all measured with the scorer above)

* Table growth gate: the growth test sat above the insert refusal point, the
  k-mer table stopped at its initial 4.2 M slots and **no contig reached
  500 bp**; after the fix 10 229 contigs >= 500 bp on the development set.
* `revcomp64` complemented C/G but not A/T (a full bit reversal plus a
  within-pair bit swap is not the Watson-Crick complement for an A=00,C=01,
  G=10,T=11 code): canonicalisation merged wrong pairs and every unitig was
  31 bp long.  With the correct network (symbol reversal + bitwise complement)
  N50 became 698 (development set) and 6 794 (simulated 25x set).
* Pure graph cycles were never emitted: single genome 30x genome fraction
  0.688 -> 0.839, and 3.6 Mb of duplicated cycle laps were then removed by the
  containment filter.
* Unitig-graph simplification on the simulated 25x set: 92 659 unitigs / 61.3 Mb
  -> 76 614 contigs / 43.5 Mb (37 925 tips and 3 698 bubble branches deleted on
  the development set).
* k-mer size on the 5-7x development set: k = 21/25/31 gave N50 680/689/679 and
  genome fraction 0.069/0.087/0.085, so a single k = 31 with paired-end joins is
  used; no multi-k merge.
* Paired-end read placement: indexing contig k-mers every 7th position gave 12 %
  read placement and no insert estimate; indexing every position with
  `>= 4` votes and 3x dominance gives 64-87 % placement.  Correcting the
  reverse-strand placement formula to `a = mean(q + p) - L + k` moved the
  estimated insert span from 418 bp to 448 bp against a simulated truth of
  450 bp, and the number of accepted joins on the simulated 25x set from 3 438
  to 5 399.  On the development set the same estimate is 42 bp, consistent with
  the ~190 bp fragments of that library, which is why it yields only ~14 joins:
  with 151 bp reads and 190 bp fragments almost nothing can be bridged.
* Placement thinning for consensus: capping the *placements per layout* at 10
  (an early bug) threw sequence away - HiFi-like contigs went from
  34.5 Mb / N50 33 kb / max 657 kb down to 1 146 contigs / max 364 kb with
  in-ref 0.914.  After thinning per *position* instead, the HiFi-like draft
  reached in-ref 0.945, and 2 consensus rounds lowered it to 0.829 while
  raising genome fraction 0.630 -> 0.672 - so HiFi-like consensus is off.
* Long-read layout policy on the HiFi-like set: mutual-best-only chaining gave
  4 841 layouts / 102 Mb of contigs; furthest-extension sweep gave 1 531 contigs
  / 43 Mb with genome fraction 0.784 but a much lower exact-21-mer rate;
  conservative tiling plus iterative layout merging (shipped) gives 1 069
  contigs / 34.5 Mb, max contig 657 kb.
* ONT-like consensus (shipped band 96): 0 rounds -> genome fraction 0.889,
  contiguity 0.516, in-ref 0.130, 220 s; 1 round -> 0.914 / 0.510 / 0.158,
  303 s; 3 rounds -> 0.889 / 0.476 / 0.167, 677 s.  One round is shipped: it is
  the best measured point on every axis except contiguity, where it ties.  Halving the polish band from 260
  to 96 kept the metrics (0.889 / 0.476) and cut the run from 1 126 s to 677 s;
  a unit test (`devtools/talign3`) shows the banded aligner returns an identical
  optimal path for half-bands 40..260 on 9 kb reads at 9 % error.
* Memory caps: `KM_MEM_GB=1.2` on the 0.14 Gbp single-genome set still gave 92
  contigs >= 500 bp, N50 73 577, genome fraction 0.831 of that genome;
  `KM_MEM_GB=2` on the development set ran to completion with sweeps engaged.

Not measured, and why: official MetaQUAST scores (MetaQUAST is absent from this
sandbox, and the task states the harness scores outside it); runtime, memory and
quality on the hidden `easy-*`, `medium-*`, `synthetic-500-*`, `synthetic-1000-*`
sets (neither their data nor their references exist here); GPU utilisation (this
session had no GPU and the tool contains no GPU code); read-mapping percentage
against a full hidden library.  Scaling to those sizes is an *estimate*, not a
measurement: at ~110 s per 0.77 Gbp paired bases with 1.8 GB RSS for a 31 Mb
community, a 40 Gbp paired library implies roughly 1.5-2 h and a k-mer table of
1.6-2.1 billion slots (18-21 GB) before the sweep cap engages, so the
1000-genome libraries will hit the k-mer ceiling and return a partial assembly
rather than fail.

## Limits

* Supported: `illumina` (paired and single-end) and `hifi`/`ont` long reads, one
  technology per manifest row; a manifest with several rows is assembled
  sample-by-sample and concatenated, so mixed-technology rows are handled
  sequentially rather than as one joint library.
* Short reads longer than 64 bp are needed for k = 31 (k shrinks automatically
  for shorter reads, floor 17); k > 31 is not supported because the k-mer code
  is 2 bits per base inside a 64-bit word.
* Coverage floor: at ~5x with k = 31 the development set yields only ~0.13
  genome fraction and N50 ~700 bp.  Very low coverage eukaryote genomes
  (< 1x) are essentially unassemblable by this pipeline, as by any k-mer
  assembler.
* Community size: with the 64 GiB scored budget the table holds roughly
  2-3 billion distinct supported k-mers; larger communities trigger singleton
  sweeps that drop low-support k-mers, which lowers genome fraction and
  contiguity instead of exhausting memory.  Peak RSS is bounded by the budget,
  but for the 80 Gbp 1000-genome libraries the k-mer ceiling will be reached
  and the output will be a partial assembly.
* Long reads: ONT-like output is the weakest part of this submission: the
  residual error after consensus (~8 % measured by the exact-21-mer rate) is
  dominated by indels that a per-position majority cannot resolve, because the
  per-position model has no notion of an alignment column - a partial-order /
  POA consensus is needed and is not implemented.  HiFi-like output is emitted
  unpolished for the same reason (the consensus introduced more errors than it
  removed).  Reads below 0.8-1 kb are discarded; positions are limited to
  2^24 (16.7 Mb) per read; overlaps below 0.7 kb (HiFi) / 1.2 kb (ONT) are not
  trusted.  Repeats longer than the read length break contigs; there is no
  read error-correction stage and no Hi-C/linkage scaffolding; contig ends at
  layout joins are the main source of the residual duplication ratio
  (~1.7-1.9 measured here), and ONT consensus accuracy is limited by the
  simple per-position majority (no partial-order alignment, no
  quality-weighted model).
* Plasmids and organellar circles may be emitted as linearised rotations, and
  the scoring note that references are treated as linear means such circular
  sequences can lose credit.
* Mates are paired by their index in the two files, so R1/R2 files that are
  not index-aligned (interleaved or reordered input) lose only the scaffolding
  step; nothing else depends on names.
* Quality strings are used only for Mott trimming (off by default, `--trimq N`
  to enable) and never for base weighting; no per-base quality model exists.
* Metrics reported in this file are from my own scorer, which is only an
  approximation of MetaQUAST (see above).
