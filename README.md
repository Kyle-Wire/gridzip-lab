# gridzip-lab

Experiments on one idea: **store data as coordinates on a grid of learned
"functions"**, and see how small it gets once every byte of the map is paid for.

Each grid cell is a function of two earlier cells: `cell(k) = cell(a) + cell(b)`.
Cells are learned by repeatedly merging the most frequent adjacent pair. This is
byte-pair encoding, the same way GPT-style models split text into tokens. A file
becomes a list of coordinates, and the coordinates are then arithmetic-coded.

## Rules every result follows

- **The map counts.** Each learned cell costs two fixed-width coordinates,
  unless the experiment says the map is pre-shared.
- **Lossless, and checked.** v1 runs a real arithmetic encoder and decoder, and
  asserts that the round trip restores the file byte for byte. v2 and v3 report
  the exact adaptive code length (the sum of −log₂ p as the model learns
  online), which that same coder reaches to within a few bytes.
- **Fixed baselines.** Every table shows gzip -9, bzip2 -9 and xz -9e on the
  same bytes.

## Versions

| Version | How coordinates are coded |
|---|---|
| v1 (`src/gridzip.py`) | by how often each cell has appeared so far |
| v2 (`src/exp1b.py`, `src/enwik.py`) | conditioned on the previous cell, falling back to v1 |
| v3 (`src/v3.py`) | conditioned on the last K cells (K up to 4), blended from long contexts down to short ones (PPM style) |
| v3.1 (`src/v31.py`) | v3 plus a learned online mixer over context lengths |
| v4 (`src/v4.py`) | a bitwise context-mixing compressor (byte contexts, words, long matches) plus **grid-location contexts**: the longest grid cell ending at the last byte, found causally with an Aho-Corasick automaton. Real encoder and decoder |
| v5 (`src/v5.py`) | v4 plus a **spatial map**: cells are placed so that cells used in similar ways share a region, and nearby regions become context |

## Results

Sizes in bytes, with the map always included. gzip, bzip2 and xz are run on
the same bytes, except the 100 MB row, where the figures come from Matt
Mahoney's Large Text Compression Benchmark (mattmahoney.net/dc/text.html).

### enwik8 (Hutter Prize data)

| Compressor | 1 MB | 10 MB | 100 MB |
|---|---|---|---|
| gzip -9 | 355,791 | 3,688,458 | 36,445,248 |
| bzip2 -9 | 281,323 | 2,916,026 | 29,008,736 |
| xz -9e | 290,732 | 2,720,256 | 24,703,772 |
| 7zip PPMd (from the benchmark) | not run | not run | 21,197,559 |
| Grid v2 | not run | not run | 29,638,696 |
| Grid v3 (512 cells, 4 cells of context) | 266,346 | 2,420,606 | not run |
| v4, bytes only | 243,008 | 2,339,828 | 22,548,741 |
| v4 + grid (1,024 cells) | 241,215 | 2,320,451 | **22,284,286** |
| v5 + learned spatial map (16 regions) | 243,270 | **2,307,970** | **22,175,978** |
| v5 + random map (control) | 244,868 | 2,320,100 | not run |

The 1 MB column for v4 and v5 differs slightly: the v5 rows add the grid's map
cost (about 2.6 KB) and use an untuned mixer.

### What the grid is worth on top of a strong byte model

| Data size | Grid saving | Learned spatial map, extra saving | Random map |
|---|---|---|---|
| 1 MB | 0.6% | 0.2% | +0.4% (worse) |
| 10 MB | 0.8% | 0.5% | 0.0% |
| 100 MB | 1.2% | 0.5% | not run |

Both signals grow with data. The random-map control shows the gain comes from
the **arrangement** of the grid, not from simply having more contexts.

### Reorganise, then compress: BWT on grid coordinates (`src/bwt.py`)

A negative result. On 1 MB of enwik8, the Burrows-Wheeler transform followed
by move-to-front and context coding gives 287,415 B on bytes. On grid
coordinates it gives 291,201 B (256 cells), 298,442 B (1,024) and 312,596 B
(4,096). The BWT and the grid exploit the same structure, so stacking them adds
nothing, and the larger alphabet makes the reordered output harder to code.
The inverse transform is verified at every grid size.

### v6: the map at two zoom levels (`src/v6.py`)

At 1 MB it is slightly worse than v5: 244,232 B (16 coarse / 128 fine regions)
against 243,270 B, because the larger map costs more and the mixer has more to
learn. At 10 MB it helps: 2,303,247 B against v5's 2,307,970 B (−0.2%).

### Which geometry of the grid? (`src/geometry.py`, `src/em_map.py`, `src/emeans_map.py`)

All rows at 10 MB, 1,024 cells, 16 regions, map cost included.

| Map | Size |
|---|---|
| k-means on PCA coordinates (v5) | **2,307,927** |
| literal coordinate grid in PCA space (3 axes × 3 bins) | 2,312,498 |
| coordinate grid, 2 axes × 4 bins | 2,314,169 |
| coordinate grid, 4 axes × 2 bins | 2,314,813 |
| Laplacian eigenmaps (manifold learning), then k-means | 2,313,945 |
| Laplacian coordinate grid, 4 axes × 2 bins | 2,315,245 |
| random regions (control) | 2,320,100 |

Clusters that follow the data's own shape beat an axis-aligned coordinate grid
and the manifold embedding. At 1 MB, EM (Gaussian mixtures, soft membership)
and e-means (arXiv 2611.09501) match k-means to within 0.02%, even though
e-means reaches 3% lower clustering error. Only 68 of 1,280 cells have a real
second region. The clustering algorithm is not the bottleneck; the features
being clustered are.

### v7: symmetry (quotient) contexts (`src/v7.py`)

Contexts are computed on each byte's orbit under a symmetry group: letter case
is swapped, and the ten digits are permuted. At 10 MB on top of v6: case only
gives 2,301,768 B (−0.06%), and case plus digits gives **2,296,319 B (−0.30%)**,
the best 10 MB result for that engine. At 1 MB, case alone hurts (+0.2%).
On all of enwik8, v7 gives **22,048,955 B**.

### Engine upgrades: v8, v9, v10

| Engine | What changed | 1 MB | 10 MB |
|---|---|---|---|
| v7 | grid + two-zoom map + symmetry | 244,058 | 2,296,319 |
| v8 | 16M-slot tables, more byte contexts (order 5 and 8, sparse, markup), 3 mixers plus a final mixer, 2 SSE stages | 237,689 | 2,201,795 |
| v8 + code-length map | cells clustered by what byte follows, minimising cross-entropy | 238,524 | 2,202,564 |
| v9 | fast and slow estimates per context; decaying mixer learning rate | 226,338 | **2,108,842** |
| v10 | v9 + topic specialists: cells clustered by which passages they co-occur in; a running vote picks the topic, which selects a 4th mixer | 225,763 | running |

The v9 and v10 1 MB figures exclude the map cost (about 4.3 KB). The
code-length map keeps 92% of the exact cell's information in 64 regions (3.47
against 3.15 bits per byte, with 5.06 for no context), yet adds nothing in v8:
the exact cell is already a context there, so the map is redundant.

### Grafted into lpaq1, a mature compressor (`lpaq1g/`)

lpaq1 is Matt Mahoney's "lite paq" (GPL). With the graft switched off, it
reproduces lpaq1 byte for byte. Sizes include the map (4,319 B, plus 640 B for
topics). Every full-size run was decoded and compared with the original.

| lpaq1 -9 plus | 1 MB | 10 MB | enwik8 (100 MB) |
|---|---|---|---|
| nothing (original) | 226,908 | 2,122,364 | 19,755,948 |
| grid location | 229,718 | 2,112,803 | 19,620,916 |
| + spatial map | 227,981 | 2,097,388 | 19,509,152 |
| + symmetry | 227,021 | 2,087,990 | **19,456,911 (−1.5%)** |
| + topic specialists (16) | not run | **2,083,294** | **19,395,627 (−1.8%)** |

At 1 MB the map costs more than it saves; from 10 MB on it pays for itself.
Context on the enwik8 ladder (Mahoney's benchmark): drt|lpaq9m 17,964,751;
paq8hp12 16,230,028; paq8px 15,849,084; cmix 14,623,723.

### Structure specialists and pretraining (lpaq1g, `GFLAGS` bit 16, `PRIMER`)

**Structure specialists:** a small tracker of where we are on a wiki page:
prose, XML tag, `[[link]]`, `{{template}}`, table line, heading, list,
`&entity;`, URL, or header line. It joins two contexts and selects the mixer's
weights. Giving each topic × structure pair its own weights spreads training
too thin, so with `MIXSEL=1` structure picks the mixer and topics stay as
contexts.

| lpaq1g on | flags 15 | + structure (`MIXSEL=1`) |
|---|---|---|
| 10 MB | 2,078,335 | 2,059,112 (−0.9%) |
| enwik8 | 19,390,668 | **19,195,084 (−1.0%)** |

**Pretraining:** before coding, a primer is run through the model on both
sides. It must ship with the decompressor, so its cost is its compressed size.

| Primer (cost) | 1 MB | 10 MB | enwik8 |
|---|---|---|---|
| none | 221,490 | 2,059,112 | 19,195,084 |
| cmix `english.dic` (122,140 B) | 213,095 | 2,033,523 | 19,157,849 |
| WikiText-2 valid (233,546 B) | 212,213 | 2,043,533 | not run |

Pretraining helps, by 8 to 37 KB, and the in-domain word list beats general
English once there is enough data. It never repays its own cost. It pays only
when the primer is already shipped for another reason, as in cmix, where the
dictionary also drives word replacement. That matches experiment 3: a broad
head start fades as the model learns the real data.

### Two-layer ("neural") mixer (lpaq1g, `MIX2=1`)

Four first-layer weight sets, each selected by its own context: lpaq1's
order and match context (times structure); the partial byte; the last byte ×
bit position; and match length × structure. A final mixer, selected by the
partial byte × structure, combines them. With `MIX2` unset, the output is
identical to before.

| 10 MB, `GFLAGS=31 MIXSEL=1` | Size |
|---|---|
| single mixer | 2,059,112 |
| two-layer mixer | **2,034,518 (−1.2%)**, round trip verified |

### Ideas from nature (lpaq1g): immune memory, multi-scale, learned regimes

All rows on 10 MB of enwik8 with the best settings (`MIX2=1 MIXSEL=1`).

| Variant | Size | Change |
|---|---|---|
| baseline (`GFLAGS=31`) | 2,034,518 | baseline |
| + immune memory (`IMMUNE=1`): after a surprise, remember "context → byte"; hits reinforce it, misses decay it | 2,032,630 | −0.09% |
| + multi-scale (`GFLAGS` bit 64): sentence-level (first word, word count) and section-level (last heading) contexts | **2,017,466** | **−0.84%** |
| learned regimes (`REGIME=10`): online k-means over a decaying profile of byte classes, used in place of the hand-written structure tracker | 2,036,292 | +0.09% |

The learned regimes lose to the hand-written tracker, so the hand-written
rules carry knowledge the byte-class profile does not.

**Champion, enwik8:** chain order + `GFLAGS=95 MIX2=1 MIXSEL=1 IMMUNE=1` gives
18,584,807 B, plus the map (4,959 B) and the permutation (18,750 B):
**18,608,516 B, −5.8% against lpaq1.** The archive was decoded and compared
with the input.

### Reference-based coding (lpaq1g, `REFMODEL=1`)

This borrows from genomics: align each article to a relative and code only
what differs. A second match model looks only inside the previous article,
which in chain order is the closest relative, so no reference index is
stored.

| 10 MB, best settings | without | with reference model |
|---|---|---|
| original order | 2,034,518 | 2,033,894 (−0.03%) |
| chain order | 2,078,584 | 2,078,108 (−0.02%) |

Close to a null result. lpaq1's match model already jumps to the most recent
repeat, and after reordering that is usually in the neighbouring article.
(The chain-order slice is a different set of articles, so its absolute size
is not comparable with the original-order slice.)

### Evolution of contexts (`src/evolve.py`, `GENOME`)

A genome is a list of genes, and each gene is one context: which of the last 8
bytes to read, plus any of the grid cell, map regions, word, previous word,
page structure, topic, folded bytes or link depth. Fitness is the compressed
size of 2 MB. Each generation keeps the elite and breeds the rest by
tournament, crossover and mutation. Every generation's best is checked on a
held-out 2 MB slice. Log: `results/evolve.json`.

| 2 MB slices, `MIX2=1 MIXSEL=1` | Training | Held out |
|---|---|---|
| lpaq1-like genome | 441,981 | 453,057 |
| hand-designed genome (our contexts) | 428,701 | 438,440 |
| evolved, 20 generations × 24 | 426,843 (−0.43%) | 436,566 (−0.43%) |

The gain on held-out data equals the gain on training data, so evolution
learned general rules rather than its slice. Every feature family we designed
survived selection: grid cell, map regions, folding, topic, structure and link
depth. Evolution also found contexts we had not tried: a skip context over
bytes 1, 2, 3 and 6; folding over a gappy six-byte window; the grid cell with
the previous cell and the previous word; and the word with link and template
depth.

### Speciation: an island model (`src/speciation.py`)

Three populations of 12 evolved in their own 1 MB habitats (prose-heavy,
markup-heavy, table-heavy), with the best organism migrating around the ring
every 3 generations. The multi-scale features were available as genes.

| Champion of → scored in | prose | markup | table | held-out 2 MB |
|---|---|---|---|---|
| prose island | 228,591 | 190,433 | 231,312 | **434,064 (−1.0% vs hand)** |
| markup island | 228,591 | 190,433 | 231,312 | 434,064 |
| table island | 229,222 | 190,504 | 231,461 | 434,595 |
| hand-designed | 229,907 | 191,620 | 232,994 | 438,440 |
| hybrid (genes merged greedily) | not scored | not scored | not scored | 434,330 (−0.9%) |

**No niche specialists emerged.** Migration carried one genome to both the
prose and markup islands, and the table island's own species is no better in
its home habitat. One generalist outcompeted everywhere: the text kinds share
more structure than they differ. Still, the island model found a better
genome than the single population (−1.0% against −0.43% held out). It used the
new multi-scale genes: section heading with fine-map regions, and sentence
start with topic and word.

### Batch compression: chunks, then compress again

| 10 MB of enwik8, lpaq1 | Size |
|---|---|
| whole file at once | 2,122,364 |
| ten 1 MB chunks, each compressed alone | 2,379,861 (+12%) |
| those compressed chunks, compressed again by lpaq1 | 2,382,888 (bigger) |
| …or by xz | 2,380,044 (bigger) |

Compressed output looks like noise, so a second pass cannot shrink it, and
splitting costs each chunk the context of the others. The version that works
keeps raw chunks and **reorders** them (see Curriculum below), then
compresses once.

### The "screenshot" as a two-part code (`src/twolayer.py`)

Layer A is the text lowercased (lossy on its own). Layer B is one case bit per
letter, coded afterwards with A fully known, including the future.

| 10 MB | Size |
|---|---|
| layer B, past-only context | 86,129 |
| layer B, **with future context** | 49,650 (−42%) |
| layer A with the best engine | 2,011,726 |
| **A + B** | 2,061,376 |
| one pass on the original, best engine | **2,034,518** |

A negative result. Seeing the future makes the case bits 42% cheaper, but the
one-pass model already pays only 22,792 B for case (2,034,518 − 2,011,726):
about 0.48 bits per capital letter, against 1.05 for the two-part code. Case
and letters help predict each other, and splitting them loses that. A two-part
code wins only when its layers are close to independent, which is why it suits
images (coarse then fine) better than text.

### enwik9 (1 GB, the Hutter Prize file)

| | enwik9 |
|---|---|
| lpaq1 -9 | 164,508,919 |
| lpaq1g, grid + map + symmetry + topics (`GFLAGS=15`) | **161,433,444** (−1.9%, map included; decode verified) |

### Curriculum: reorder the articles (`src/reorder.py`)

cmix ships an article order for enwik9. Here our own geometry picks the
order: each of enwik8's 12,346 articles becomes a TF-IDF vector over grid
cells, reduced with SVD, and articles are arranged so neighbours are similar.
The decoder needs only the permutation, at most log2(N!) bits = 18,750 B,
counted below.

| Order | lpaq1 | Net change |
|---|---|---|
| original | 19,755,948 | baseline |
| sorted by topic (64 clusters) | 19,543,338 | −1.0% |
| nearest-neighbour chain | 19,513,523 | **−1.1%** |
| random (control) | 19,957,970 | +1.0% |
| chain + lpaq1g (grid, map, symmetry) | 19,212,282 | −2.6% (19,235,351 with map and permutation) |
| chain + lpaq1g + topic specialists | 19,170,935 | −2.8% (19,194,644 with map, topics and permutation) |
| chain + lpaq1g + structure specialists (`GFLAGS=31`, `MIXSEL=1`) | 18,967,892 | **−3.9%** (**18,991,601** with map, topics and permutation; decode verified) |

The two gains stack almost exactly: 1.5% from the contexts and 1.1% from
ordering. The best row was decoded and the article order inverted, and the
result is byte-identical to enwik8. The random control shows the original order already holds useful
locality, and placing related articles side by side adds another 1%. This is
experiment 3's lesson in a compressor: what an online learner sees next to
what changes how well it specialises.

### Can position alone hold data? (`src/positional.py`)

89,619 bytes of random data were hidden purely in the **order** of 109,056
distinct words, without changing any letter, and recovered exactly. It isn't
free: the words plus the hidden data cost 346,608 B, against 315,051 B for
coding the word set efficiently and storing the payload as plain bytes. The
reverse is the useful part: when order doesn't matter, sorting reclaims it.
The same words take 438,008 B shuffled and 225,432 B sorted with set-aware
coding.

### Early results (WikiText-2 and flood/heat docs)

Sizes in KB, map included.

| Data | gzip | bzip2 | xz | v1 | v2 |
|---|---|---|---|---|---|
| English Wikipedia, 500 KB | 161 | 126 | 138 | 160 | 138 |
| Flood/heat docs, 98 KB | 37 | 32 | 34 | 41 | 35 |
| Random bytes, 500 KB | 500 | 503 | 500 | 500 | not run |
| Sparse bits, 1% ones (true minimum 40) | 55 | 48 | 49 | 40 (no grid) | 40 (no grid) |

## Surprise score (`surprise/`)
A per-house "unlike its neighbours" score in bits, built on `codelen`: each house's modelled readings (FloodSim's
deepest water around it, storm by storm) are coded with a neighbour mixture, and the score is the extra bits over a
typical house. Real South Street block (1,062 houses): round trip exact, odd houses cluster (95th percentile 12.4 bits
vs 5.3 shuffled). Synthetic street with three planted lots: the back-yard low spot is first by 6 bits; the other two
plants left the modelled water unchanged, so the protocol's P1–P3 fail. `surprise/PROTOCOL.md`, `surprise/FINDINGS.md`.

## Experiment 3: kid to PhD (`src/exp3.py`)

A small byte-level transformer (0.9 M parameters, 4,000 steps) is trained five
ways on the same budget: broad only, narrow only, broad then narrow, mixed, and
narrow then broad. Each is scored by bits per byte on held-out flood/heat docs
and on held-out Wikipedia, which is the size a model-driven compressor would
produce. Three seeds per condition (`results/exp3_results.jsonl`).

| Training order | Flood/heat docs | Wikipedia |
|---|---|---|
| broad only | 4.308 ± 0.011 | 1.950 ± 0.006 |
| narrow only | **1.945 ± 0.007** | 4.014 ± 0.038 |
| broad then narrow ("kid → PhD") | 2.442 ± 0.017 | 2.487 ± 0.014 |
| mixed throughout | 2.279 ± 0.004 | 1.999 ± 0.005 |
| narrow then broad | 3.734 ± 0.050 (best mid-run 2.530) | **1.936 ± 0.015** |

Bits per byte, mean ± standard deviation over 3 seeds; lower is better.

- For one field, the pure specialist wins, by a wide margin and on every
  seed.
- "Kid → PhD" forgets: its Wikipedia score drops from 1.95 to 2.49, and it
  still trails the specialist on the field.
- Mixed throughout is the best all-rounder, close to the best on both.
- Narrow then broad edges broad-only on Wikipedia (1.936 vs 1.950), but the
  gap is about one standard deviation with 3 seeds. Not established.

The setting is small: a 0.9 M-parameter model with plenty of field text for
its size. These lessons carried into the compressor: mixed specialists
(topic and structure specialists), order matters (curriculum reordering),
and a broad head start fades (pretraining did not pay).

## Experiment 4: transformer on grid tokens (`src/exp4.py`)

The same small transformer reads either raw bytes or grid coordinates, with
the same steps, batch and context length in tokens. Both are scored on a
held-out 500 KB slice of enwik8, in bits per test byte. Seed 0: bytes
**2.289**, grid (1,024 cells) **2.108**, so the grid model is 7.9% better at
equal compute. More seeds are pending.

## Run it

```bash
bash fetch_data.sh
```

```bash
cd src && python sweep_v3.py ../data/enwik8 10000000 0,512,1024,2048,4096 2,3,4 ../results/out.json
```

The specialist docs set comes from a private project and is not included.

## physics/: finding what a model is missing, by code length (22 Nov 2026)
`codelen.lawsearch` ranks short correction formulas for a model's errors by total code length (MDL), checks them on
held-out data and against a neighbour-context coder. First case: WindSim on AIJ Case C. See `physics/FINDINGS.md`.

### Physics residual diagnostics (this repo is not only a compressor)

`physlib/` and `physics/` are the residual-diagnostics side of the lab: they read the errors of SPARC's physics engines
(flood, heat, wind, fire, ground, hurricane) and say what structure is left in them and what fixing it would buy.

- Start with `physics/RESIDUAL-GATE.md`: the rule every engine follows before a residual pattern counts as a lead
  (group-aware chance check, gain forecast with a physical cap, planted test, inputs before physics).
- `physlib/residuals.py`: the residual-table format engines write, its reader and checker, and `gate()`.
- `physlib/scan.py` (group-aware screens), `physlib/causal.py` (gain forecast, map tiles, any-shape read, Bayesian
  inclusion, direct-or-explained graph), `physlib/inputmc.py` (input-uncertainty step), `physlib/terms.py` and the
  `*_terms.py` files (named physics terms per domain), `physlib/bo_loop.py` (tune, then read the residual).
- The record: `physics/PROTOCOL-*.md` (rules written before each look) and `physics/FINDINGS-*.md` (what came out,
  misses included). Current standing: `physics/FINDINGS-38C.md` (track record of leads and the forecast-versus-outcome
  record, `results/physics/sweep38/calibration.json`).
- The one-level row shuffle is historical only; see the gate note.
- Ideas travel between this repo and the engines, code does not.

BO step (10 Dec 2026): `physlib/bo_loop.py` tunes a model's knobs by Bayesian optimization, then runs the compressor on
the residual at the best setting; a named term becomes the next switch. See `physics/BO-LOOP.md`.
