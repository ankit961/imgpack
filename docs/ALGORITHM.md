# How imgpack works

This document describes what `imgpack.c` does and why. The source is the reference; where the
two disagree, the source is right. For a gentler, interactive version see `explainer/`.

## 1. What a JPEG stores

A baseline JPEG cuts each colour channel into 8 x 8 pixel blocks, applies a discrete cosine
transform (DCT) to each block, divides the 64 results by step sizes (the quantization table) and
rounds. Those 64 small whole numbers per block, the *quantized coefficients*, are all the picture
information the file holds. The first one, DC, is the block's average level; the other 63, AC,
are finer and finer detail.

The rounding is the lossy step and it happens once, when the file is made. Afterwards the
coefficients are written with a fixed Huffman table: each nonzero AC coefficient becomes a code
for "this many zeros, then a value of this bit length", followed by the value's bits; DC is
written as the difference from the previous block.

That last step is lossless but crude. A code costs at least one whole bit, and the table never
looks at the neighbouring block or at the coefficients just written. imgpack leaves the
coefficients alone and replaces only this step.

## 2. Overview

Packing:

1. Parse the JPEG header and undo the Huffman coding to get every block's coefficients.
2. Split the image into horizontal bands.
3. For each band, re-code its coefficients with a predictive model and an entropy coder.
4. Write a container holding the JPEG header (copied verbatim), a few bits needed to rebuild the
   scan exactly, and the coded bands.

Unpacking runs the same model in reverse to get the coefficients, re-applies the file's own
Huffman tables to rebuild the scan, and checks a CRC-32 of the whole original file.

Two levels share this structure. `fast` is designed to pack and unpack quickly. `max` spends
about ten times the CPU work for files that are about 3% smaller.

## 3. What is repacked and what is stored

A file is repacked when it is an 8-bit baseline or extended-sequential Huffman JPEG with a single
scan that holds all its components (the ordinary case for camera and phone photos), with up to
four components, any sampling factors from 1 to 4, and with or without restart markers.

Everything else is stored unchanged inside the container, so every input round-trips:

- progressive, arithmetic-coded, lossless and 12-bit JPEGs, and JPEGs with several scans;
- scans whose coefficients fall outside the baseline range;
- scans that would not come back bit for bit, for example because of unusual padding;
- images larger than about 170 megapixels, and files that are not JPEGs at all.

Bytes after the end of the JPEG are stored as they are. If a second JPEG follows the first (a
gain map or depth map appended by some cameras), it is repacked too.

## 4. Bands and threads

The image is split into horizontal bands of whole MCU rows. Each band has its own model state
and never looks at rows above its first one, so bands can be coded on different threads.

The number of bands is the total number of 8 x 8 blocks divided by 64,000, at most 16. At the
fast level an image of at least 32,000 blocks (about 1.4 megapixels at 4:2:0) gets at least two.
The count depends only on the image and the level, never on the machine, so the output is the
same for any thread count and on any device.

Starting each band with fresh tables costs some size (about 0.3% per doubling of the band count)
and buys the parallel speed.

## 5. Order inside a band

Components are coded one after another. Within a component, blocks go in raster order. Within a
block:

1. the number of nonzero coefficients among the inner 7 x 7 (rows and columns 1 to 7);
2. those inner coefficients, in zigzag order, stopping as soon as the count is used up;
3. the top row (count of nonzeros, then the coefficients), then the left column the same way;
4. DC.

The inner coefficients go first because the top row and left column are then predicted with
their help (section 7).

## 6. The fast level

### 6.1 Size classes

A coefficient is coded in up to three parts: its size class, the bits that pick the exact value
inside the class, and its sign.

```
AC classes:  0, 1, 2, 3, 4-5, 6-7, 8-11, 12-15, 16-23, 24-31, 32-47, 48-63, 64-127, 128-255, 256-511, 512-1023
DC classes:  0, 1, 2, 3, 4-5, 6-7, 8-11, 12-15, 16-31, 32-63, 64-127, 128-255, 256-511, 512-1023, 1024-2047, 2048-4095
```

Small magnitudes each get a class because they are by far the most common. For DC the classes
apply to the distance from the prediction.

### 6.2 Adaptive tables

Each context owns a table: fifteen cumulative chances c1..c15 out of 32768 (c_i is the chance of
a class below i) and a hit counter. After a symbol s is coded with a table, every entry moves
towards the table T(s) that puts nearly all the chance on s:

```
c_i  <-  c_i + ((T_i(s) - c_i) >> r)
```

T(s) leaves each other class a chance of 1/32768, so no class ever reaches zero. The shift r
depends on the hit counter: 1 for the first two hits, then 2, 3, 4, 5, 6 as the counter passes
2, 6, 14, 30 and 62, and 7 from the 126th hit on. A new table therefore learns quickly and an
old one averages over a long history while still being able to drift.

Only additions and shifts are involved, on sixteen 16-bit lanes, so the update is a few vector
instructions (NEON or SSE2) and gives the same result on every CPU.

Size tables start with a geometric distribution in which each class is about 0.7 times as likely
as the one before it. Count tables start uniform.

### 6.3 Two tables, averaged

Most symbols are coded with the average of two tables chosen by different contexts: entry by
entry, `(a_i + b_i) >> 1`. Both tables are then updated. Averaging two differently informed
estimates is much cheaper than a learned mix and loses little here; a third table was measured to
gain about 0.07% and was not worth its cost.

### 6.4 Contexts

*Inner count* (0 to 49), coded as count / 4 and then count % 4:

- count / 4: the component and the average of the counts in the blocks above and to the left;
- count % 4: the component, count / 4, and where the neighbours' average sits relative to it.

*Inner size class*, two tables:

- A: the component, the position in the block, how many nonzeros are still to come (13
  buckets), and the neighbours' size at the same position, which is
  `2|above| + 2|left| + |above-left| + |above-right|` in 12 buckets;
- C: the component, the position, the average size class of the two coefficients beside it in
  this block that are already coded (the one to the left and the one above, in frequency
  terms), and the nonzeros still to come (5 buckets).

The "nonzeros still to come" a symbol sees is the count from before the previous symbol, not the
latest one. That costs about 0.06% in size and means a symbol's tables can be looked up before
the previous symbol has been decoded (section 6.7).

*Value inside a class*: single-bit decisions, most significant first. The slot for a bit is
chosen by the position in the block, the class, the bit number and the first two bits already
coded. Modelling these bits by position matters most for photos that were compressed twice.

*Inner signs* are stored as they are. Nothing tried so far predicts them.

*Edge count* (0 to 7 nonzeros in the top row, then in the left column), two tables:

- the side and component, the inner count (13 buckets), and the number of nonzeros in the inner
  line next to the edge;
- the side and component, and the same edge's count in the blocks above and to the left.

*Edge size class*, two tables:

- the side and component, the position, the nonzeros still to come on this edge, and the size
  of the prediction (section 7) in 11 buckets;
- the side and component, the position, the size class of the inner coefficient beside it, and
  the size classes of the two edge coefficients before it.

*Edge sign*: one single-bit decision, "agrees with the prediction's sign or not", with a slot
chosen by the side and component, the position, the prediction's magnitude and the class.

*DC*: the size class of the distance from the prediction, with a table chosen by the component
and by how far the two predictions (from above and from the left) disagree; then a sign bit with
a slot chosen by the signed disagreement and the class; then the value bits.

### 6.5 Starting tables from pooled statistics

Tables A and C and the two edge tables include the position in the block, so there are many of
them and each sees little data. Each has a parent: the same context without the position.

For the first 512 blocks of a component in a band, a table used for the first time starts as a
copy of its parent, and the parents learn from every symbol. After those 512 blocks all tables
still unused are filled from their parents in one pass, and the parents are not touched again.
The main path therefore pays nothing for this. It saves about 0.2% on a 3-megapixel photo and
more on small images.

### 6.6 Single-bit slots

A slot holds a 16-bit chance of a 1 and a hit counter and is updated with the same shift
schedule as the tables. The chance is kept away from 0 and 1 so that a surprise never costs more
than 11 bits.

### 6.7 The coder: rANS

The fast level uses rANS (range asymmetric numeral systems). The message lives in an integer
state x. With chances out of M = 32768, a symbol that owns the slots [start, start + f):

```
write:   x  <-  floor(x / f) * M + start + (x mod f)
read:    slot = x mod M;  the symbol is the one whose range holds slot
         x  <-  f * floor(x / M) + slot - start
```

The state is kept between 2^16 and 2^32. When writing would push it above that, its low 16 bits
are written out first; when reading leaves it below 2^16, 16 bits are read back in. Writing a
symbol with chance f / M grows x by a factor of about M / f, that is by log2(M / f) bits, which
is the ideal cost.

Reading is the cheap direction: one multiplication, no division, and the symbol is found by
comparing the slot with all fifteen cumulative chances at once. That is what makes unpacking
fast. Raw bits are coded as symbols with a chance of one half.

rANS reads in the reverse order of writing. The packer therefore runs the model forwards and
records each symbol's (start, f) in a buffer; when the buffer is nearly full, at a block
boundary, it encodes the buffered symbols last to first and appends the result as a *chunk*.
A chunk holds its number of blocks, the final states and the 16-bit words. The unpacker checks
that every state is back at 2^16 when a chunk ends and that a band's data ends exactly where its
last chunk does; any damage to the data almost certainly breaks one of those.

Three states share one byte stream: two for the 16-way symbols, used in turn, and one for the
single bits. In the inner 7 x 7 all size symbols are coded first and the values and signs
follow. Together with the lagged count of section 6.4 this means that neighbouring symbols do
not have to wait for each other, so an out-of-order CPU works on several at once. Measured on an
Apple M4, alternating two states for the symbols cut unpack time by about 10% and coding sizes
before values by another 7%; a third symbol state gained nothing.

The packer divides by f directly on 64-bit ARM and x86-64, and elsewhere multiplies by a
reciprocal from a table. Both give the same result.

## 7. Predicting the edges and DC

### 7.1 Top row and left column

Coefficients in a block's top row describe variation along the horizontal direction only, those
in the left column along the vertical only. Take the top row. The block's first row of pixels,
written as a one-dimensional DCT along the row, has strengths

```
b(k) = sum over v of  w_v * D(v, k),      w_0 = 1,   w_v = sqrt(2) * cos(v * pi / 16)
```

where D(v, k) is the dequantized coefficient (stored value times step) at vertical frequency v
and horizontal frequency k. The block above gives its last row of pixels the same way, with the
signs alternating in v; call that a(k). A photo rarely jumps exactly at a block border, so
b(k) is close to a(k). Every D(v, k) with v >= 1 belongs to the inner 7 x 7 and is already
coded, which leaves one unknown:

```
D(0, k)  ~  a(k) - sum over v >= 1 of  w_v * D(v, k)
```

Dividing by the step gives a prediction of the stored value, sign included. The left column is
predicted from the block to the left in the same way. This is Lakhani's DCT-domain edge
prediction, used in the same role by Dropbox's Lepton. No pixels are ever reconstructed: the
sums are maintained in the DCT domain as coefficients are coded.

The prediction is rough. It is used as context for the size class (section 6.4), and the sign
is coded relative to it. On whole photos an edge sign costs about 0.87 bits instead of 1.

### 7.2 DC

Once a block's AC coefficients are known, the mean of its first pixel row depends only on DC,
and so does the mean of its first pixel column. DC is predicted as the value that makes those
means continue the neighbours' border rows, using a short extrapolation of the neighbour's last
rows. With neighbours on both sides the two predictions are averaged, and how far they disagree
is the context for the miss.

## 8. The max level

The max level codes every decision as a single bit: a zero flag, the bit length in unary, the
value's bits from the top, and the sign. For each bit it forms up to twelve context hashes, each
selecting a slot (a 22-bit chance and a count) in a table of 2^18 slots. The slots' estimates
are combined in the logistic domain by two sets of learned weights chosen by different small
contexts, and the two results by a final learned mix. Two correction maps (secondary estimation
indexed by a small context and by the first hash) refine the result, and a 32-bit binary
arithmetic coder writes the bit.

Its contexts add to those of the fast level: the neighbouring blocks at adjacent frequencies,
the two magnitudes coded just before, the luma blocks under a chroma block, Cb for Cr, a second
edge prediction that extrapolates the neighbour's gradient, and how wrong the edge predictions
were in the neighbouring blocks.

This is context mixing in the style of PAQ and lpaq. It is about ten times slower than the fast
level in both directions.

## 9. Getting the identical file back

- **Header.** Everything up to and including the start-of-scan header is copied into the
  container verbatim.
- **Coefficients.** Packer and unpacker run the same model in integer arithmetic.
- **Scan bytes.** The unpacker re-applies the file's own Huffman tables. Each band's scan bytes
  are rebuilt on its own thread: the container records, for each band, how many bits of its
  first byte belong to the band before and what they are. The value of the padding bits before
  restart markers and at the end of the scan is recorded too.
- **Proof before trust.** While packing, every band's scan bytes are rebuilt from the
  coefficients and compared with the original. If anything differs, the file is stored unchanged.
- **Checksum.** The container holds a CRC-32 of the original file and the unpacker verifies it.

With `verify` set (the command-line tool does this by default) the packer also unpacks its own
output in memory and compares it with the input before returning.

## 10. Design notes

Measured during development; percentages are of file size.

Kept:

- modelling the value bits by position in the block: 0.2 to 0.3%, and far more on photos that
  were compressed twice;
- fewer, larger bands: about 0.3% per halving;
- predicting DC in the DCT domain from the border means: slightly better than a pixel-domain
  predictor and cheaper;
- a second table whose context is the coefficients beside the current one in the same block:
  about 0.9% against using the first table alone;
- starting position-specific tables from pooled statistics: about 0.2% on small images.

Tried and dropped:

- predicting inner signs from a directional extrapolation of the neighbours' pixels: right 57%
  of the time, worth about 0.05%;
- predicting Cr signs from Cb: 0.01%;
- a fixed adaptation rate for the single-bit estimates instead of the count-based one: about 2% worse;
- a third averaged table for sizes: 0.07% each for the inner sizes, edge sizes and edge counts,
  for about a fifth more work per symbol.

Where the bits go, at the fast level, on a 320 x 320 luma patch of a 3-megapixel photo:

| Part | Share of the packed data |
|---|---|
| inner size classes | 35% |
| edge size classes | 22% |
| signs | 19% |
| value bits inside a class | 10% |
| nonzero counts | 9% |
| DC | 5% |

Signs and value bits are close to incompressible, which is why exact repacking of a typical
photo levels off at around 20%.
