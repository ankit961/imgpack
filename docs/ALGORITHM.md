# How imgpack works

This document describes what `imgpack.c` does and why. The source is the reference; where the
two disagree, the source is right. Sections 1 to 10 are about JPEG (for a gentler, interactive
version see `explainer/`); section 11 is about PNG.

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

## 11. PNG

### 11.1 What a PNG stores

A PNG holds its pixels as rows of bytes. Before each row comes one *filter byte* naming one of
five filters, and the row's bytes are stored as differences from a simple prediction: nothing
(filter 0), the byte one pixel to the left (1), the byte above (2), the average of the two (3),
or whichever of left, above and above-left is nearest to left + above - above-left (4, Paeth).
The filtered rows, one after another, are compressed with *deflate* and wrapped as a zlib stream,
which is cut into one or more `IDAT` chunks. Other chunks carry the header (`IHDR`), palettes,
colour profiles, text and so on.

Deflate itself has two layers. An LZ77 parse turns the bytes into *tokens*: a **literal** (one
byte as it is) or a **match** (copy `length` bytes, 3 to 258, from `distance` bytes back, at most
32768). The tokens are then Huffman coded in *blocks*, each with its own code lengths, or with
the fixed codes, or stored without coding.

Many different deflate streams decode to the same bytes. Which one a PNG contains depends on the
program that wrote it: how it searched for matches, when it preferred a literal, where it cut the
blocks. To give the same file back, imgpack has to reproduce those choices exactly.

### 11.2 Overview

Packing:

1. Check the chunk structure and the `IDAT` checksums. Join the `IDAT` data and inflate it,
   recording every token and every block (type, extent, and for a dynamic block where its
   code-length header sits).
2. Undo the row filters to get the pixel bytes.
3. Decide how each block will be written again (section 11.10), write the whole stream from the
   recorded tokens and compare it with the original. A stream that does not come back bit for bit
   ends the attempt, and the PNG is stored unchanged.
4. Code the pixels, band by band, each band in the way that suits it: byte by byte with the pixel
   model (11.3), as a drawing (11.4), or at the max level bit by bit (11.5). A band of a picture
   that was a JPEG once is first turned into the numbers its pixels came from (11.6).
5. Code the recipe for the tokens, in whichever of three modes is smallest (11.7 to 11.9).

Unpacking decodes the pixel bytes, applies the row filters named by the filter bytes, obtains the
tokens, writes the deflate blocks, adds the zlib header and Adler-32, cuts the stream into the
original `IDAT` chunks with fresh checksums, and puts the untouched rest of the file around it.

Everything outside the `IDAT` data is kept verbatim: the bytes in front of the first `IDAT` chunk
and those after the last one. In an animated PNG the later frames live in other chunks and are
kept as they are.

An interlaced PNG stores the image as seven passes, each a coarse picture made of every eighth,
fourth or second pixel. Coded one by one they predict badly, because a pixel's neighbours in its
pass are up to eight pixels away in the image. So the passes are first woven back into ordinary
rows, the rows are coded like any other image, and the unpacker takes them apart again; only the
filter bytes of the pass rows travel separately, as a short stream of their own. This made
interlaced photos about 20% smaller than coding the passes. (Interlaced images with fewer than
8 bits per sample are rare and are still coded pass by pass, as is mode B, which follows the
order of the deflate stream.)

### 11.3 The pixel model

Every byte of a pixel is predicted from bytes already coded. With `a` the same byte of the pixel
to the left, `b` the one above and `c` the one above-left:

```
P = min(a, b)      if c >= max(a, b)
    max(a, b)      if c <= min(a, b)
    a + b - c      otherwise
```

This is the median predictor of JPEG-LS: it follows a horizontal or vertical edge instead of
averaging across it. On the first row `P = a`, in the first column `P = b`.

Colour channels move together, so the second and later bytes of a pixel *lean* on the byte before
them: the amount by which that byte differed from its own median prediction is added to `P`
(clamped to 0..255). For 8-bit RGB, green leans on red and blue on green; alpha stands alone. In
16-bit images a low byte leans on its high byte, and the high bytes lean on each other as the
8-bit channels do.

What is coded is the miss `r = byte - P`, as a number from -128 to 127:

- its **size class**, one of 14: 0, 1, 2, 3, 4-5, 6-7, 8-11, 12-15, 16-23, 24-31, 32-47, 48-63,
  64-127, and 128. This is one 16-way symbol, coded with the average of two adaptive tables
  exactly as in section 6. The first table's context is the byte's place in the pixel, where
  the *linear prediction* described below lies relative to `P` (13 steps), the *energy* around
  the byte (|a - c| + |b - c| + |b - d| with `d` above-right, in 8 steps on a logarithmic scale)
  and the class of the byte before it in the same pixel (0, 1, 2, 3 or more). The second table's
  context is the place in the pixel, the class of the byte to the left, the class of the byte
  above, and again the class of the byte before;
- the **bits inside the class**, highest first, as single-bit decisions whose context is the
  place in the pixel, the class, the bit's position and the first two bits;
- the **sign**, a single-bit decision whose context is the class, the signs of two earlier
  misses (the byte before it in the pixel and the byte to the left), and on which side of `P`
  the linear prediction lies.

**The linear prediction.** The median predictor is hard to beat as the value a miss is measured
from, but a second opinion about where the byte will fall is worth a great deal as a context.
That second opinion is an adaptive linear prediction:

```
L = a + [ w1 (b - a) + w2 (c - a) + w3 (d - a) + w4 (aa - a) + w5 (bb - a) + w6 (dd - a) + w7 (cc - a)
        + w8 (x - xa) + w9 (xb - xa) + w10 (xc - xa) + w11 (xd - xa) ]
```

`aa` is the byte two pixels to the left, `bb` two rows up, `dd` and `cc` one row up and two
pixels to the right and to the left. The last four terms exist only for a byte that leans on
another: `x` is that other byte in this pixel, and `xa`, `xb`, `xc`, `xd` are the same byte in
the pixels to the left, above, above-left and above-right, so these terms are the steps the other
channel took between the same places. Each byte position of the pixel has its own eleven weights.
They start at `w1 = 0.75`, `w2 = -0.5` (for a leaning byte: `w8 = 1`) with the rest zero, and
after every byte each weight moves toward what would have predicted it:

```
w_k  +=  (byte - L) * input_k / (16 + sum of all input_j squared) / 16
```

This is the normalized least-mean-squares rule. It is whole-number arithmetic throughout: the
weights are fixed point with 16 fraction bits, kept within -4 to 4; the division is a
multiplication by a reciprocal looked up from the leading five bits of the divisor; and every
intermediate value fits in 32 bits, so every CPU computes the same thing.

`L` is clamped to 0..255 and is not used as the prediction. What is used is `L - P` in 13 steps
(0, 1, 2, 3-4, 5-8, 9-16 and beyond, either way). It tells the coder how large a miss to
expect, because the two predictions disagree where the picture is hard to predict, and in which
direction the miss will probably go.

The filter byte of each row is a symbol of its own, in the context of the filter of the row
above. The filter does not affect how the pixels are coded: the model always works on the
unfiltered bytes.

Palette images and images with fewer than 8 bits per sample have no meaningful arithmetic on
their bytes. They are coded directly: the high half of each byte in the context of the bytes to
the left and above (hashed into 4,096 tables), then the low half in the context of those two and
the high half (65,536 tables).

Bands: the image is cut into bands of rows, one per 2 MB of filtered data and at most 16, each
with its own tables and its own coded stream, so they run on separate cores. A band does not
look at the row above its first row.

### 11.4 Drawings

Screenshots, charts and drawings are a different kind of picture: large areas of one colour, a
small set of colours that keep coming back, and shapes (letters, icons) that repeat exactly.
Predicting such pixels byte by byte wastes effort. Saying "the same as its neighbour" or "the
same as that earlier run" is cheaper. A band can therefore be coded as a *drawing*, pixel by
pixel, each pixel being covered by one **token**:

- **equal** to the pixel to the left, above, above-left or above-right (four tokens);
- **from the colour cache**: 256 slots, addressed by a hash of the colour; every literal pixel
  enters its slot. The slot number is coded as two 16-way symbols in the context of the colours
  to the left and above. (Only for pixels of more than one byte.)
- **a match**: copy up to 32,768 pixels from further back in the band, at one of the last three
  distances used or at a new one. A new distance is written as rows up and columns across (each a
  bit length plus bits, the columns with a sign), because copies in a picture come from straight
  above or from a nearby column far more often than from anywhere else. The length follows, as a
  bit length plus bits. A match may run past the end of a row and may overlap itself;
- **a literal**: none of the above. The pixel's bytes go through the pixel model of 11.3.

The token's kind is a 16-way symbol coded with the average of two tables. One is chosen by which
of the four neighbours are equal to each other, how different the left neighbour is from the
upper one (in a busy area a pixel rarely repeats a neighbour), and the kind of the token before.
The other is chosen by the kinds of the tokens above and to the left.

The pixel model is told about every pixel it did not code, so that a literal after a run of
copies has the right contexts.

Packing, a match is looked for only where a pixel differs from all four neighbours, through a
hash chain over strings of three pixels (at most 32 links, within the last million pixels). A
match is used only if describing it is estimated to cost less than what it replaces, and a
cache hit only if the pixel would be an expensive literal. The estimate for a literal is one bit
per byte plus two for each bit of the byte's distance from the median prediction (six bits flat
for a palette image or a low bit depth); in true-colour and grey images a pixel that equals a
neighbour would have been a token of its own and counts as half a bit. This keeps a photo-like
region inside a screenshot from being chopped into short matches that cost more than they save,
and keeps a match from swallowing a flat run that costs next to nothing anyway.

Which way to code a band is decided for each band by trying. First a quick count on three stripes
of 24 rows: what share of the pixels equal the one on their left or the one above, or begin a run
of four pixels that the band held before, however far back. (A table remembers where the four
pixels starting at every fourth pixel of the band were last seen, so one such repeat in four is
found and each counts fourfold.) Under 40% the band is a photograph and is coded byte by byte
without further ado. Otherwise both ways are tried on the stripes (on the whole band, if it is
small or the image is interlaced), with a stripe's matches free to reach back to the start of
the band as they will be in the real thing, and the band is coded the way that came out smaller.
The band's first byte says which.

### 11.5 The max level

At the max level a band's bytes go through the mixing coder of section 8 instead of the adaptive
tables. The miss is coded as single-bit decisions: is it zero; its sign; its bit length, in
unary; the bits below the leading one. Each decision is estimated from sixteen contexts. There
are two pixel models, and the band's first byte says which was used.

**The first model** keeps the prediction of the fast level, median plus lean. Its contexts are
those of the fast level (the classes of the misses to the left and above, the energy, the byte
before in the pixel, the linear prediction) plus what the fast level cannot afford:

- the signed misses to the left, above, above-left, above-right and two to the left, and those
  of the two bytes before in the pixel;
- how far other predictions lie from the one used: the left neighbour, the upper one, the plane
  `a + b - c`, the upper-right neighbour, the straight continuations `2a - aa` and `2b - bb`,
  and, for a leaning byte, each of four neighbours plus the step the other channel took from that
  neighbour to this pixel;
- the gradients between the neighbours; the brightness; and whether the pixel is in the first
  column or row of an 8 x 8 grid, which matters for pictures that were JPEGs once;
- several of the above combined with where the linear prediction lies.

The bits below the leading one are the noisiest part. Their contexts include where two of the
other predictions lie relative to the two values the bit decides between.

**The second model** measures the miss from a better prediction. The median predictor reacts to
the three nearest bytes and the adaptive linear prediction of 11.3 to the last few dozen. Neither
knows what the whole picture is like: how sharp it is, how its channels follow each other, what
the scaler or the camera did to it. A third prediction does, the *fitted* one:

```
F = a + w1 (b - a) + w2 (c - a) + w3 (d - a) + w4 (aa - a) + w5 (bb - a) + w6 (dd - a) + w7 (cc - a)
      + w8 (bd - a) + w9 (bc - a) + w10 (aaa - a)
      + five terms for each of up to two bytes this one leans on
```

Beyond the neighbours of 11.3 it looks at `bd` and `bc`, two rows up and one pixel to the right
and to the left, and `aaa`, three pixels to the left. For a byte that leans on another, five more
inputs are the steps that byte took: from the left pixel to this one, to the pixels above,
above-left and above-right, and to the one two to the left; a byte whose partner leans on a
third one (blue, on green, on red) gets five for each. That makes 10, 15 or 20 weights.

The weights are the least-squares fit to everything the band has shown so far: the weights
that would have made the squared misses smallest. Finding them needs the sum, over all bytes
coded, of the product of every pair of inputs, and of every input with the value that came.
These sums are kept exactly, as whole numbers. Every 64 bytes the weights take one step of the
Gauss-Seidel method toward the solution (each weight in turn is set to what the equations ask of
it, given the others), and every 16,384 bytes all sums are halved, so that the distant past
counts for less than the last few rows. A small pull toward the weights the prediction started
from (the plane through three neighbours, or the step of the byte leaned on) keeps the first
steps sensible. One step every 64 bytes is enough because the sums change slowly: a full solve
after every byte made the files 0.02% smaller.

Every value involved is a whole number, so every CPU arrives at the same weights: an input is
below 256 in size, a sum below 2^31, a weight at most 4 (held as 2^18), and the largest
intermediate value below 2^53. The division in a step is an ordinary 64-bit division.

The fitted prediction is close to the byte far more often than the median one in a photograph,
and worse along the edges of flat shapes, where the median prediction is exactly right. So each
byte's miss is measured from the fitted prediction unless the median one was twice as close on
the bytes just coded around it (two each for the bytes to the left and above, one each for
above-left and above-right, of how far each prediction was off).

Its sixteen contexts are chosen anew, because some of the first model's say little once the miss
is measured from a good prediction. They are: the classes of the misses to the left and above; a
finer measure of how large the misses around were, with the signed sum of the two nearest; the
signed misses around, as in the first model; how far the neighbours and the other predictions lie from the one
used, including the median and the adaptive linear one; which of six neighbours lie above the
prediction; the gradients; the brightness; and the place in the 8 x 8 grid.

**Which model.** A band that the count of 11.4 calls a photograph is coded with the second
model. Any other band is coded with both, as well as in the fast level's ways, and the smallest
result is kept: on flat colour, text and sharp edges the first model wins, by up to 18% on the
test images where it does.

Palette images and depths below 8 bits are coded bit by bit in the context of the bytes around
them (left, above, above-left, above-right, two to the left, two above) in eleven combinations,
the same way under either model.

Each band has its own coder state: 16 context tables of 1 MB plus the weights and correction
maps, so a PNG at the max level needs about 17 MB per thread on top of the image.

Like the JPEG max level this is slow: coding the pixels takes several times the work it takes at
the fast level, in both directions, and a band that is not a photograph is coded with both
models, and where it looks like a drawing as one too, when packing. In return a photo comes out
8 to 11% smaller than at the fast level.

### 11.6 Pictures that were JPEGs

Many PNGs hold a picture that was a JPEG once: a photo from a phone's camera that an app decoded
and saved again, a screenshot of a photo, an image converted for a tool that wanted PNG. The
pixels of such a picture carry a mark of where they came from, and it is worth a great deal.

A JPEG does not store red, green and blue. It stores a brightness `Y` and two colour values `Cb`
and `Cr` for each pixel, and its decoder turns these three whole numbers into the pixel:

```
R = Y + f(Cr)           f(Cr)     = round(1.402 (Cr - 128))
B = Y + g(Cb)           g(Cb)     = round(1.772 (Cb - 128))
G = Y + h(Cb, Cr)       h(Cb, Cr) = round(-0.34414 (Cb - 128) - 0.71414 (Cr - 128))
```

each held to 0..255. There are 16.7 million triples to start from and 16.7 million colours to
land on, but the map stretches: only 25.4% of all colours are the output of some triple. A
picture that was never a JPEG has pixels all over; in one that was, every pixel is one of the
quarter.

A coder that works on red, green and blue does not know this. Given red and green, it spreads
its estimate for blue over all values near its prediction, although only about one in four of
them can occur. And it sees three channels that all carry the fine detail, where the JPEG had
detail in `Y` only and two smooth planes beside it.

So for a band in which (nearly) every pixel is an output of the conversion, imgpack codes the
`Y`, `Cb` and `Cr` the pixels came from instead of the pixels, with the same pixel model and the
same coders. No byte leans on another then: the three planes have little left in common.
Unpacking converts back.

**Finding the triple.** For a pixel with no byte at 0 or 255, nothing was clipped, and red and
blue alone give `Y` and `Cb` for any `Cr` tried: `Y = R - f(Cr)`, and `Cb` is whichever value
has `g(Cb) = B - Y`, if there is one. The usual formula for `Cr` from the pixel is at most one
off, so `Cr` is tried from two below to two above it, and the triple is found when green agrees
as well. Where a byte is 0 or 255 the true value may have been anything beyond, and any triple
that gives the pixel after clipping will do: the packer searches around the `Cb` and `Cr` of the
usual formula, in rings out to 12 steps away, for one whose three bounds on `Y` leave room.

**Decoders that differ.** The numbers above are those of libjpeg, as 16-bit fractions, which
libjpeg-turbo and nearly everything built on them share. Some decoders round the green term a
little differently: two of the test images come from one whose `h` is one lower than libjpeg's
at a dozen pairs `(Cb, Cr)`. The packer notices pairs that no pixel fits as they are, but that
pixels fit if `h` there is one higher or one lower, always the same way, and sends a list of
those changes to the table: up to 255 of them, three bytes each.

**Pixels that do not fit.** A pixel may still fit no triple: a clipped one whose colour lies too
far out, or a pixel that something drew over the picture later. Such pixels are listed, each
with its place and how far it is from what its nearest triple gives. The route is taken only if
at most one pixel has to be listed for every 256 that do not repeat a neighbour or an earlier
run (the count of 11.4), and not at all for a band that is nearly all repeats: there the pixels
are tokens of a drawing rather than bytes through the model, and the list would cost more than
the route saves.

The lists come right behind the band's first byte, which has 16 added to it when the band is
coded this way.

**The blocks.** In the max level's second model a decoded JPEG gets one thing more. `Y` is made
of 8 x 8 blocks, so the first column and the first row of a block follow their neighbours less
closely than the rest; and `Cb` and `Cr` were usually stored at half the size and doubled, so a
colour value depends on which of the four places of its 2 x 2 group it has. Each of these four
classes of a plane has its own fitted prediction and its own contexts. Where the blocks begin is
found by the packer, as the column and the row (of eight) across whose edge brightness jumps
most, and sent as one byte: a picture cropped out of a JPEG has its blocks anywhere.

**What it gives.** The three test photos as an Android phone decodes and saves them: 6,031 KB
at the fast level without this, 4,931 KB with it; 5,384 and 4,418 KB at the max level. That is
18% either way. Two other test images that turned out to be decoded JPEGs, a cat and a
microscope slide, are 22 and 25% smaller at the fast level. Time is unaffected at the fast
level: finding the triples costs about what the missing lean saves.

It applies to 8-bit RGB and RGBA, band by band. Pictures decoded by Apple's ImageIO or drawn
through a Chromium canvas do not qualify: only about 60% of their pixels are outputs of this
conversion, and nearly all the others are one off in one channel, so their decoders compute
something slightly different that has not been worked out. Nor do pictures that were resized,
sharpened or otherwise changed after decoding.

### 11.7 Mode A: the compressor's own choices

Nearly every PNG is written by zlib, usually through libpng. zlib's compressor is deterministic:
the same bytes and the same settings give the same stream. So for such a PNG the recipe can be
the settings. imgpack contains a re-implementation of zlib's parse (`deflate_fast` for levels 1
to 3, `deflate_slow` for 4 to 9, `deflate_rle`, the Huffman-only strategy, and `longest_match`)
that reproduces it step for step:

- three-byte strings are entered into a hash table with zlib's hash (`memory level + 7` bits),
  and earlier positions with the same hash are chained;
- a search walks at most `chain` links, stops at the first match of `nice` bytes, walks a
  quarter as far once a match of `good` bytes is in hand, and prefers the nearest among equally
  long matches because a later one must be strictly longer. The four numbers come from the level;
- levels 4 to 9 are *lazy*: having found a match, zlib looks at the next byte first and emits a
  literal instead if that one has a longer match. `Z_FILTERED` drops matches of 5 bytes or
  fewer; the default strategy drops 3-byte matches more than 4096 bytes away;
- levels 1 to 3 do not enter the inside of a long match into the hash table;
- the string at the very start of the window can never be matched, and matches reach at most
  `window - 262` bytes back;
- close to the end of the data zlib compares bytes beyond the end. Those are zeros until its
  window has slid for the first time and, after that, the bytes from one window earlier. This
  can decide which of two equally long matches is taken, so it is reproduced as well.

Finding the settings: the level is tried against the first 128 KB of the data, in an order
suggested by the hint in the zlib header, with both strategies, and with the window from the
header or 32 KB. The memory level is read off the first full block, because zlib closes a block
when its symbol buffer of `2^(memory level + 6)` entries is full. A candidate is dropped as soon
as it disagrees more than the best so far.

The stream is then followed from start to finish. Wherever it has a different token than zlib
would have produced, the token is written to a list of **corrections** and the emulation carries
on from the stream's own token, so one difference does not cause the next. A PNG written by zlib
has an empty list. A few entries appear when the writer flushed the compressor part-way (a macOS
screenshot: 26 bytes of corrections in a 1.6 MB file) or used a close relative of zlib (the slow
strategy of zlib-ng, as used by Pillow at `compress_level=9`: 2,583 bytes in 1.19 MB). If more
than about one token in sixteen needs correcting, the settings are not zlib's and mode A is not
used.

Inside a stored block the stream has no tokens. There the emulation's own tokens stand, so that
its hash table and block counts stay in step.

**A second compressor.** Chromium-based browsers no longer use zlib when a page saves a canvas as
PNG; they use miniz at its fastest setting (through the Rust crates `png`, `flate2` and
`miniz_oxide`), and so do many Rust programs. That compressor is simple enough to follow exactly as
well. It takes the data a piece of 4096 bytes at a time, and a match never runs past the end of
its piece. A table of 4096 entries, keyed by a hash of the next three bytes, remembers the last
position where a *token* began with that hash, as a 16-bit number; that one place is tried and
nothing else. A three-byte match from 8192 bytes back or more is dropped, the last three bytes of
a piece are always literals, and a match may reach back at most 32768 bytes less the unread part
of the piece. One more detail decides where the pieces lie: the compressor hands its output over
in a 32 KB buffer, and when a block does not fit it returns to its caller and, on coming back,
tops its input up to a full piece. So a new piece begins after every block of more than 32768
bytes. The packer reads that off the stream and marks those blocks in the block table. The canvas
PNGs tried (photos up to 12 megapixels, drawings, gradients, transparency) are all reproduced
with no corrections. The packer tries miniz when none of zlib's settings fits.

### 11.8 Mode C: the choices described

Some PNGs come from other compressors: zlib-ng (Pillow since version 11), libdeflate, zopfli,
miniz at its slower settings, hand-written encoders. Emulating each is not practical. But all of
them search for earlier occurrences of the bytes ahead and nearly always take the longest match
they find. Mode C uses that.

The pixels are coded exactly as in mode A, so the unpacker knows every filtered byte before it
reads a single token. Packer and unpacker then run the same search at the start of every token:

- two hash chains over the last 32,768 bytes, one keyed by the next three bytes and one by the
  next four. Up to 128 links of the four-byte chain are walked and the six longest matches kept
  (nearest first among equals); two matches of exactly three bytes may be added from the other
  chain;
- the list is sorted longest first, and then up to three places are moved up behind the longest:
  the last *token* that began with the same four bytes, the last token that began with the same
  three (a fast compressor that only remembers where its tokens began can find nothing else;
  some key their table on four bytes, some on three), and the nearest place of all.

A token is then coded as:

1. **literal or match**, one bit. Its context is the length of the longest match found (8
   buckets), whether the next byte has a longer one within 32 links (what a lazy compressor
   looks at), whether the token before was a match, and whether a token began with the same
   four, or the same three, bytes before;
2. for a match, **which place on the list**, a 16-way symbol; a place that is not on the list is
   given as a plain distance (its bit length, then raw bits);
3. **whether the match is as long as it can be** at that place, one bit; if not, how much
   shorter, as a size class and bits.

For a compressor that behaves as expected the answers are "match exactly when one of four bytes
or more exists", "the first place" and "full length", and the adaptive coder charges almost
nothing for them. On a 1024 x 768 photo saved by Pillow (zlib-ng, level 6) the 909,000 tokens
cost 3.8 KB in a packed file of 769 KB; 99.8% of its 304,000 matches are the first place on the
list and all are full length. At Pillow's `compress_level=1`, which uses a single-probe
compressor, most matches are the token-start place instead.

### 11.9 Mode B: literals and matches as they are

Mode B codes the token stream itself, in order. A bit says literal or match (context: literals
since the last match). A literal byte goes through the pixel model of 11.3. A match is its
distance, as one of eight likely ones (the last two used, one pixel, one row, a row less or more
a pixel, two pixels, two rows) or else as a bit length plus raw bits, followed by its length as
a size class plus bits. The bytes a match copies are not coded at all; the model is only told
their values so that later contexts are right.

This can win when the PNG's own matches are good ones: palette images, text, repeated patterns.
For photos it loses to A and C, because a photo's deflate stream is full of short matches that
each cost more to describe than the three or four well-predicted bytes they save; and for most
screenshots and drawings a drawing band under mode A or C (11.4) is smaller, because its matches
are found on whole pixels and its tokens cost less than deflate's. The packer tries mode B when
the deflate stream is less than a third of the size of the data it holds, for palette and
low-depth images, and always at the max level.

### 11.10 Blocks and code lengths

The tokens say what the deflate stream contains; the blocks say how it is written. For each
block the packer needs its extent, its type, and for a dynamic block the code lengths.

zlib builds the code lengths with its own Huffman routine (`build_tree` and `gen_bitlen` in
`trees.c`), which resolves ties between equally frequent symbols by the order of its heap,
limits lengths to 15 bits in a particular way, and run-length codes the lengths with particular
rules. imgpack follows that routine step for step, so a zlib block is described by "as zlib
would": the same header bits come out. zlib also chooses between fixed and dynamic codes by
comparing the two sizes, which is reproduced too. A stream written entirely this way, with
blocks of exactly `2^(memory level + 6) - 1` tokens, needs a block table of two or three bytes.

Otherwise the table lists every block: its token count and its kind. A dynamic block whose code
lengths are not the ones zlib would build keeps its header bit for bit (typically 40 to 90 bytes
a block). Stored blocks, the padding bits in front of a stored block's length and after the last
block, and blocks of zero length are all representable, so any valid deflate stream can be
written again.

### 11.11 Getting the identical file back

- The packer inflates with its own inflater, which accepts only a complete zlib stream with a
  correct Adler-32 and nothing after it, of exactly the size the header implies.
- Before coding anything it writes the stream again from the recorded tokens and block kinds and
  compares it with the original. Unusual encodings that the writer cannot reproduce (a match of
  258 written with the code for 227-257, for instance) fail here and the PNG is stored unchanged.
- The modes share that writer. What differs is only where the tokens come from, and for mode A
  the corrections make the emulated tokens equal to the recorded ones by construction.
- A filter byte above 4, a chunk out of order, a wrong `IDAT` checksum or data after the stream
  also lead to storing the file unchanged, since the unpacker could not regenerate them.
- The CRC-32 of the whole original file is checked after unpacking, as for a JPEG.

### 11.12 Design notes

Measured on twelve test PNGs (photos, textures, a screenshot, 8 and 16 bits; 11.6 MB), counting
every byte as coded by the pixel model:

- the lean on the previous colour channel: 22% smaller than predicting each channel alone;
- the median predictor against a gradient-adjusted one (as in CALIC): 5.4% smaller; a blend of
  the two, or choosing between them by recent error: worse than the median alone;
- red, green, blue in file order against green first: 2.5% smaller;
- two averaged tables against the first alone: 2.9% smaller;
- the sign of the miss above as a third sign context: 0.4% (the linear prediction's side has
  since taken that place);
- bias cancellation per context (as in JPEG-LS): 0.6% worse.

The linear prediction, measured on five images (a 3-megapixel phone photo, a 1024 x 768 photo,
two small colour photos and a grey one; 3.7 MB packed before it existed):

- as a context of the fast level: 5.3% smaller;
- its inputs, each left out in turn: the two bytes two pixels to either side in the row above,
  0.1% larger; two to the left and two above, 0.6%; the three steps of the other channel in the
  row above, 2.1%;
- without the term for the other channel's step in this pixel, most of the gain is lost: 2.1%
  smaller on a photo instead of 6.8%. That term is what makes unpacking slower, because it is
  known only once the byte before has been decoded;
- used as the prediction itself instead of as a context (max level): 4.8% larger, and 7.8%
  larger on the phone photo, which was a JPEG once and whose 8 x 8 structure the median
  predictor happens to follow well. Averaged with the median prediction: 3.1% larger.

Unpacking, the context of a byte must be ready before the byte can be decoded, and every
mispredicted branch throws away work the processor had done ahead. Splitting the sum so that
all but one term is added up one pixel ahead took the unpacking of a 3-megapixel photo from
1,260 to 1,030 million cycles. Replacing the division in the weight update by a table of
reciprocals made no measurable difference, and neither did letting the compiler vectorize the
sums.

The max level, on the same five images, relative to the fast level's coder with the same
predictions (8.6% smaller to begin with, from binary decisions and twelve mixed contexts):

- the signed misses above-left, above-right and two to the left: 0.6%;
- the low bits seeing where other predictions lie: 0.4%;
- the other channel's step taken from above-left and above-right as well: 0.3%;
- the linear prediction as a context: 1.5%, and combined with the lean and the misses another 0.4%;
- sixteen contexts instead of twelve: 0.4%;
- a faster learning rate for the mixer than the JPEG coder uses (12 against 7): 0.1%;
- bias cancellation of the prediction per context: 3.3% larger;
- a finer scale for the linear prediction's distance, a context of the weighted misses around,
  and the linear prediction as the choice of mixer weights: each within 0.05%, not kept.

Drawings. Every test image on which drawing mode wins has at least 48% of its pixels repeating
a neighbour, and no image below 40% gains from it, which is where the quick count draws the
line; above it both ways are tried, because plenty of images with many repeats (a dithered
palette picture, a screenshot full of photos) are still smaller byte by byte. Trying both on
every band regardless added about a third to the time to pack a photo. Even with matches and
cache hits weighed against the cost of literals, forcing drawing mode makes a photo about 11%
larger and an Android screenshot with photo-like content 14% larger, so the choice matters.

What a match replaces: counting every covered pixel as a literal made matches look better than
they are where they run on into flat colour. Counting neighbour-equal pixels as half a bit made
a screenshot 1% and simple drawings 1 to 9% smaller. In palette and 4-bit images it did the
opposite (two dithered pictures came out 3 to 5% larger: there a pixel that repeats its
neighbour is not cheap), so those keep the plain count.

Repeats far apart: a canvas filled from a random generator with a short period has no pixel
equal to a neighbour, yet repeats exactly every few thousand pixels. As a drawing it packs to
20 KB; byte by byte it does not shrink at all, bit by bit it is 159 KB, the PNG is 182 KB
(lossless WebP 19 KB, JPEG XL 314 KB). The quick count at first looked for repeated runs only
inside a stripe and took it for a photograph. Counting repeats across the whole band costs 1
to 5% of the time to pack a photo: about 2% for the count itself, and more where a smooth band
of sky now reaches the 40% line and is tried both ways.

Interlaced images: coding the seven passes as images of their own made three interlaced photos
25% larger than the same pictures stored without interlacing. Weaving them back into rows first
removed the difference.

Bands cost little: a 3-megapixel photo packs 0.06% larger in 4 bands than in 1, and 0.42% larger
in 16.

For mode C, keeping the nearest 15 places from a three-byte chain instead of the longest from a
four-byte chain left 37% of a Pillow photo's matches off the list, and the token description
then took 260 KB instead of 3.8 KB. Walking 64 links instead of 128 makes a full-size Pillow
photo 5% larger. Asking only "is there a longer match at the next byte" along 32 links, instead
of running the full search there, changes the size by a few bytes and saves a sixth of the work.

Where a 3-megapixel photo PNG's packed bytes go at the fast level: about two thirds size
classes, a fifth signs and a ninth the bits inside a class. At the max level, by decision: is
the miss zero, 26%; its sign, 17%; its bit length, 34%; the bits below the leading one, 22%.
Signs and low bits of camera noise do not compress, which is why lossless coding of a photo's
pixels levels off at around two to three bits per byte.

The second model of the max level. Unless said otherwise the figures are for six pictures that
were never JPEGs (two photos scaled down by different programs, three other colour photos, a
grey one; 2.6 MB packed with the first model):

- measuring the miss from the adaptive linear prediction of 11.3 instead of the median one, on
  a set that also held decoded JPEGs: some pictures 1% smaller, the decoded JPEGs 0.8% larger,
  0.2% larger in all; from the mean of the two, 0.1% larger;
- a least-squares fit with a short memory (about 50 bytes): 1.0% smaller as contexts, 1.2% as
  the prediction. With a long memory (about 10,000 bytes), as the prediction: 1.8%. Both,
  averaged with the adaptive linear one: 2.2%, at twice the work. Only the long one was kept;
- the fit was first tried in floating point with a full solve after every byte. One
  Gauss-Seidel step every 128 bytes gave the same sizes to within 0.02%, and the version in
  whole numbers the same again;
- how hard the fit is pulled toward its starting weights matters on decoded JPEGs, whose smooth
  blocks obey a linear rule almost exactly: in the floating-point trials a pull ten times as
  strong cost 0.2 to 0.4% on pieces of a phone photo and a hundred times as strong 1.1 to 1.4%.
  On other pictures it made no difference;
- halving the sums every 4,096 bytes instead of every 16,384: 0.03% worse; every 65,536: 0.07%
  worse; every 262,144: 0.16% worse. Fifteen neighbours instead of ten: 0.14% worse;
- of twenty contexts tried, eight could each be removed at no cost on these pictures (two of
  them earn their place on decoded JPEGs), and the sixteen kept do 0.07% better than the twenty;
- learning rates, the limit on a context's count, and tables four times as large: each within
  0.06%. Green coded first: 1.0% larger;
- on flat pictures the second model is worse than the first: a grey picture of the moon 17%
  larger, a mask 18%, a chart 13%, scanned text 3%. Letting each byte choose what its miss is
  measured from, by which prediction had been closer nearby, halved these losses but cost 0.3%
  on photos; with "twice as close" as the bar the photos lose nothing, and the rest is left to
  coding such bands with both models.

Pictures that were JPEGs:

- the three planes coded with the lean kept (`Cb` leaning on `Y`, `Cr` on `Cb`) came out 5 to
  12% larger than without it, larger even than the planes coded as three separate grey images;
- a 640 x 480 piece of a phone photo at the max level: 189.0 KB as RGB with the first model,
  159.2 KB as three planes with it, 157.9 KB with the second model, 154.0 KB with a fit and
  contexts of their own for the first column and row of a block and for the four places of a
  colour group. Brightness is about five sixths of what remains;
- the place of the blocks matters where a picture was cut out of a JPEG: a microscope slide
  whose blocks begin at column 5 and row 3 is 1.6% smaller with the right place than with
  column 0 and row 0. A picture without visible blocks loses 0.5% to the block classes;
- a drawing in a few flat colours, 99.94% of whose pixels happen to be outputs of the
  conversion, came out twice as large this way: the other pixels, on the edges of shapes, had
  to be listed, and the list outweighed the 5 KB the file otherwise takes. Hence the rule that
  ties the list to the pixels that do not repeat.

Not done: 16-bit images are modelled a byte at a time, the low byte leaning on its high byte,
instead of as 16-bit numbers; on photographs with real 16-bit detail JPEG XL is up to 7% smaller
than the max level. A decoded JPEG holds far less than its pixels suggest: its colour planes
were a quarter of the size before the decoder doubled them, and every 8 x 8 block of brightness
was a handful of whole-number coefficients. Recovering those, which is to say the JPEG itself,
would shrink such a PNG several times over; imgpack stops at the three numbers per pixel. And
zlib's rule for storing an incompressible block uncoded is not part of the "as zlib would" block
table, so a PNG written with a tiny memory level (blocks of a hundred tokens) carries two bytes
per block.
