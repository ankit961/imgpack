# The packed file

All integers are little-endian. `u8`, `u32` are unsigned 8- and 32-bit values.

```
file    =  "IMP4"  u32 original_length  u32 crc32  chunk ...
```

- `"IMP4"` is the format tag. The digit is the format version; it changes whenever the coding of
  an existing chunk type changes. A new chunk type does not change it: a library that does not
  know the type (the first release had no PNG chunk) reports such a file as damaged. Earlier
  versions were development formats and were never published.
- The PNG coding has been replaced once, and the new one took a new chunk type (3) instead of a
  new tag. Chunk type 2, the first PNG coding, is still unpacked but no longer written, so files
  packed by that release remain readable and JPEG files are unaffected.
- `original_length` is the size of the original file in bytes (below 4 GB).
- `crc32` is the standard CRC-32 (the zlib one) of the original file.
- The chunks, unpacked in order and concatenated, are the original file. Unpacking stops when
  `original_length` bytes have been produced, then the CRC is checked.

## Chunks

```
chunk   =  u8 0   u32 length   bytes                 raw bytes, copied to the output
        |  u8 1   jpeg                               one repacked JPEG
        |  u8 3   png                                one repacked PNG
        |  u8 2   png, first coding                  read only: see "PNG chunk of type 2"
```

A raw chunk holds anything that is not a repackable JPEG or PNG: a file that is stored unchanged,
data in front of or after an image, or the gap between two images in one file.

## JPEG chunk

```
jpeg    =  u32 header_length
           header                                   the JPEG from SOI to the end of the SOS header, verbatim
           u8  final_pad                            value of the padding bits after the last MCU
           u8  flags                                bit 0: the padding bit used before restart markers
                                                    bits 1-2: level (1 fast, 2 max)
           u8  band_count                           1 to 255
           band_count x ( u32 coded_length          bytes of this band's coded data
                          u8  bits_used             bits of the band's first scan byte that belong to the band before
                          u8  bit_value )           the value of those bits
           coded data of all bands, one after another
```

After the last band the unpacker appends nothing else: the scan it rebuilds ends with the
padding bits and the EOI marker.

Band `k` of `n` covers MCU rows `floor(k * rows / n)` up to, not including,
`floor((k + 1) * rows / n)`, where `rows` is the image's number of MCU rows. The packer picks
`n` from the image size and the level; the unpacker reads it from the file.

`bits_used` and `bit_value` let every band's scan bytes be rebuilt independently: a band rarely
starts on a byte boundary, so its first byte begins with bits that the band before produced.

## Coded data of a band, fast level

```
band    =  fchunk ...
fchunk  =  u32 blocks                               8x8 blocks coded in this chunk, at least 1
           u32 state_a  u32 state_a2  u32 state_b   the three rANS states to start reading with
           16-bit words                             read in order as the states run low
```

Blocks are in coding order: component after component, raster order within a component. A chunk
ends at a block boundary; the packer closes one whenever its symbol buffer is nearly full. When a
chunk's blocks are all decoded, each of the three states must equal 65536, and after the last
chunk the band's data must be used up exactly. Anything else means the file is damaged.

The symbols themselves, their order and their probabilities are defined by the model in
`imgpack.c` (`block_fast`) and described in `ALGORITHM.md`.

## Coded data of a band, max level

One binary arithmetic-coded stream: the bit decisions of `code_block_max` in coding order,
followed by four bytes that flush the coder.

## PNG chunk

```
png     =  u32 head_length   head                   the file up to the first IDAT chunk: signature, IHDR, anything else
           u32 tail_length   tail                   the file from the end of the last IDAT chunk to the end of IEND
           u32 idat_count                           number of IDAT chunks, at least 1
           u32 idat_size                            size of every IDAT chunk but the last; or 0xFFFFFFFF, followed by
           [ idat_count x u32 size ]                  every chunk's size
           2 bytes                                  the zlib stream's header
           u8  end_pad                              the bits that fill the last byte after the final deflate block
           u8  mode                                 0 (A), 1 (B) or 2 (C)
           mode 0:  u8 strategy  u8 level  u8 filtered  u8 memory_level  u8 window_bits
                    u32 length  corrections
                    u32 length  block_table
                    pixels
           mode 1:  u32 length  block_table
                    u32 length  tokens_and_literals
           mode 2:  u32 length  block_table
                    u32 length  tokens
                    pixels
pixels  =  [ u32 length  filter_bytes ]              only for an interlaced image of 8 bits a sample or more
           u8 band_count                            1 to 255
           band_count x u32 length                  bytes of each band, its kind byte included
           the bands, one after another
band    =  u8 kind                                  0 plain, 1 drawing, 2 bit by bit (first model), 3 bit by bit
                                                    (second model); 16 more if the band holds Y, Cb, Cr
           [ ycc_lists ]                            only if 16 was added
           coded rows
ycc_lists = u8 grid                                 where the JPEG's 8 x 8 blocks begin: column + 8 * row, 0 to 63
            u8 changes                              0 to 255
            changes x ( u8 Cb  u8 Cr  u8 delta )    delta (as a signed byte) is added to the green table at (Cb, Cr)
            count listed                            pixels that fit no triple
            listed x ( count gap                    pixels between this one and the one listed before (from the
                                                    band's first pixel, for the first), in row order
                       u8 dR  u8 dG  u8 dB )        added to the pixel, modulo 256, after the conversion
```

The unpacker rebuilds the image data in three steps. It decodes the *filtered bytes* (each
scanline behind its filter byte, in the order the PNG stores them, `nfilt` bytes in all, known
from IHDR). It obtains the *tokens*: the deflate stream's sequence of literals and matches.
It then writes the zlib stream: the 2 header bytes, the deflate blocks as the block table says,
`end_pad`, and the Adler-32 of the filtered bytes; cuts it into IDAT chunks of the recorded sizes
(when `idat_size` is given, the last chunk takes what is left), each with its length, the type
`IDAT` and a freshly computed CRC; and puts `head` in front and `tail` behind.

Band `k` of `n` covers image rows `floor(k * height / n)` up to `floor((k + 1) * height / n)`.
A band never looks at the row above its first one.

An interlaced image of 8 bits a sample or more is coded as if it were not interlaced: its bands
hold the image's ordinary rows, each behind a zero byte where a filter byte would be. The
unpacker distributes the pixels over the seven passes afterwards. The real filter bytes, one for
every row of every pass in the order of the file, come first as `filter_bytes`: a stream of
`fchunk`s whose unit is 64 filter bytes, each byte a symbol in the context of the filter byte
before it in the same pass. An interlaced image with fewer than 8 bits per sample is a single
band that holds its seven passes one after another, each row behind its own filter byte.

### Coded streams

Plain and drawing bands, `tokens_and_literals` and `tokens` are streams of the same kind as a
fast-level JPEG band: `fchunk`s as described above. The unit that a chunk counts, in place of
8x8 blocks, is:

- in a plain band, 64 bytes of filtered data, filter bytes included (the last unit may be shorter);
- in a drawing band, 8 steps, where a step is a row's filter byte or one token;
- in the two token streams, 16 tokens or stored-block bytes.

A band of kind 2 or 3 is one binary arithmetic-coded stream, like a max-level JPEG band: the bit
decisions of `prow_max` and of `px_byte_max` (kind 2) or `px_byte_max2` (kind 3) in coding order,
followed by four bytes that flush the coder.

The packer chooses the kind of each band by itself: at the fast level 0 or 1; at the max level
3 for a photograph, and for any other band the smallest of 0 or 1, 2 and 3. The unpacker follows
the kind byte and does not need to know the level. The symbols and their contexts are defined in
`imgpack.c` (`px_byte`, `prow_flat`, `px_byte_max`, `px_byte_max2`, `pb_run`, `pc_run`) and
described in `ALGORITHM.md`.

### Bands that hold Y, Cb, Cr

Only in an image of 8 bits a sample with colour type 2 or 6 (RGB, RGBA) that is not coded pass
by pass. The first three bytes of each pixel in the coded rows are then not red, green and blue
but the `Y`, `Cb` and `Cr` of a JPEG; a fourth byte is alpha as usual. No byte leans on another
in such a band. After decoding the rows the unpacker turns every pixel back, with
`x = Cb - 128`, `z = Cr - 128` and `>>` an arithmetic shift:

```
R = clip( Y + ((91881 * z + 32768) >> 16) )
G = clip( Y + ((-22554 * x - 46802 * z + 32768) >> 16) + change(Cb, Cr) )
B = clip( Y + ((116130 * x + 32768) >> 16) )
```

where `clip` holds a value to 0..255 and `change` is 0 except at the places listed in `changes`.
Then it adds the three differences of each listed pixel. A pixel index beyond the band is an
error. `grid` is used only by kind 3 (see `px_byte_max2`): it shifts the rows and columns
that count as the first of an 8 x 8 block, and the 2 x 2 groups of the colour planes.

A drawing band's rows may copy pixels from any earlier row of the same band (of the same pass,
where an interlaced image is coded pass by pass), never from another band.

### Mode 0 (A): the compressor's settings

`strategy` is 0 (zlib chooses by `level`, 1 to 9), 1 (zlib, Huffman only), 2 (zlib, RLE) or 3
(not zlib but miniz at its fastest setting; then `level` is 1 if the blocks marked in the block
table start a new piece of input, 2 if none does). `filtered` is 1 for zlib's `Z_FILTERED`;
`memory_level` is 1 to 9 and `window_bits` 9 to 15. The unpacker runs that compressor's match
finder with these settings over the filtered bytes to get the tokens.

`corrections` lists the tokens that differ from what that compressor would have produced:

```
correction  =  count                                tokens since the previous correction (since the start, for the first)
               token
token       =  u8 0                                 a literal
            |  u8 length - 2  u16 distance - 1      a match; 255 stands for lengths 257 and 258, told apart by
                                                    the top bit of the 16-bit field (set for 258)
```

A `count` is written 7 bits per byte, lowest bits first, with the top bit of a byte meaning that
more follow. After a correction the unpacker carries on from the corrected token.

### Block table

```
block_table =  u8 1   count nblocks                 mode 0 only: zlib's own blocks
            |  u8 0   count nblocks   nblocks x block
block       =  count tokens                         tokens in the block; for a stored block: in mode 0 the tokens the
                                                    emulation produces for its bytes, in modes 1 and 2 its bytes
               u8 kind                              0 stored, 1 fixed codes, 2 dynamic with zlib's code lengths,
                                                    3 dynamic with the header given; +64: miniz began a new piece of
                                                    input with this block (mode 0, strategy 3); +128: a byte follows
               [ u8 pad ]                             with the padding bits in front of a stored block's length
               [ count bits   header ]              kind 3: the block's code-length header, bit for bit
```

In the first form every block but the last holds `2^(memory_level + 6) - 1` tokens and the last
holds the rest, and each block is written with fixed or dynamic codes as zlib would choose
(dynamic unless the fixed codes are no larger). `kind` 2 builds the code lengths exactly as
zlib's `trees.c` does; `kind` 3 covers compressors that build them differently. In modes 1 and 2
the bytes of a stored block are not tokens of the stream; mode 1 codes them as literals and mode
2 takes them from the pixels.

## Earlier files

A chunk of type 3 written by the release before Y, Cb, Cr and the second model has bands of
kinds 0, 1 and 2 only, coded exactly as they still are, and unpacks unchanged.

## PNG chunk of type 2

The layout is the same as above with two differences, both in the pixels:

- a band has no kind byte and is always plain, and an interlaced image is always a single band
  holding its seven passes one after another, with no separate filter bytes;
- the pixel model is the first one: it has no linear prediction. The first of the two size-class
  tables is chosen by the byte's place in the pixel, the energy in 24 steps and the class of the
  byte before; the third sign context is the sign of the miss above. In `imgpack.c` the two
  models share `px_byte`, which takes the older path when the chunk type is 2.

Mode B's literals use the same older model. Everything else (the block table, the corrections,
the token streams) is unchanged between the two types.

## Limits

- The original file must be smaller than 4 GB.
- A JPEG of more than 2^22 blocks (about 170 megapixels at 4:2:0) is not repacked; it is
  stored in a raw chunk. So is a PNG with more than 2^29 filtered bytes (about 170 megapixels
  of 8-bit RGB).
