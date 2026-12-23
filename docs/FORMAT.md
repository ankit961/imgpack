# The packed file

All integers are little-endian. `u8`, `u32` are unsigned 8- and 32-bit values.

```
file    =  "IMP4"  u32 original_length  u32 crc32  chunk ...
```

- `"IMP4"` is the format tag. The digit is the format version; it changes whenever the coded
  data changes in a way older code could not read. Earlier versions were development formats
  and were never published.
- `original_length` is the size of the original file in bytes (below 4 GB).
- `crc32` is the standard CRC-32 (the zlib one) of the original file.
- The chunks, unpacked in order and concatenated, are the original file. Unpacking stops when
  `original_length` bytes have been produced, then the CRC is checked.

## Chunks

```
chunk   =  u8 0   u32 length   bytes                 raw bytes, copied to the output
        |  u8 1   jpeg                               one repacked JPEG
```

A raw chunk holds anything that is not a repackable JPEG: a file that is stored unchanged, data
in front of or after a JPEG, or the gap between two JPEGs in one file.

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

## Limits

- The original file must be smaller than 4 GB.
- An image of more than 2^22 blocks (about 170 megapixels at 4:2:0) is not repacked; it is
  stored in a raw chunk.
