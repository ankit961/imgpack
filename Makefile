# imgpack: builds the command-line tool and a static library.
CC ?= cc
CFLAGS ?= -O2 -Wall -Wextra
AR ?= ar

all: imgpack

imgpack: imgpack.c imgpack_cli.c imgpack.h
	$(CC) $(CFLAGS) -o $@ imgpack.c imgpack_cli.c -lpthread

libimgpack.a: imgpack.c imgpack.h
	$(CC) $(CFLAGS) -c -o imgpack.o imgpack.c
	$(AR) rcs $@ imgpack.o

# make check PHOTOS=/path/to/images    packs, restores and compares every JPEG and PNG in the folder
check: imgpack
	./check_folder.sh $(PHOTOS)

# make test PHOTOS=/path/to/jpegs [SAMPLES=/path/to/other/images]    the full stress suite, JPEG and PNG, both levels
test:
	tests/run_all.sh $(PHOTOS) $(SAMPLES)

clean:
	rm -f imgpack imgpack.o libimgpack.a

.PHONY: all check test clean
