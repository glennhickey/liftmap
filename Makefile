# liftmap -- see doc/SPEC.md
CC      ?= cc
CFLAGS  ?= -std=c99 -O2 -g -Wall -Wextra
CPPFLAGS += -D_POSIX_C_SOURCE=200809L -D_GNU_SOURCE
LDLIBS  += -lz -lpthread

SRC  = src/lmap_codec.c src/lmap_io.c src/lmap_io_curl.c src/lmap_file.c src/lmap_build.c src/lmap_chain.c

# make HTTP=1: an HTTP(S) backend over libcurl, so lmap_open (and bin/liftmap) read URLs.
ifeq ($(HTTP),1)
CPPFLAGS += -DLMAP_HTTP
LDLIBS   += -lcurl
endif
OBJ  = $(SRC:.c=.o)
LIB  = libliftmap.a
TESTBINS = bin/xcheck bin/roundtrip bin/robust bin/query bin/fuzz_reader bin/sections bin/remote
# Test builds: the longest stored run (and chunk span) lowered from 2^32 - 1 to
# LMAP_TEST_RUN_CAP, a variable the test may change, so make check splits runs into pieces
# on tiny inputs (SPEC 1.2a).  Built from the sources, never from libliftmap.a.
CAPBINS  = bin/cap/liftmap bin/cap/query

all: $(LIB) bin/liftmap $(TESTBINS) $(CAPBINS)

$(LIB): $(OBJ)
	$(AR) rcs $@ $(OBJ)

bin/%: tests/%.c $(LIB) | bin
	$(CC) $(CFLAGS) $(CPPFLAGS) -o $@ $< $(LIB) $(LDLIBS)

bin/liftmap: tools/liftmap.c $(LIB) | bin
	$(CC) $(CFLAGS) $(CPPFLAGS) -o $@ $< $(LIB) $(LDLIBS)

bin/cap/liftmap: tools/liftmap.c $(SRC) src/*.h | bin
	mkdir -p bin/cap
	$(CC) $(CFLAGS) $(CPPFLAGS) -DLMAP_TEST_RUN_CAP=40 -o $@ tools/liftmap.c $(SRC) $(LDLIBS)

bin/cap/query: tests/query.c $(SRC) src/*.h | bin
	mkdir -p bin/cap
	$(CC) $(CFLAGS) $(CPPFLAGS) -DLMAP_TEST_RUN_CAP=40 -o $@ tests/query.c $(SRC) $(LDLIBS)

bin:
	mkdir -p bin

# Self-contained: generated data only.  roundtrip/query/xcheck take real runs from a caller
# (see their usage lines); robust also runs inside test_tools on a generated file.  The
# second test_tools pass runs bin/cap/liftmap, whose runs past 40 bases are stored as
# pieces in order a and refused in order b: every answer must be the same.
check: all
	bin/sections $${TMPDIR:-/tmp}/liftmap_sections_test.lmap
	python3 tests/test_tools.py bin
	python3 tests/test_tools.py bin/cap 40
	d=$$(mktemp -d $${TMPDIR:-/tmp}/liftmap_pieces.XXXXXX) && bin/query long $$d && bin/cap/query pieces $$d && rm -rf $$d

clean:
	rm -f $(OBJ) $(LIB); rm -rf bin

.PHONY: all check clean
