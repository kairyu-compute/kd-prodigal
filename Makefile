##############################################################################
#   PRODIGAL (PROkaryotic DynamIc Programming Genefinding ALgorithm)
#   Copyright (C) 2007-2016 University of Tennessee / UT-Battelle
#
#   Code Author:  Doug Hyatt
#
#   Modified in TervurenCDS 0.1.0rc1 (2026): tervurencds target, pthreads,
#   portable ARM64/x86_64 C11 -O3 build, and libdeflate/zlib auto-detection.
#
#   This program is free software: you can redistribute it and/or modify
#   it under the terms of the GNU General Public License as published by
#   the Free Software Foundation, either version 3 of the License, or
#   (at your option) any later version.
#
#   This program is distributed in the hope that it will be useful,
#   but WITHOUT ANY WARRANTY; without even the implied warranty of
#   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#   GNU General Public License for more details.
#
#   You should have received a copy of the GNU General Public License
#   along with this program.  If not, see <http://www.gnu.org/licenses/>.
##############################################################################

SHELL   = /bin/sh
CC     ?= cc

USE_LIBDEFLATE ?= auto
USE_ZLIB       ?= auto

BASE_CFLAGS := -std=gnu11 -D_POSIX_C_SOURCE=200809L -pedantic -Wall -O3
EXTRA_CPPFLAGS :=
EXTRA_LIBS     := -lm -lpthread

# Detect libdeflate (MIT, GPL-3.0-compatible) for fast native .fa.gz reading
ifeq ($(USE_LIBDEFLATE),auto)
  PKG_LIBDEFLATE := $(shell pkg-config --exists libdeflate 2>/dev/null && echo yes)
  ifeq ($(PKG_LIBDEFLATE),yes)
    EXTRA_CPPFLAGS += -DHAVE_LIBDEFLATE $(shell pkg-config --cflags libdeflate)
    EXTRA_LIBS     += $(shell pkg-config --libs libdeflate)
  else ifneq ($(wildcard /opt/homebrew/include/libdeflate.h),)
    EXTRA_CPPFLAGS += -DHAVE_LIBDEFLATE -I/opt/homebrew/include
    EXTRA_LIBS     += -L/opt/homebrew/lib -ldeflate
  else ifneq ($(wildcard /usr/local/include/libdeflate.h),)
    EXTRA_CPPFLAGS += -DHAVE_LIBDEFLATE -I/usr/local/include
    EXTRA_LIBS     += -L/usr/local/lib -ldeflate
  else ifneq ($(wildcard /usr/include/libdeflate.h),)
    EXTRA_CPPFLAGS += -DHAVE_LIBDEFLATE
    EXTRA_LIBS     += -ldeflate
  endif
else ifeq ($(USE_LIBDEFLATE),1)
  ifneq ($(wildcard /opt/homebrew/include/libdeflate.h),)
    EXTRA_CPPFLAGS += -DHAVE_LIBDEFLATE -I/opt/homebrew/include
    EXTRA_LIBS     += -L/opt/homebrew/lib -ldeflate
  else
    EXTRA_CPPFLAGS += -DHAVE_LIBDEFLATE
    EXTRA_LIBS     += -ldeflate
  endif
endif

# Clean zlib fallback when libdeflate is disabled or absent
ifeq ($(findstring HAVE_LIBDEFLATE,$(EXTRA_CPPFLAGS)),)
  ifneq ($(USE_ZLIB),0)
    EXTRA_CPPFLAGS += -DHAVE_ZLIB
    EXTRA_LIBS     += -lz
  endif
endif

ALL_CFLAGS = $(BASE_CFLAGS) $(EXTRA_CPPFLAGS) $(CFLAGS)
LFLAGS     = $(EXTRA_LIBS) $(LDFLAGS)

TARGET  = tervurencds
SOURCES = bitmap.c dprog.c gene.c main.c metagenomic.c node.c sequence.c training.c terv_io.c terv_parallel.c
HEADERS = bitmap.h dprog.h gene.h metagenomic.h node.h sequence.h training.h terv_io.h terv_parallel.h
OBJECTS = $(SOURCES:.c=.o)

INSTALLDIR  = /usr/local/bin

all: $(TARGET)

$(TARGET): $(OBJECTS)
	$(CC) $(ALL_CFLAGS) -o $@ $^ $(LFLAGS)

# training.c holds 25 MB of static model initializers run once at startup;
# compiling it at -O1 avoids multi-minute GCC compile times without affecting
# runtime speed (all compute units compile at -O3).
training.o: training.c training.h
	$(CC) $(patsubst -O3,-O1,$(ALL_CFLAGS)) -c -o $@ $<

%.o: %.c $(HEADERS)
	$(CC) $(ALL_CFLAGS) -c -o $@ $<

install: $(TARGET)
	install -d -m 0755 $(INSTALLDIR)
	install -m 0755 $(TARGET) $(INSTALLDIR)

uninstall:
	-rm -f $(INSTALLDIR)/$(TARGET)

clean:
	-rm -f $(OBJECTS)

distclean: clean
	-rm -f $(TARGET) prodigal

.PHONY: all install uninstall clean distclean
