# Makefile for standalone splat_process binary
# Compiles process_bam.cpp + main.cpp against htslib (no R dependency)
#
# Usage:
#   make                    # auto-detect htslib via pkg-config
#   make HTSLIB=/path/to   # manual htslib prefix

CXX      ?= g++
CXXFLAGS ?= -std=c++17 -O2 -Wall
TARGET    = splat_process
SRCDIR    = src

SOURCES = $(SRCDIR)/process_bam.cpp main.cpp
HEADERS = $(SRCDIR)/process_bam.h

# ---- htslib detection -------------------------------------------------------
# Priority: (1) user-supplied HTSLIB=, (2) pkg-config, (3) common paths

ifdef HTSLIB
  HTS_CFLAGS = -I$(HTSLIB)/include
  HTS_LIBS   = -L$(HTSLIB)/lib -lhts -Wl,-rpath,$(HTSLIB)/lib
else ifneq ($(shell pkg-config --exists htslib 2>/dev/null && echo yes),)
  HTS_CFLAGS = $(shell pkg-config --cflags htslib)
  HTS_LIBS   = $(shell pkg-config --libs htslib)
else ifneq ($(wildcard /opt/homebrew/include/htslib/sam.h),)
  HTS_CFLAGS = -I/opt/homebrew/include
  HTS_LIBS   = -L/opt/homebrew/lib -lhts
else ifneq ($(wildcard /usr/local/include/htslib/sam.h),)
  HTS_CFLAGS = -I/usr/local/include
  HTS_LIBS   = -L/usr/local/lib -lhts
else ifneq ($(wildcard $(HOME)/htslib/include/htslib/sam.h),)
  HTS_CFLAGS = -I$(HOME)/htslib/include
  HTS_LIBS   = -L$(HOME)/htslib/lib -lhts
else
  $(error htslib not found. Install it or set HTSLIB=/path/to/htslib)
endif

INCLUDES = -I$(SRCDIR) $(HTS_CFLAGS)

# ---- build rules ------------------------------------------------------------

.PHONY: all clean

all: $(TARGET)

$(TARGET): $(SOURCES) $(HEADERS)
	$(CXX) $(CXXFLAGS) $(INCLUDES) -o $@ $(SOURCES) $(HTS_LIBS)
	@echo "Built: $(TARGET)"
	@echo "Test:  ./$(TARGET) sample.bam out.csv 500000 30 1000 10"

clean:
	rm -f $(TARGET)
