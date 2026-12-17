# GCC on Linux. Keep assertions enabled. OUT may be an absolute directory.
CXX ?= g++
OUT ?= build
ARCH ?= -march=native
CXXFLAGS ?= -O3 -Wall -Wextra
FLAGS := -std=c++17 -fopenmp -DKOLA_HUGEPAGES $(ARCH) $(CXXFLAGS) -UNDEBUG
PROGRAMS := $(basename $(wildcard *.cpp))
BINS := $(addprefix $(OUT)/,$(PROGRAMS)) $(OUT)/stack_sample

.PHONY: all variants gather check smoke
all: $(BINS)
variants: $(OUT)/full_stack $(OUT)/portable_blocks
# Optional target for AVX-512F machines. 'charged' works without this.
gather: $(OUT)/gather $(OUT)/folded_gather $(OUT)/odd_gather

$(OUT):
	mkdir -p "$@"

$(OUT)/%: %.cpp $(wildcard *.hpp) | $(OUT)
	$(CXX) $(FLAGS) $< -o "$@"

$(OUT)/stack_sample: bound_sample.cpp $(wildcard *.hpp) | $(OUT)
	$(CXX) $(FLAGS) -DKOLA_STACK $< -o "$@"

$(OUT)/full_stack: stack_bound.cpp $(wildcard *.hpp) | $(OUT)
	$(CXX) $(FLAGS) -DKOLA_FULL_STACK $< -o "$@"

$(OUT)/portable_blocks: alternating_blocks.cpp $(wildcard *.hpp) | $(OUT)
	$(CXX) $(FLAGS) -DKOLA_PORTABLE $< -o "$@"

$(OUT)/gather: charged.cpp $(wildcard *.hpp) | $(OUT)
	$(CXX) $(FLAGS) -DKOLA_GATHER $< -o "$@"

$(OUT)/folded_gather: folded.cpp $(wildcard *.hpp) | $(OUT)
	$(CXX) $(FLAGS) -DKOLA_GATHER $< -o "$@"

$(OUT)/odd_gather: odd_circles.cpp $(wildcard *.hpp) | $(OUT)
	$(CXX) $(FLAGS) -DKOLA_GATHER $< -o "$@"

check:
	python3 -B check.py

smoke: all variants
	python3 -B smoke.py --bin "$(OUT)"
