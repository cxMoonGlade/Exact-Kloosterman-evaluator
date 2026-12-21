# Build the two native libraries of the evaluator.
#
#   make            build _native/libacq.so and _native/exact.so
#   make test       build, then run the unit tests
#
# Requires a C++20 compiler and GMP with its C++ bindings (gmpxx).
# Set GMP=/prefix when GMP is outside the default search path, and
# PYTHON=/path/to/python for an interpreter that has gmpy2.
PYTHON ?= python3
CXXFLAGS ?= -std=c++20 -O3 -march=native -fPIC -Wall -Wextra
ifdef GMP
CPPFLAGS += -I$(GMP)/include
LDFLAGS += -L$(GMP)/lib -Wl,-rpath,$(GMP)/lib
endif
LDLIBS := -lgmpxx -lgmp
OUT := _native

.PHONY: all test clean
.DELETE_ON_ERROR:
all: $(OUT)/libacq.so $(OUT)/exact.so

$(OUT)/libacq.so: src/acq/acquire.cpp src/query/fastint.hpp
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -shared $< -o $@ $(LDFLAGS) $(LDLIBS)
$(OUT)/exact.so: src/query/exact.cpp $(wildcard src/query/*.hpp)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -shared $< -o $@ $(LDFLAGS) $(LDLIBS)

test: all
	cd .. && $(PYTHON) -B -m unittest discover -s ah_exact/tests -t .
clean:
	rm -f $(OUT)/*.so
