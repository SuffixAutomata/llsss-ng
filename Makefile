CXX ?= c++
CXXFLAGS ?= -O3 -DNDEBUG -std=c++20 -Wall -Wextra -Wpedantic
HOST_ARCH := $(shell uname -m)
ifneq ($(filter arm64 aarch64,$(HOST_ARCH)),)
NATIVE_FLAGS ?= -mcpu=native
else
NATIVE_FLAGS ?= -march=native
endif
CPPFLAGS ?=
LDFLAGS ?=
ZSTD_CPPFLAGS := $(if $(ZSTD_LIBS),-DRLIFE_ZSTD)

TARGET := rlife
SOURCES := src/main.cpp src/rlife/partition.cpp src/rlife/boundary_search.cpp src/rlife/terminal_search.cpp src/rlife/row_search.cpp src/rlife/frontier.cpp src/rlife/lattice_cycle.cpp
OBJECTS := $(SOURCES:.cpp=.o) src/rlife/indexed_executor.o
HEADERS := $(wildcard src/rlife/*.hpp)

.PHONY: all clean test

all: $(TARGET)

$(TARGET): $(OBJECTS)
	$(CXX) $(OBJECTS) $(LDFLAGS) -fopenmp $(ZSTD_LIBS) -o $@

src/main.o: src/main.cpp $(HEADERS)
	$(CXX) $(CPPFLAGS) $(ZSTD_CPPFLAGS) $(CXXFLAGS) $(NATIVE_FLAGS) -Isrc -c $< -o $@

src/rlife/%.o: src/rlife/%.cpp $(HEADERS)
	$(CXX) $(CPPFLAGS) $(ZSTD_CPPFLAGS) $(CXXFLAGS) $(NATIVE_FLAGS) -Isrc -c $< -o $@

src/rlife/indexed_executor.o: src/rlife/indexed_executor.cpp src/rlife/indexed_executor.hpp
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(NATIVE_FLAGS) -fopenmp -Isrc -c $< -o $@

clean:
	rm -f $(TARGET) $(OBJECTS)

build/odd7: experiments/adaptive/odd7.cpp src/rlife/indexed_executor.cpp $(HEADERS)
	mkdir -p build
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(NATIVE_FLAGS) -Isrc $< src/rlife/indexed_executor.cpp $(LDFLAGS) -fopenmp -o $@

build/structural_regression: tests/structural_regression.cpp $(HEADERS) src/rlife/indexed_executor.o
	mkdir -p build
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(NATIVE_FLAGS) -Isrc $< src/rlife/indexed_executor.o $(LDFLAGS) -fopenmp -o $@

build/boundary_regression: tests/boundary_regression.cpp $(HEADERS) src/rlife/indexed_executor.o
	mkdir -p build
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(NATIVE_FLAGS) -Isrc $< src/rlife/indexed_executor.o $(LDFLAGS) -fopenmp -o $@

build/lattice_regression: tests/lattice_regression.cpp $(HEADERS)
	mkdir -p build
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(NATIVE_FLAGS) -Isrc $< $(LDFLAGS) -o $@

build/frontier_projection: tests/frontier_projection.cpp $(HEADERS)
	mkdir -p build
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(NATIVE_FLAGS) -Isrc $< $(LDFLAGS) -o $@

test: $(TARGET) build/structural_regression build/boundary_regression build/lattice_regression build/frontier_projection
	bash tests/search_regression.sh ./$(TARGET)
	./build/structural_regression
	./build/boundary_regression
	./build/lattice_regression
	./build/frontier_projection
	python3 tests/lattice_rows.py ./$(TARGET)
	python3 tests/boundary_search.py ./$(TARGET)
	python3 tests/adaptive_checkpoint.py ./$(TARGET)
	python3 tests/frontier.py ./$(TARGET) $(if $(ZSTD_LIBS),--zstd)
	python3 tests/frontier_live.py ./$(TARGET) $(if $(ZSTD_LIBS),--zstd)
