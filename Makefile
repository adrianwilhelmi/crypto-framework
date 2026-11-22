CXXFLAGS= -O3 -Wall -Wextra -Wpedantic -g -std=c++20 -Isrc -Itest -fconstexpr-ops-limit=200000000
BENCH_FLAGS = -DNDEBUG -Ibench
CXX=g++

TARGET = run_tests
BENCH_TARGET = run_bench

BENCH_SRC = bench/inverse_bench.cpp bench/exp_bench.cpp bench/bench.cpp
BENCH_HEADERS = bench/bench_framework.hpp

SRC = test/main.cpp test/test_fp.cpp test/test_fpk.cpp test/test_elliptic.cpp test/test_serial.cpp test/test_bigint.cpp test/test_e2e.cpp
HEADERS = src/fp.hpp src/utils.hpp src/polynomial_utils.hpp src/bigint.hpp src/fpk.hpp src/elliptic.hpp src/serializer.hpp

.PHONY: all run clean bench

all:$(TARGET)

$(TARGET): $(SRC) $(HEADERS)
	$(CXX) $(CXXFLAGS) $(SRC) -o $(TARGET)

run: $(TARGET)
	./$(TARGET)

bench: $(BENCH_SRC) $(HEADERS) $(BENCH_HEADERS)
	$(CXX) $(CXXFLAGS) $(BENCH_SRC) -o $(BENCH_TARGET)
	./$(BENCH_TARGET)

clean:
	rm -rf $(TARGET) $(BENCH_TARGET)
