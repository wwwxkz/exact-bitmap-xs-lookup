CC = gcc
ARCH ?= native
CFLAGS ?= -O3 -std=gnu17 -fopenmp -ffp-contract=off -flto
FLAGS = $(CFLAGS) -march=$(ARCH)
VENDOR = vendor/xsbench
COMMON = $(addprefix $(VENDOR)/,GridInit.c Materials.c Simulation.c XSutils.c io.c)
HEADERS = src/coordinate_map.h src/energy_index.h src/workload.h $(VENDOR)/XSbench_header.h
INDEX = src/energy_index.c src/coordinate_map.c
BUILD ?= build

.PHONY: all test test-extension test-overflow clean
all: $(BUILD)/bench $(BUILD)/xsbench $(BUILD)/real_bench

$(BUILD):
	mkdir -p $@

$(BUILD)/verify: src/verify.c $(INDEX) $(COMMON) $(HEADERS) Makefile | $(BUILD)
	$(CC) $(FLAGS) -DOPENMP -I$(VENDOR) $(filter %.c,$^) -o $@ -lm

$(BUILD)/verify_extension: src/verify_extension.c $(INDEX) $(COMMON) $(HEADERS) Makefile | $(BUILD)
	$(CC) $(FLAGS) -DOPENMP -I$(VENDOR) $(filter %.c,$^) -o $@ -lm

$(BUILD)/real_bench: src/real_bench.c src/anchored_index.c src/coordinate_map.c $(COMMON) src/anchored_index.h $(HEADERS) Makefile | $(BUILD)
	$(CC) $(FLAGS) -DOPENMP -I$(VENDOR) $(filter %.c,$^) -o $@ -lm

$(BUILD)/bench: src/bench.c $(INDEX) $(COMMON) $(HEADERS) Makefile | $(BUILD)
	$(CC) $(FLAGS) -DOPENMP -I$(VENDOR) $(filter %.c,$^) -o $@ -lm

$(BUILD)/xsbench: $(VENDOR)/Main.c $(COMMON) $(HEADERS) Makefile | $(BUILD)
	$(CC) $(FLAGS) -DOPENMP -I$(VENDOR) $(filter %.c,$^) -o $@ -lm

test: $(BUILD)/verify
	$(BUILD)/verify edges
	$(BUILD)/verify

test-extension: $(BUILD)/verify_extension
	$(BUILD)/verify_extension edges
	$(BUILD)/verify_extension

test-overflow: $(BUILD)/real_bench
	$(BUILD)/real_bench overflow

clean:
	rm -rf $(BUILD)
