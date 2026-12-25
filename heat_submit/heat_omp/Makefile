# Better to just add the pin binary to your $PATH
#PIN_ROOT=~/projects/pin/

.PHONY: run_with_tracing traces clean
PIN_ROOT=/mnt/d/courses/multicore_processor_systems/labs/lab_ass_0/assignmet4/pin-external-4.2-99776-g21d818fa2-gcc-linux
MCPS_TRACER_ROOT=/mnt/d/courses/multicore_processor_systems/labs/lab_ass_0/assignmet4/mcps-tracer

# Take number of threads from environment var P, use 2 as default
P ?= 2

CURR_DIR=$(notdir $(basename $(shell pwd)))
PRJ=$(CURR_DIR)
SRC=$(wildcard *.c)
OBJ=$(patsubst %.c,%.o,$(SRC))
ANNOT_LIB=../lib/libannotation.a

CC=gcc
INCLUDES=-I../include
ifndef DEBUG
CFLAGS=-O2 -std=gnu99 -lm -fopenmp
LDFLAGS=-L../lib -lannotation -lm -fopenmp
else
CFLAGS=-O0 -g3 -std=gnu99 -fsanitize=address -fopenmp
LDFLAGS=-L../lib -lm -fsanitize=address -fopenmp
endif

all: $(PRJ)

$(ANNOT_LIB):
	make -C ../lib

$(PRJ): $(OBJ) $(ANNOT_LIB)
	$(CC) $(CFLAGS) $(INCLUDES) $(OBJ) -o $@ $(LDFLAGS)

%.o: %.c
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

run_with_tracing: all
	$(PIN_ROOT)/pin -t $(MCPS_TRACER_ROOT)/tool/obj-intel64/tracer.so -- ./$(PRJ) -i 1 -p $(P)

traces: run_with_tracing
	$(MCPS_TRACER_ROOT)/scripts/trace_converter.py address_log memory_trace.trf

memory_trace.trf: address_log.00
	$(MCPS_TRACER_ROOT)/scripts/trace_converter.py address_log $@

clean:
	-rm -f $(OBJ) $(PRJ) address_log.* memory_trace.trf
	-make -C ../lib clean
