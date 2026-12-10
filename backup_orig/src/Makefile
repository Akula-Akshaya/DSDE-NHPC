CC      = mpicc
CFLAGS  = -O2 -Wall -g -lm
SRCS    = benchmark.c pex.c pcx.c rsx.c nbx.c
TARGET  = benchmark

all: $(TARGET)

$(TARGET): $(SRCS) common.h
	$(CC) $(CFLAGS) -o $(TARGET) $(SRCS) -lm

clean:
	rm -f $(TARGET) *.o

.PHONY: all clean
