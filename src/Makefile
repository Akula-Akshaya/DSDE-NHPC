CC      = mpicc
CFLAGS  = -std=gnu99 -O2 -Wall -Wextra -g
LDLIBS  = -lm
SRCS    = benchmark.c pex.c pcx.c rsx.c nbx.c
TARGET  = benchmark

all: $(TARGET)

$(TARGET): $(SRCS) common.h
	$(CC) $(CFLAGS) -o $(TARGET) $(SRCS) $(LDLIBS)

clean:
	rm -f $(TARGET) *.o

.PHONY: all clean
