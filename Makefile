CC = gcc
NASM = nasm
CFLAGS = -O2 -mavx2
NASMFLAGS = -f elf64

OBJS_ASM = laplacian_kernel.o power_iteration.o conservation_ratio.o spectral_gap.o
OBJS = test_main.o $(OBJS_ASM)

all: test_conservation

%.o: %.asm
	$(NASM) $(NASMFLAGS) $< -o $@

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

test_conservation: $(OBJS)
	$(CC) $(CFLAGS) $(OBJS) -lm -o $@

clean:
	rm -f *.o test_conservation test_simple test_pi test_cr

.PHONY: all clean
