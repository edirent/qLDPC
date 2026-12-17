CC=gcc
CFLAGS=-O3 -march=native
BIN=exh dfs2 bbeval bbeval2 wit isd
all: $(BIN)
%: %.c
	$(CC) $(CFLAGS) -o $@ $<
clean:
	rm -f $(BIN)
