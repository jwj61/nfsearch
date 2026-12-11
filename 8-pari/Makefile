CC = gcc

INFILEPATH=\"$(CURDIR)/Inputs\"

CFLAGS = -O2 -Wall -I/usr/local/include/pari -L/usr/local/lib \
  -DDEG=8 -DINFILES=$(INFILEPATH)

FILES = c-generics.o c-qfilter.o c-degree_dep.o wild-file.o inc_primes.o \
        tgen.o

INCS = c-target.h c-doout.h

all:    c8

c8:	$(FILES) c8-main.o
	$(CC) $(CFLAGS) -o c8 $(FILES) c8-main.o -lpari -lm

clean:
	rm -f *.o c8

c-target.h:

c-doout.h:

# Every object depends on the shared headers, so a change to c-target.h or c-doout.h
# (symlinks into common-pari) rebuilds everything.  (This rule comes last: the first
# rule of a Makefile is the default goal.)
OBJS = $(patsubst %.c,%.o,$(wildcard *.c))
$(OBJS): $(INCS)
