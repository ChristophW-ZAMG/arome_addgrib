SHELL = /bin/sh

TARGET = temponheights.o VertIntpolLinExtra.o snowline.o visibility.o  func_show.o showalter.o trigger.o symbol_ww.o make_symbol_and_ww.o addgrib


all: $(TARGET)

clean:
	rm -f *.o *.so

.PHONY: addgrib clean all

cc_comp = icc

f90_comp = ifort

CFLAGS = -Wall -fPIC -c
FFLAGS = -fPIC -c 

SOURCES = $(shell echo *.c *.f90)
OBJECTS = $(shell echo *.o)

temponheights.o: temponheights.c
	$(cc_comp) $(CFLAGS) $<


VertIntpolLinExtra.o: VertIntpolLinExtra.f90
	$(f90_comp) $(FFLAGS) $<

snowline.o: snowline.c
	$(cc_comp) $(CFLAGS) $<

visibility.o: visibility.c
	$(cc_comp) $(CFLAGS) $< 

func_show.o: func_show.f90
	$(f90_comp) $(FFLAGS) $<

showalter.o: showalter.c 
	$(cc_comp) -g -std=c89 -fPIC -c $< 

trigger.o: trigger.c
	$(cc_comp) $(CFLAGS) $<

make_symbol_and_ww.o: make_symbol_and_ww.f90
	$(f90_comp) -nofor-main -fPIC -c $<

symbol_ww.o: symbol_ww.c 
	$(cc_comp) $(CFLAGS) $<


addgrib: $(OBJECTS) 
	$(f90_comp) -shared -o addgrib.so $(OBJECTS) -Wl,--allow-multiple-definition 
