
target = arome_decum_radiation  aromegeopotheight  aromesnowline  arometotalprec  aromevisibility arome_ff_and_ddd arometemponheights  arometrigger aromesymb_ww arome_symbol_ww aromeshowalter

all: $(target)

clean:
	rm -f *.o
	rm -f arome_decum_radiation  aromegeopotheight  aromesnowline  arometotalprec  aromevisibility  arome_ff_and_ddd arometemponheights  arometrigger arome_symbol_ww aromesymb_ww aromeshowalter 

cc_comp = icc

f90_comp = ifort

arometotalprec: arometotalprec.o
	$(cc_comp) $< -L../gribw -lgribw -o ../bin/$@

arometotalprec.o: arometotalprec.c
	$(cc_comp) -c -I../gribw $<


aromegeopotheight: aromegeopotheight.o
	 $(cc_comp) $< -L../gribw -lgribw -o ../bin/$@

aromegeopotheight.o: aromegeopotheight.c
	 $(cc_comp) -c -I../gribw $<


arome_decum_radiation: arome_decum_radiation.o
	 $(cc_comp) $< -L../gribw -lgribw -o ../bin/$@

arome_decum_radiation.o: arome_decum_radiation.c
	$(cc_comp) -c -I../gribw $<


arometemponheights: arometemponheights.o VertIntpolLinExtra.o
	$(f90_comp) -nofor-main VertIntpolLinExtra.o $< -L../gribw -lgribw -o ../bin/$@

arometemponheights.o: arometemponheights.c
	$(cc_comp) -c -I../gribw $<


VertIntpolLinExtra.o: VertIntpolLinExtra.f90
	$(f90_comp) -c $<


aromesnowline: aromesnowline.o
	$(cc_comp) $< -L../gribw -lgribw -o ../bin/$@

aromesnowline.o: aromesnowline.c
	$(cc_comp) -c -I../gribw $<


aromevisibility: aromevisibility.o
	$(cc_comp) $< -L../gribw -lgribw -o ../bin/$@

aromevisibility.o: aromevisibility.c
	$(cc_comp) -c -I../gribw $<


arome_ff_and_ddd: arome_ff_and_ddd.o
	$(cc_comp) $< -L../gribw -lgribw -o ../bin/$@

arome_ff_and_ddd.o: arome_ff_and_ddd.c
	$(cc_comp) -c -I../gribw $<


aromeshowalter: aromeshowalter.o func_show.o
	$(f90_comp) -g -nofor-main func_show.o $< -L../gribw -lgribw -o ../bin/$@

aromeshowalter.o: aromeshowalter.c
	$(cc_comp) -g -c -I../gribw $<


func_show.o: func_show.f
	$(f90_comp) -g -c $<


arometrigger: arometrigger.o
	$(cc_comp) $< -L../gribw -lgribw -o ../bin/$@

arometrigger.o: arometrigger.c
	$(cc_comp) -c -I../gribw $<


aromesymb_ww: aromesymb_ww.o make_symbol_and_ww.o
	$(cc_comp) make_symbol_and_ww.o $< -L../gribw -lgribw -o ../bin/$@
aromesymb_ww.o: aromesymb_ww.c
	$(cc_comp) -c -I../gribw $<$
 
arome_symbol_ww: arome_symbol_ww.o make_symbol_and_ww.o
	$(cc_comp) make_symbol_and_ww.o $< -L../gribw -lgribw -o ../bin/$@
arome_symbol_ww.o: arome_symbol_ww.c 
	$(cc_comp) -c -I../gribw $<$


make_symbol_and_ww.o: make_symbol_and_ww.f90
	$(f90_comp) -nofor-main -c $<
	 
