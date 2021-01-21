
target = arome_decum_radiation  aromegeopotheight  aromesnowline  arometotalprec  aromevisibility     arome_ff_and_ddd aromehowalter  arometemponheights  arometrigger aromesymb_ww aromehowalter

all: $(target)

clean:
	rm -f *.o
	rm -f arome_decum_radiation  aromegeopotheight  aromesnowline  arometotalprec  aromevisibility         arome_ff_and_ddd aromehowalter  arometemponheights  arometrigger aromesymb_ww aromehowalter 

cc_comp = icc

f90_comp = ifort

arometotalprec: arometotalprec.o
	$(cc_comp) $< -L./gribw -lgribw -o $@

arometotalprec.o: arometotalprec.c
	$(cc_comp) -c -I./gribw $<


aromegeopotheight: aromegeopotheight.o
	 $(cc_comp) $< -L./gribw -lgribw -o $@

aromegeopotheight.o: aromegeopotheight.c
	 $(cc_comp) -c -I./gribw $<


arome_decum_radiation: arome_decum_radiation.o
	 $(cc_comp) $< -L./gribw -lgribw -o $@

arome_decum_radiation.o: arome_decum_radiation.c
	$(cc_comp) -c -I./gribw $<


arometemponheights: arometemponheights.o VertIntpolLinExtra.o
	$(f90_comp) -nofor-main VertIntpolLinExtra.o $< -L./gribw -lgribw -o $@

arometemponheights.o: arometemponheights.c
	$(cc_comp) -c -I./gribw $<

VertIntpolLinExtra.o: VertIntpolLinExtra.f90
	$(f90_comp) -c $<


aromesnowline: aromesnowline.o
	$(cc_comp) $< -L./gribw -lgribw -o $@

aromesnowline.o: aromesnowline.c
	$(cc_comp) -c -I./gribw $<


aromevisibility: aromevisibility.o
	$(cc_comp) $< -L./gribw -lgribw -o $@

aromevisibility.o: aromevisibility.c
	$(cc_comp) -c -I./gribw $<


arome_ff_and_ddd: arome_ff_and_ddd.o
	$(cc_comp) $< -L./gribw -lgribw -o $@

arome_ff_and_ddd.o: arome_ff_and_ddd.c
	$(cc_comp) -c -I./gribw $<


aromehowalter: aromehowalter.o func_show.o
	$(f90_comp) -nofor-main func_show.o $< -L./gribw -lgribw -o $@

aromehowalter.o: aromehowalter.c
	$(cc_comp) -c -I./gribw $<

func_show.o: func_show.f90
	$(f90_comp) -c $<


arometrigger: arometrigger.o
	$(cc_comp) $< -L./gribw -lgribw -o $@

arometrigger.o: arometrigger.c
	$(cc_comp) -c -I./gribw $<


aromesymb_ww: aromesymb_ww.o make_symbol_and_ww.o
	$(f90_comp)  -nofor-main make_symbol_and_ww.o $< -L./gribw -lgribw -o $@

aromesymb_ww.o: aromesymb_ww.c
	$(cc_comp) -c -I./gribw $<$

make_symbol_and_ww.o: make_symbol_and_ww.f90
	$(f90_comp) -c $<
	 
