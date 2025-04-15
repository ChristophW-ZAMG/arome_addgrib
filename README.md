## How to compile and build a shared object library on ATOS
## Should be done in a makefile, though....  


module load prgenv/intel  
module load intel/2021.4.0  



icc -Wall -fPIC -c snowline.c  
icc -Wall -fPIC -c visibility.c  
icc -Wall -fPIC -c trigger.c  
icc -Wall -fPIC -c symbol_ww.c  
icc -Wall -fPIC -c temponheights.c  
ifort -fPIC -c VertIntpolLinExtra.f90  
ifort -fPIC -c func_show.f  
ifort -fPIC -c make_symbol_and_ww.f90  
icc -fPIC -c symbol_ww.c -o symbol_ww.o  
icc -g -std=c89 -fPIC -c showalter.c -o showalter.o  

ifort -shared -o addgrib.so snowline.o trigger.o visibility.o make_symbol_and_ww.o symbol_ww.o func_show.o showalter.o  VertIntpolLinExtra.o temponheights.o -Wl,--allow-multiple-definition

