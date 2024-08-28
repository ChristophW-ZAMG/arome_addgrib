routines are subset of former addgrib_tools (see repo addrgib-tools)
using gribw and few routines taken from lkanal
 
On CRAY load the following modules before compilation:
#- Set Intel env
module swap PrgEnv-cray PrgEnv-intel
module load cray-pals
module unload cray-libsci perftools-base
module load gcc-native/13.2
module swap craype-x86-rome craype-x86-genoa

my_LIBS_PATH=/lustre/home/cwittmann/packs/auxlibs
source /lustre/software/intel/2021.4/oneapi/setvars.sh --config=$my_LIBS_PATH/env_intel_2021.4.txt


to install just use "make all"
gribw library has to be compiled before (cd gribw, make -f gribwlib.make)

tested/setup for intel compiler on zaicefe

