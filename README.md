## Build with make

    cd src
    make                  # ATOS, Intel classic (icc/ifort), default
    make COMP=intelx      # Cray / Intel oneAPI (icx/ifx)
    make COMP=gnu         # gcc/gfortran
    make test             # self test of snowline.c
    make clean

Load the modules listed below first. The manual commands below do the same.

## Snowline variants (`linetype`)

`snowline.c` provides two entry points with the same arrays
(3-D index `k*nx*ny + i*ny + j`, levels from bottom to top; HGT in m, T in K, RH in %,
topo in m, `pniveau` = pressure of each level in hPa as int64):

    float *snowline   (HGT, T, RH, topo, pniveau, nx, ny, nlev, zsnow);            /* unchanged, = linetype 0 */
    float *snowline_lt(HGT, T, RH, topo, pniveau, nx, ny, nlev, zsnow, linetype);  /* NULL on error */

| linetype | variant | Tw / T threshold | |
|---|---|---|---|
| 0 | default, operational (Steinacker) | 1.5 / 3.0 C | identical to the old `snowline()`, bit for bit |
| 2 | v2: higher transition wins, no evaluation below ground | 1.3 / 2.5 C | 5x5 smoothing |
| 3 | v3: as v2 | 1.3 / 2.0 C | 5x5 smoothing |

Numbering as in the Modellarium; 1, 4, 5 are reserved.

C has no optional arguments, and with ctypes a missing argument is not detected (the
C function reads garbage). The optional argument therefore lives in the Python wrapper:

```python
import ctypes
import numpy as np

lib = ctypes.CDLL("addgrib.so")
f32 = np.ctypeslib.ndpointer(np.float32, flags="C_CONTIGUOUS")
i64 = np.ctypeslib.ndpointer(np.int64, flags="C_CONTIGUOUS")
lib.snowline_lt.argtypes = [f32, f32, f32, f32, i64,
                            ctypes.c_int, ctypes.c_int, ctypes.c_int, f32, ctypes.c_int]
lib.snowline_lt.restype = ctypes.c_void_p

def snowline(hgt, t, rh, topo, plev_hpa, linetype=0):
    """hgt, t, rh: (nlev, nx, ny) float32; topo: (nx, ny) float32; plev_hpa: (nlev,) int64"""
    nlev, nx, ny = t.shape
    zsnow = np.empty((nx, ny), np.float32)
    if lib.snowline_lt(hgt, t, rh, topo, plev_hpa, nx, ny, nlev, zsnow, linetype) is None:
        raise ValueError(f"snowline: unknown linetype {linetype}")
    return zsnow
```

Without `linetype` the default (0) is computed. Existing callers of `snowline()`
keep working unchanged.

## How to compile manually and build a shared object library on ATOS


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

## Compilation on CRAY with INTEL 2401
module swap PrgEnv-cray PrgEnv-intel/8.6.0  
module load intel-oneapi/2024.1  
module load tbb  
module load cray-pals  
module unload cray-libsci perftools-base  
export LD_LIBRARY_PATH=/lustre/home/test-user/benchmarks/LIBS/available/all/lib:$LD_LIBRARY_PATH  

icx -Wall -fPIC -c snowline.c  
icx -Wall -fPIC -c visibility.c  
icx -Wall -fPIC -c trigger.c  
icx -Wall -fPIC -Wno-error=implicit-function-declaration -c symbol_ww.c  
icx -Wall -fPIC -c temponheights.c  
ifx  -fPIC -c VertIntpolLinExtra.f90  
ifx  -fPIC -c func_show.f  
ifx  -fPIC -c make_symbol_and_ww.f90
icx -fPIC -Wno-error=implicit-function-declaration -c symbol_ww.c -o symbol_ww.o
icx -g -std=c89 -fPIC -c showalter.c -o showalter.o

ifx -shared -o addgrib.so snowline.o trigger.o visibility.o make_symbol_and_ww.o symbol_ww.o func_show.o showalter.o  VertIntpolLinExtra.o temponheights.o -Wl,--allow-multiple-definition


