#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stddef.h>
#include <math.h>
#include <float.h>
#include <stdint.h>
#include "snowline.h"

/*
 * This prog reads T, RH, PHI, topo from GRIB and creates a new GRIB record 
 * with snowline
 *
 * shamelessly stolen from Wesley Ebisuzaki
 * adapted by A.Kann for snowline calculation
 * adapted by F.Weidle to get rid of gribex
 */

#define cT 273.15

float L=2.5e6;
float cp=1005.;
float eps=0.622;
float a=17.27;		
float b=35.86;		
float e0=610.8; 
float Twb_crit=1.5+cT; /* Kelvin */
float T_crit=3.+cT;   /* Kelvin */

float es (float T)      /* T in K; es in Pa */
{
	return e0*exp(a*(T-cT)/(T-b));
}

float Tw (float p, float T, float rh)
{
  float r,rs,twet,dtwet=0.1,err;  

  r=rh*eps*es(T)/p;
  twet=T;
  rs=eps*es(T)/p;
  err=(L/cp)*(rs-r)-(T-twet);
  while (err>0.2) {
  twet=twet-dtwet;
  rs=eps*es(twet)/p;
  err=(L/cp)*(rs-r)-(T-twet);
  }
  return twet;
}

/* ======================================================================
 * Entry points (prototypes in snowline.h)
 *
 *   snowline(...)              default, called by the Python wrapper:
 *                              -> snowline_lt(..., SNOWLINE_DEFAULT_LINETYPE)
 *                              SNOWLINE_DEFAULT_LINETYPE = 2 (v2), see snowline.h
 *   snowline_lt(..., linetype) chooses the variant:
 *                              2 (v2), 3 (v3) -> sl_column() per point, sl_box_mean()
 *                              0 (v0)         -> snowline_v0()
 *   snowline_v0(...)           former operational snowline(), code unchanged
 * ====================================================================== */

/*
 * Default snowline: v2 (linetype 2). Same interface as before.
 * For v0 or v3 use snowline_lt().
 */
float *snowline(float *HGT_arr3d, float *T_arr3d, float *RH_arr3d, float *topo_arr2d,
                int64_t *pniveau, int nx, int ny, int nlev, float *zsnow_arr2d)
{
   return snowline_lt(HGT_arr3d, T_arr3d, RH_arr3d, topo_arr2d, pniveau, nx, ny, nlev,
                      zsnow_arr2d, SNOWLINE_DEFAULT_LINETYPE);
}

/*
 * v0: operational routine (Steinacker), unchanged code of the former
 * snowline(). Called with linetype 0.
 */
float *snowline_v0(float *HGT_arr3d, float *T_arr3d, float *RH_arr3d, float *topo_arr2d, int64_t *pniveau, int nx, int ny, int nlev, float *zsnow_arr2d) {

   int i, j, ilev;

/* These are definitions for find_snow */
   int ittt,itwb,ilev0;
   float t1,t2,twb1,twb2,t_test,twb_test,zsnowt,zsnowtwb,zsnow_;
   float gam=0.006; 
  
/* These are definitions for smooth_snow */
   int i1,i2,j1,j2,ii,jj,di=2,dj=2;
   float sum,wsum,wgt,*zsnowm;
/********************************************/
      
 /* Now start the calculation of snowline according to Steinacker (Tw=1C, T=3C) */
   zsnowm = (float *) malloc(nx*ny * sizeof(float));

   /* This is the original find_snow subroutine:*/
   for (i=0; i<nx; i++) {
     for (j=0; j<ny; j++) {
       ittt=0;
       itwb=0;
       ilev=nlev-1;

       while (T_arr3d[ilev*nx*ny+i*ny+j]<Twb_crit&&ilev>0&&HGT_arr3d[ilev*nx*ny+i*ny+j]>topo_arr2d[i*ny+j]) 
         {ilev--;

         }  
         ilev++;
       do {
         ilev--;
         t_test=T_arr3d[ilev*nx*ny+i*ny+j];
         twb_test=Tw(1e2*pniveau[ilev],T_arr3d[ilev*nx*ny+i*ny+j],0.01*RH_arr3d[ilev*nx*ny+i*ny+j]);
       } while (t_test<T_crit&&twb_test<Twb_crit&&ilev>0&&HGT_arr3d[ilev*nx*ny+i*ny+j]>topo_arr2d[i*ny+j]);  
       ilev0=ilev;
       if (t_test>=T_crit) {
         t1=T_arr3d[ilev*nx*ny+i*ny+j];
         t2=T_arr3d[(ilev+1)*nx*ny+i*ny+j];
         if (t1!=t2) zsnowt=HGT_arr3d[ilev*nx*ny+i*ny+j]+(HGT_arr3d[(ilev+1)*nx*ny+i*ny+j]-HGT_arr3d[ilev*nx*ny+i*ny+j])*(T_crit-t1)/(t2-t1);
         else zsnowt=HGT_arr3d[ilev*nx*ny+i*ny+j];
         ittt=1;
       } else {
         if (twb_test>=Twb_crit) {
           twb1=Tw(1e2*pniveau[ilev],T_arr3d[ilev*nx*ny+i*ny+j],0.01*RH_arr3d[ilev*nx*ny+i*ny+j]);
           twb2=Tw(1e2*pniveau[ilev+1],T_arr3d[(ilev+1)*nx*ny+i*ny+j],0.01*RH_arr3d[(ilev+1)*nx*ny+i*ny+j]);
           if (twb1!=twb2) zsnowtwb=HGT_arr3d[ilev*nx*ny+i*ny+j]+(HGT_arr3d[(ilev+1)*nx*ny+i*ny+j]-HGT_arr3d[ilev*nx*ny+i*ny+j])*(Twb_crit-twb1)/(twb2-twb1);
           else zsnowtwb=HGT_arr3d[ilev*nx*ny+i*ny+j];
           itwb=1;
         } else {
           zsnow_=HGT_arr3d[ilev0*nx*ny+i*ny+j]+(T_arr3d[ilev0*nx*ny+i*ny+j]-T_crit)/gam;
         }
       }
       if (ittt==1) {
         if (itwb==1) zsnow_arr2d[i*ny+j]=(zsnowt+zsnowtwb)/2.;
         else zsnow_arr2d[i*ny+j]=zsnowt;
       } else {
         if (itwb==1) zsnow_arr2d[i*ny+j]=zsnowtwb;
         else zsnow_arr2d[i*ny+j]=zsnow_;
       }
       if (zsnow_arr2d[i*ny+j]<1.) zsnow_arr2d[i*ny+j]=0.;
     }
   }

    /* This is the original smooth_snow subroutine:*/
    
    for (j=0; j<ny; j++) {
      j1=j-dj;
      if (j1<0) j1=0;
        j2=j+dj;
      if (j2>=ny) j2=ny-1;
      for (i=0; i<nx; i++) {
        i1=i-di;
        if (i1<0) i1=0;
        i2=i+di;
        if (i2>=nx) i2=nx-1;
        sum=0.;
        wsum=0.;
        for (ii=i1; ii<=i2; ii++) {
          for (jj=j1; jj<=j2; jj++) {
            wgt=1.;
            sum=sum+wgt*zsnow_arr2d[ii*ny+jj];
            wsum=wsum+wgt;
          }
        }
        zsnowm[i*ny+j]=sum/wsum;
      }
    }

    for (j=0; j<ny; j++) {
      for (i=0; i<nx; i++) {
        zsnow_arr2d[i*ny+j]=zsnowm[i*ny+j];
      }
    }
  return zsnow_arr2d;
}


/* ======================================================================
 * Variants of the snowline (linetype), see README.md
 *
 *   linetype 2 : v2, DEFAULT: corrected search (pick_higher,
 *                skip_underground), Tw 1.3 C / T 2.5 C (as in ICON/COSMO)
 *   linetype 0 : v0, former operational routine snowline_v0() above
 *                (Steinacker, Tw 1.5 C / T 3.0 C), unchanged
 *   linetype 3 : v3, as v2 with T 2.0 C
 *
 * Numbering follows the Modellarium (snowline_v1 ... snowline_v5);
 * 1, 4 and 5 are reserved for the remaining variants.
 * ====================================================================== */

/*
 * One column. Levels from bottom to top (index 0 = highest pressure).
 * H: height of the levels in m, T: temperature in K, TW: wet-bulb
 * temperature in K, Z: model orography in m.
 * Thresholds in deg C. The three switches select the variant:
 *
 *                     v0  v1  v2..v5
 *   stop_at_ground     1   0   1
 *   skip_underground   0   0   1
 *   pick_higher        0   1   1
 *
 * *flag (optional) is set to 1 if no transition was found in the profile
 * and the value comes from the extrapolation with gam = 6 K/km.
 * Values below 1 m are set to 0. No smoothing.
 */
float sl_column(const float *H, const float *T, const float *TW, float Z, int nlev,
                float t_crit_c, float twb_crit_c,
                int stop_at_ground, int skip_underground, int pick_higher, int *flag)
{
   const float gam = 0.006;
   float tc  = t_crit_c   + cT;
   float twc = twb_crit_c + cT;
   float t, w, z, z_t, z_w, z_x, zt, zw;
   int il, up, fl;

#define SL_ABOVE(k) (stop_at_ground ? (H[k] > Z) : 1)

   /* 1. from the top downwards as long as T < twc (sic, as in the original) */
   il = nlev - 1;
   while (T[il] < twc && il > 0 && SL_ABOVE(il)) il--;
   il++;

   /* 2. further down to the first hit, the lowest level or (stop_at_ground)
         the first level below ground */
   do {
      il--;
      t = T[il];
      w = TW[il];
   } while (t < tc && w < twc && il > 0 && SL_ABOVE(il));

#undef SL_ABOVE

   /* 3. transitions between the stop level il and the level above */
   up  = (il + 1 < nlev) ? il + 1 : nlev - 1;
   z_t = (T[il]  != T[up])  ? H[il] + (H[up] - H[il]) * (tc  - T[il])  / (T[up]  - T[il])  : H[il];
   z_w = (TW[il] != TW[up]) ? H[il] + (H[up] - H[il]) * (twc - TW[il]) / (TW[up] - TW[il]) : H[il];
   z_x = H[il] + (T[il] - tc) / gam;

   if (skip_underground && stop_at_ground &&
       (!(H[il] > Z) || !isfinite(T[il]) || !isfinite(TW[il]))) {
      /* stop level below ground (or missing): use the lowest level above
         ground, the criteria are not met there */
      il = up;
      z  = H[il] + (T[il] - tc) / gam;
      fl = 1;
   } else if (pick_higher) {
      zt = (t >= tc)  ? z_t : -INFINITY;
      zw = (w >= twc) ? z_w : -INFINITY;
      z  = (zt > zw) ? zt : zw;
      fl = (z == -INFINITY);
      if (fl) z = z_x;
   } else {
      /* v0: the T transition always wins */
      if      (t >= tc)  { z = z_t; fl = 0; }
      else if (w >= twc) { z = z_w; fl = 0; }
      else               { z = z_x; fl = 1; }
   }
   if (z < 1.0) z = 0.0;
   if (flag) *flag = fl;
   return z;
}

/*
 * Box mean over (2*di+1) x (2*dj+1) points, index i*ny+j.
 * At the border only the available points are averaged,
 * missing values (NaN) are not counted.
 */
void sl_box_mean(const float *in, float *out, int nx, int ny, int di, int dj)
{
   int i, j, ii, jj, i1, i2, j1, j2, n;
   float sum, v;

   for (i = 0; i < nx; i++) {
      i1 = (i - di < 0) ? 0 : i - di;
      i2 = (i + di >= nx) ? nx - 1 : i + di;
      for (j = 0; j < ny; j++) {
         j1 = (j - dj < 0) ? 0 : j - dj;
         j2 = (j + dj >= ny) ? ny - 1 : j + dj;
         sum = 0.;
         n = 0;
         for (ii = i1; ii <= i2; ii++) {
            for (jj = j1; jj <= j2; jj++) {
               v = in[ii*ny+jj];
               if (!isnan(v)) { sum += v; n++; }
            }
         }
         out[i*ny+j] = (n > 0) ? sum / n : NAN;
      }
   }
}

/*
 * Snowline field with selectable variant (linetype 0, 2, 3).
 * Same arguments and array layout as snowline(), plus linetype.
 * linetype 0 calls snowline_v0() (former operational code, unchanged).
 * Returns zsnow_arr2d, or NULL for an unknown linetype or out of memory.
 */
float *snowline_lt(float *HGT_arr3d, float *T_arr3d, float *RH_arr3d, float *topo_arr2d,
                   int64_t *pniveau, int nx, int ny, int nlev, float *zsnow_arr2d, int linetype)
{
   float t_crit_c, twb_crit_c;
   float *col, *raw;
   int i, j, k, n = nx * ny;

   switch (linetype) {
      case 0:
         return snowline_v0(HGT_arr3d, T_arr3d, RH_arr3d, topo_arr2d, pniveau, nx, ny, nlev, zsnow_arr2d);
      case 2: t_crit_c = 2.5; twb_crit_c = 1.3; break;
      case 3: t_crit_c = 2.0; twb_crit_c = 1.3; break;
      default:
         fprintf(stderr, "snowline_lt: unknown linetype %d (allowed: 0, 2, 3)\n", linetype);
         return NULL;
   }

   col = (float *) malloc(3 * nlev * sizeof(float));   /* H, T, Tw of one column */
   raw = (float *) malloc(n * sizeof(float));
   if (col == NULL || raw == NULL) {
      free(col); free(raw);
      fprintf(stderr, "snowline_lt: out of memory\n");
      return NULL;
   }

   for (i = 0; i < nx; i++) {
      for (j = 0; j < ny; j++) {
         for (k = 0; k < nlev; k++) {
            col[k]          = HGT_arr3d[k*n+i*ny+j];
            col[nlev+k]     = T_arr3d[k*n+i*ny+j];
            col[2*nlev+k]   = Tw(1e2*pniveau[k], T_arr3d[k*n+i*ny+j], 0.01*RH_arr3d[k*n+i*ny+j]);
         }
         raw[i*ny+j] = sl_column(col, col+nlev, col+2*nlev, topo_arr2d[i*ny+j], nlev,
                                 t_crit_c, twb_crit_c, 1, 1, 1, NULL);
      }
   }

   sl_box_mean(raw, zsnow_arr2d, nx, ny, 2, 2);

   free(col);
   free(raw);
   return zsnow_arr2d;
}
