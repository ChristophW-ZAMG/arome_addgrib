/*
 * Self test for snowline.c
 * Reference values: handover "Schneefallgrenze v1-v5", section 8.1
 * (single columns, no smoothing; on a 1x1 field the 5x5 mean is the identity).
 *
 *   make test            (from src/)
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#include "../snowline.h"

#define NLEV 13

static int64_t plev[NLEV] = {1000, 975, 950, 925, 900, 850, 800, 750, 700, 650, 600, 550, 500};
/* standard atmosphere heights, unrounded (the handover table shows them rounded to 1 m) */
static float   hlev[NLEV] = {110.88, 323.38, 540.33, 761.96, 988.49, 1457.29, 1948.97, 2466.2, 3012.15, 3590.65, 4206.38, 4865.17, 5574.38};

typedef struct {
   const char *name;
   float tc[NLEV];   /* deg C, 1000 -> 500 hPa */
   float rh;         /* % */
   float topo;
   float v0, v1, v2, v3;
   int flag_v2;
} Case;

static Case cases[] = {
 {"A feucht",       {8.0, 6.62, 5.21, 3.77, 2.3, -0.75, -3.95, -7.31, -10.86, -14.62, -18.62, -22.9, -27.51}, 95, 100, 1067, 1067, 1099, 1099, 0},
 {"B trocken",      {8.0, 6.62, 5.21, 3.77, 2.3, -0.75, -3.95, -7.31, -10.86, -14.62, -18.62, -22.9, -27.51}, 40, 100,  880,  880,  957, 1034, 0},
 {"C kalt",         {0.0, -1.38, -2.79, -4.23, -5.7, -8.75, -11.95, -15.31, -18.86, -22.62, -26.62, -30.9, -35.51}, 80, 100, 0, 0, 0, 0, 1},
 {"D Berg",         {10.0, 8.62, 7.21, 5.77, 4.3, 1.25, -1.95, -5.31, -8.86, -12.62, -16.62, -20.9, -25.51}, 85, 1500, 1165, 1274, 1208, 1291, 1},
 {"E Berg kalt",    {4.0, 2.62, 1.21, -0.23, -1.7, -4.75, -7.95, -11.31, -14.86, -18.62, -22.62, -26.9, -31.51}, 85, 1500, 165, 357, 208, 291, 1},
 {"F Inversion",    {-1.0, -2.38, -3.79, -5.23, 3.3, 0.25, -12.95, -16.31, -19.86, -23.62, -27.62, -31.9, -36.51}, 90, 100, 1034, 1172, 1203, 1203, 0},
 {"G maessig",      {6.0, 4.62, 3.21, 1.77, 0.3, -2.75, -5.95, -9.31, -12.86, -16.62, -20.62, -24.9, -29.51}, 65, 300, 572, 572, 649, 726, 0},
 {"H Berg knapp",   {9.0, 7.62, 6.21, 4.77, 3.3, 0.25, -2.95, -6.31, -9.86, -13.62, -17.62, -21.9, -26.51}, 85, 1500, 999, 1115, 1041, 1124, 1},
};

static int nfail = 0;

static void check(const char *what, const char *name, float got, float want, float tol)
{
   int ok = fabsf(got - want) <= tol;
   if (!ok) nfail++;
   printf("  %-4s %-14s got %7.1f  want %7.1f  %s\n", what, name, got, want, ok ? "ok" : "FAIL");
}

static void fill(const Case *c, float *H, float *T, float *RH, float *TW)
{
   int k;
   for (k = 0; k < NLEV; k++) {
      H[k]  = hlev[k];
      T[k]  = c->tc[k] + 273.15f;
      RH[k] = c->rh;
      TW[k] = Tw(1e2*plev[k], T[k], 0.01*RH[k]);
   }
}

/* random but plausible column: cold at the top, so that the operational
   routine stays inside the array */
static void random_column(float *H, float *T, float *RH, float *topo)
{
   int k;
   float t0 = -8.0 + 20.0 * rand() / RAND_MAX;
   float lapse = 0.004 + 0.004 * rand() / RAND_MAX;
   for (k = 0; k < NLEV; k++) {
      H[k]  = hlev[k];
      T[k]  = 273.15f + t0 - lapse * (hlev[k] - hlev[0]) + 3.0 * (rand() / (float) RAND_MAX - 0.5);
      RH[k] = 20.0 + 80.0 * rand() / RAND_MAX;
   }
   if (T[NLEV-1] > 250.) T[NLEV-1] = 250.;
   *topo = 2500.0 * pow(rand() / (double) RAND_MAX, 2);
}

int main(void)
{
   float H[NLEV], T[NLEV], RH[NLEV], TW[NLEV], z, zz;
   int ic, nc = sizeof(cases) / sizeof(cases[0]), flag, n, ndiff;

   printf("8.1 single columns\n");
   for (ic = 0; ic < nc; ic++) {
      Case *c = &cases[ic];
      fill(c, H, T, RH, TW);

      snowline_v0(H, T, RH, &c->topo, plev, 1, 1, NLEV, &z);
      check("v0", c->name, z, c->v0, 1.0);
      snowline_lt(H, T, RH, &c->topo, plev, 1, 1, NLEV, &z, 0);
      check("lt0", c->name, z, c->v0, 1.0);

      z = sl_column(H, T, TW, c->topo, NLEV, 3.0, 1.5, 0, 0, 1, NULL);
      check("v1", c->name, z, c->v1, 1.0);

      snowline_lt(H, T, RH, &c->topo, plev, 1, 1, NLEV, &z, 2);
      check("v2", c->name, z, c->v2, 1.0);
      snowline(H, T, RH, &c->topo, plev, 1, 1, NLEV, &z);
      check("dflt", c->name, z, c->v2, 1.0);
      sl_column(H, T, TW, c->topo, NLEV, 2.5, 1.3, 1, 1, 1, &flag);
      if (flag != c->flag_v2) { nfail++; printf("  flag %-14s got %d want %d FAIL\n", c->name, flag, c->flag_v2); }

      snowline_lt(H, T, RH, &c->topo, plev, 1, 1, NLEV, &z, 3);
      check("v3", c->name, z, c->v3, 1.0);
   }

   printf("sl_column with v0 switches == snowline_v0() (random columns)\n");
   srand(12345);
   ndiff = 0;
   for (n = 0; n < 20000; n++) {
      float topo;
      int k;
      random_column(H, T, RH, &topo);
      for (k = 0; k < NLEV; k++) TW[k] = Tw(1e2*plev[k], T[k], 0.01*RH[k]);
      snowline_v0(H, T, RH, &topo, plev, 1, 1, NLEV, &z);
      zz = sl_column(H, T, TW, topo, NLEV, 3.0, 1.5, 1, 0, 0, NULL);
      if (z != zz) ndiff++;
   }
   printf("  %d of 20000 differ  %s\n", ndiff, ndiff ? "FAIL" : "ok");
   if (ndiff) nfail++;

   printf("5x5 mean with missing values\n");
   {
      float in[3*4] = {1, 2, 3, 4,  5, NAN, 7, 8,  9, 10, 11, 12}, out[12];
      sl_box_mean(in, out, 3, 4, 2, 2);
      check("box", "corner (0,0)", out[0], (1+2+3+5+7+9+10+11)/8.0, 1e-4);
      check("box", "point (2,3)", out[11], (2+3+4+7+8+10+11+12)/8.0, 1e-4);
   }

   printf("unknown linetype\n");
   if (snowline_lt(H, T, RH, &cases[0].topo, plev, 1, 1, NLEV, &z, 7) != NULL) {
      nfail++; printf("  linetype 7 accepted  FAIL\n");
   } else printf("  linetype 7 rejected  ok\n");

   printf("\n%s (%d failures)\n", nfail ? "FAILED" : "ALL TESTS PASSED", nfail);
   return nfail ? 1 : 0;
}
