#ifndef SNOWLINE_H
#define SNOWLINE_H

#include <stdint.h>

/* Arrays: 3-D index k*nx*ny + i*ny + j (k = level, bottom to top),
   2-D index i*ny + j. HGT in m, T in K, RH in %, topo in m,
   pniveau = pressure of each level in hPa. Result in m. */

#define SNOWLINE_DEFAULT_LINETYPE 2

/* default snowline (v2), unchanged interface */
float *snowline(float *HGT_arr3d, float *T_arr3d, float *RH_arr3d, float *topo_arr2d,
                int64_t *pniveau, int nx, int ny, int nlev, float *zsnow_arr2d);

/* former operational snowline (v0, Steinacker), code unchanged */
float *snowline_v0(float *HGT_arr3d, float *T_arr3d, float *RH_arr3d, float *topo_arr2d,
                   int64_t *pniveau, int nx, int ny, int nlev, float *zsnow_arr2d);

/* snowline with variant: linetype 2 (v2, default), 0 (v0), 3 (v3); NULL on error */
float *snowline_lt(float *HGT_arr3d, float *T_arr3d, float *RH_arr3d, float *topo_arr2d,
                   int64_t *pniveau, int nx, int ny, int nlev, float *zsnow_arr2d, int linetype);

/* building blocks */
float Tw(float p, float T, float rh);
float sl_column(const float *H, const float *T, const float *TW, float Z, int nlev,
                float t_crit_c, float twb_crit_c,
                int stop_at_ground, int skip_underground, int pick_higher, int *flag);
void  sl_box_mean(const float *in, float *out, int nx, int ny, int di, int dj);

#endif
