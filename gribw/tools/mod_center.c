#include <stdio.h>
#include "gribwlib.h"

/*
 * A simple program to change the center of a GRIB file.
 *
 * 2/98                             Wesley Ebisuzaki
 * 06-03-2006                       Alexander Kann
 */

void main(int argc, char **argv) {

    long int pos = 0;
    int len_grib, CENTER;
    unsigned char *pds, *gds, *bms, *bds;
    FILE *input, *output;

    /* preliminaries .. open up all files */

    if (argc != 4) {
	fprintf(stderr, "%s [in gribfile] [out gribfile] [#center]\n", argv[0]);
	fprintf(stderr, " modifies grib file by given originating center\n");
	exit(6);
    }
    if ((input = fopen(argv[1],"rb")) == NULL) {
        fprintf(stderr,"could not open file: %s\n", argv[1]);
        exit(7);
    }
    if ((output = fopen(argv[2],"wb")) == NULL) {
        fprintf(stderr,"could not open file: %s\n", argv[2]);
        exit(8);
    }
    CENTER = atoi(argv[3]);
    if (CENTER < 1 || CENTER > 255) {
	fprintf(stderr,"illegal center %d\n", argv[3]);
	exit(8);
    }

    /* main loop */

    while ((len_grib = rd_grib_msg(input, pos, &pds, &gds, &bms, &bds)) > 0) {
	pds[4] = CENTER;
	wrt_grib_msg(output, pds, gds, bms, bds);
	pos += len_grib;
    }
    exit(0);
}
