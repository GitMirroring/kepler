/*
 * kepler_test.c - Testbed for all the kepler routines
 * Copyright (C) 2010 Shiva Iyer <shiva.iyer AT g m a i l DOT c o m>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 */

#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <kepler.h>
#include <julian_date.h>
#include <sidereal_time.h>
#include <coordinates.h>
#include <vsop87.h>
#include <elp82b.h>
#include <pluto.h>
#include <iau2006_precession.h>
#include <iau2000a_nutation.h>
#include <orbital_elements.h>
#include <aberration.h>

void display_copyright()
{
	printf(PROG_VERSION_STRING);
	printf(PROG_COPYRIGHT);
}

void display_usage()
{
	printf("Usage: kepler_test [OPTION]\n");
	printf("Test all the functions in the kepler library\n\n");
	printf("  -h, --help    Display this help screen and exit\n");
	printf("  -v, --version Display version number and exit\n");
}

void parse_command_line(int argc, char *argv[])
{
	if (argc > 1) {
		if (!strcmp(argv[1], "-h") || !strcmp(argv[1], "--help")) {
			display_usage();
			exit(0);
		}

		if (!strcmp(argv[1], "-v") || !strcmp(argv[1], "--version")) {
			display_copyright();
			exit(0);
		}
	}
}

int main(int argc, char *argv[])
{
	int i,year,month,day,retval;
	struct julian_date jd;
	struct orbital_elements elt;
	struct ecliptic_coordinates ecl;
	struct equatorial_coordinates eq;
	struct rectangular_coordinates xyz[10],sun = {0, 0, 0};
	double radius,dist,df,epsilon,d_psi,d_eps,prec_matrix[3][3],
		nut_matrix[3][3],mst,ast,d_ra,d_dec;
	static char *planet_names[] = {"Mercury","Venus","Earth","Mars",
				       "Jupiter","Saturn","Uranus","Neptune",
				       "Pluto","Varuna"};

	parse_command_line(argc, argv);

	calendar_to_julian_date(2000, 1, 1, &jd);
	printf("\nJulian date for 2000-01-01 00:00:00 UT = %10.2f\n",
		jd.date1 + jd.date2);

	jd.date1 = J2000_EPOCH;
	jd.date2 = 0;
	julian_to_calendar_date(&jd, &year, &month, &day, &df);
	printf("\nGregorian date for Julian date %10.2f = %04d-%02d-%02d %10.8f\n",
		jd.date1 + jd.date2, year, month, day, df);

	epsilon = iau2000a_mean_obliquity(&jd);
	printf("\nMean obliquity of the ecliptic on 2000-01-01 12:00:00 TDB = %13.10f radians\n",
		epsilon);

	iau2000a_nutation(&jd, &d_psi, &d_eps);
	printf("\nNutation on 2000-01-01 12:00:00 TDB (in rad): longitude = %13.10f, obliquity = %13.10f\n",
		d_psi, d_eps);

	jd.date1 = 2455200.50; 
	jd.date2 = 0;
	printf("\nHeliocentric rectangular coordinates for 2010-01-04 00:00:00 TDB (in AU, AU, AU)\n\n");
	for (i = MERCURY; i <= NEPTUNE + 2; i++) {
		if (i == NEPTUNE + 1) {
			pluto_coordinates(&jd, &xyz[i]);
		} else if (i == NEPTUNE + 2) {
			/* Elements obtained from Minor Planet Center circular */
			elt.epoch.osculation.date1 = 2455200.50;
			elt.epoch.osculation.date2 = 0;
			elt.mean_anomaly = 102.26578 * DEG_TO_RAD;
			elt.daily_motion = 0.00351269 * DEG_TO_RAD;
			elt.length.semi_major_axis = 42.8591099;
			elt.eccentricity = 0.0560471;
			elt.arg_perihelion = 265.57217 * DEG_TO_RAD;
			elt.lon_asc_node = 97.31239 * DEG_TO_RAD;
			elt.inclination = 17.19696 * DEG_TO_RAD;

			retval = elements_to_ephemeris(&elt.epoch.osculation,
						&elt, &xyz[i]);
			if (retval == SUCCESS)
				rotate_ecliptic_to_equator(epsilon, &xyz[i]);
			else
				printf("\nelements_to_ephemeris() error : %d\n", retval);
		} else {
			vsop87_coordinates(i, &jd, &xyz[i]);
			vsop87_ecliptic_to_equator(&xyz[i]);
		}

		printf("%10s: x = %14.10f, y = %14.10f, z = %14.10f\n",
			planet_names[i], xyz[i].x, xyz[i].y, xyz[i].z);
	}

	elp82b_coordinates(&jd, &ecl, &radius);
	printf("\nGeocentric ecliptic coordinates for 2010-01-04 00:00:00 TDB (in rad, rad, KM)\n\n");
	printf("%10s: l = %13.10f, b = %13.10f, r = %13.10f\n","Moon",
		ecl.longitude, ecl.latitude, radius);

	printf("\nEquatorial coordinates for 2010-01-04 00:00:00 TDB (in hours, degrees, AU)\n\n");
	for (i = MERCURY; i <= NEPTUNE + 2; i++) {
		if (i == 2)
			continue;

		if (i == 0) {
			rectangular_to_spherical(&sun, &xyz[2],
						&eq.right_ascension,
						&eq.declination, &dist);
			printf("%10s: RA = %14.10f, Dec = %14.10f, Distance = %14.10f\n","Sun", 
				eq.right_ascension * RAD_TO_HRS,
				eq.declination * RAD_TO_DEG, dist);

			ecliptic_to_equatorial(&ecl, epsilon, &eq);
			printf("%10s: RA = %14.10f, Dec = %14.10f, Distance = %14.7f KM\n","Moon", 
				eq.right_ascension * RAD_TO_HRS,
				eq.declination * RAD_TO_DEG, radius);
		}

		rectangular_to_spherical(&xyz[i], &xyz[2], &eq.right_ascension,
					&eq.declination, &dist);
		printf("%10s: RA = %14.10f, Dec = %14.10f, Distance = %14.10f\n",
			planet_names[i], eq.right_ascension * RAD_TO_HRS,
			eq.declination * RAD_TO_DEG, dist);
	}

	jd.date1 = 2469807.50;
	jd.date2 = 0;
	iau2006_precession_matrix(&jd, 0, prec_matrix);
	printf("\nPrecession matrix for J2050 TDB\n\n");
	for (i = 0; i < 3; i++) {
		printf("\t%13.10f\t%13.10f\t%13.10f\n",
			prec_matrix[i][0], prec_matrix[i][1], prec_matrix[i][2]);
	}

	iau2000a_nutation_matrix(&jd, nut_matrix);
	printf("\nNutation matrix for J2050 TDB\n\n");
	for (i = 0; i < 3; i++) {
		printf("\t%13.10f\t%13.10f\t%13.10f\n",
			nut_matrix[i][0], nut_matrix[i][1], nut_matrix[i][2]);
	}

	eq.right_ascension = DEGREES(2, 31, 48.704) * HRS_TO_RAD;
	eq.declination     = DEGREES(89, 15, 50.72) * DEG_TO_RAD;
	printf("\nCoordinates of Polaris:      RA = %13.10f, Dec = %13.10f rad (epoch & equinox J2000)\n\n",
		eq.right_ascension, eq.declination);

	eq.right_ascension += (50.0 * DEGREES(0, 0, 0.19877) * HRS_TO_RAD);
	eq.declination     -= (50.0 * DEGREES(0, 0, 0.0152) * DEG_TO_RAD);
	printf("\tAfter proper motion: RA = %13.10f, Dec = %13.10f rad (epoch 2050 & equinox J2000)\n",
		eq.right_ascension, eq.declination);

	rotate_equatorial(prec_matrix, &eq);
	printf("\tAfter precession:    RA = %13.10f, Dec = %13.10f rad (epoch & equinox J2050)\n",
		eq.right_ascension, eq.declination);

	rotate_equatorial(nut_matrix, &eq);
	printf("\tAfter nutation:      RA = %13.10f, Dec = %13.10f rad (epoch & equinox J2050)\n",
		eq.right_ascension, eq.declination);

	jd.date1 = 2455246.0;
	jd.date2 = 0.34723;
	mst = mean_sidereal_time(&jd, &jd,
			-DEGREES(71, 3, 42) * DEG_TO_RAD) * RAD_TO_HRS;
	printf("\nMean sidereal time at Boston, MA on 02-18-2010 15:20:00 EST     = %13.10f hours\n", mst);

	ast = apparent_sidereal_time(&jd, &jd,
			-DEGREES(71, 3, 42) * DEG_TO_RAD) * RAD_TO_HRS;
	printf("\nApparent sidereal time at Boston, MA on 02-18-2010 15:20:00 EST = %13.10f hours\n", ast);

	eq.right_ascension = DEGREES(2, 44, 12.9747) * HRS_TO_RAD;
	eq.declination     = DEGREES(49, 13, 39.896) * DEG_TO_RAD;

	jd.date1 = 2462088.69;
	jd.date2 = 0;
	annual_aberration(&jd, &eq, &d_ra, &d_dec);
	printf("\nAnnual aberration for Theta-Persei on 2028-11-13.19 TDB: RA = %13.10f, Dec = %13.10f (rad)\n",
		d_ra, d_dec);

	return 0;
}
