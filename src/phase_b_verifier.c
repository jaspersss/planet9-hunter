#include "hunter.h"
#include <math.h>
#include <stdio.h>

#define GM_SUN (4.0 * M_PI * M_PI)
#define ARCSEC2RAD (M_PI / (180.0 * 3600.0))

void run_phase_b(const CubeHeader *hdr, const FrameMeta *meta,
                 Candidate *candidates, int n_candidates,
                 const double *gaia_ra, const double *gaia_dec, int n_gaia) {
    (void)hdr;
    (void)meta;
    printf("[Fase B] Start fysische & Gaia DR4 verificatie voor %d kandidaten...\n", n_candidates);

    for (int i = 0; i < n_candidates; i++) {
        Candidate *c = &candidates[i];
        double r = c->orbit.dist_au;

        double mu_tot_arcsec = hypot(c->orbit.vra_arcsec_yr, c->orbit.vdec_arcsec_yr);
        double v_tan_au_yr = r * (mu_tot_arcsec * ARCSEC2RAD);
        double v_esc_au_yr = sqrt(2.0 * GM_SUN / r);

        if (v_tan_au_yr < v_esc_au_yr) {
            c->bound_orbit = true;
            double energy = 0.5 * v_tan_au_yr * v_tan_au_yr - (GM_SUN / r);
            c->semi_major_axis_au = -GM_SUN / (2.0 * energy);
            c->eccentricity = fabs(1.0 - (r / c->semi_major_axis_au));
        } else {
            c->bound_orbit = false;
            c->semi_major_axis_au = -1.0;
            c->eccentricity = 99.0;
        }

        double min_dist_rad = 999.0;
        double cos_d = cos(c->orbit.dec0);
        for (int g = 0; g < n_gaia; g++) {
            double dra = (c->orbit.ra0 - gaia_ra[g]) * cos_d;
            double ddec = c->orbit.dec0 - gaia_dec[g];
            double d = hypot(dra, ddec);
            if (d < min_dist_rad) min_dist_rad = d;
        }
        c->min_gaia_dist_arcsec = (n_gaia > 0) ? (min_dist_rad / ARCSEC2RAD) : -1.0;
    }
}
