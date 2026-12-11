#ifndef HUNTER_H
#define HUNTER_H

#include <stdint.h>
#include <stdbool.h>

#define MAX_CANDIDATES 1000

typedef struct {
    uint32_t magic;          // 0x50394854 ("P9HT")
    uint32_t n_frames;
    uint32_t width;
    uint32_t height;
    double ra_center;        // graden
    double dec_center;       // graden
    double pixel_scale_arcsec;
} CubeHeader;

typedef struct {
    double mjd;              // Modified Julian Date
    double earth_pos[3];     // Heliocentrische positie aarde (AE)
    double zero_point;       // Fotometrische kalibratie
    double sky_rms;          // Achtergrondruis van deze opname
} FrameMeta;

typedef struct {
    double ra0;              // Startpositie RA (rad)
    double dec0;             // Startpositie Dec (rad)
    double dist_au;          // Afstand r (bijv. 350 - 650 AE)
    double vra_arcsec_yr;    // Eigenbeweging RA (boogsec/jaar)
    double vdec_arcsec_yr;   // Eigenbeweging Dec (boogsec/jaar)
    double ecc_factor;       // Versnellingsfactor voor excentrische banen
} OrbitHypothesis;

typedef struct {
    OrbitHypothesis orbit;
    float snr;
    float total_flux;
    int valid_frames;
    bool is_injected;
    int injected_id;
    // Fase B velden:
    bool bound_orbit;
    double semi_major_axis_au;
    double eccentricity;
    double inclination_deg;
    double min_gaia_dist_arcsec;
} Candidate;

int run_phase_a(const CubeHeader *hdr, const FrameMeta *meta, float *cube,
                Candidate *out_candidates, int max_out, const char *checkpoint_path);

void run_phase_b(const CubeHeader *hdr, const FrameMeta *meta,
                 Candidate *candidates, int n_candidates,
                 const double *gaia_ra, const double *gaia_dec, int n_gaia);

#endif
