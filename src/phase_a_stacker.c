#include "hunter.h"
#include <dispatch/dispatch.h>
#include <arm_neon.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdatomic.h>

#define DEG2RAD (M_PI / 180.0)
#define ARCSEC2RAD (M_PI / (180.0 * 3600.0))

static inline float sample_bilinear(const float *img, int w, int h, float x, float y) {
    if (x < 1.0f || x >= (float)(w - 2) || y < 1.0f || y >= (float)(h - 2)) {
        return NAN;
    }
    int x0 = (int)x;
    int y0 = (int)y;
    float dx = x - (float)x0;
    float dy = y - (float)y0;

    const float *row0 = img + (size_t)y0 * w + x0;
    const float *row1 = row0 + w;

    float v00 = row0[0];
    float v10 = row0[1];
    float v01 = row1[0];
    float v11 = row1[1];

    if (isnan(v00) || isnan(v10) || isnan(v01) || isnan(v11)) {
        return NAN;
    }

    float w00 = (1.0f - dx) * (1.0f - dy);
    float w10 = dx * (1.0f - dy);
    float w01 = (1.0f - dx) * dy;
    float w11 = dx * dy;

    return v00 * w00 + v10 * w10 + v01 * w01 + v11 * w11;
}

static inline void project_orbit_to_pixel(
    const CubeHeader *hdr,
    const FrameMeta *fmeta,
    double mjd0,
    const OrbitHypothesis *orb,
    float *out_x,
    float *out_y
) {
    double dt_yr = (fmeta->mjd - mjd0) / 365.25;

    double ra_helio = orb->ra0 + (orb->vra_arcsec_yr * dt_yr + 0.5 * orb->ecc_factor * dt_yr * dt_yr) * ARCSEC2RAD;
    double dec_helio = orb->dec0 + (orb->vdec_arcsec_yr * dt_yr) * ARCSEC2RAD;

    double cos_dec = cos(dec_helio);
    double obj_x = orb->dist_au * cos_dec * cos(ra_helio);
    double obj_y = orb->dist_au * cos_dec * sin(ra_helio);
    double obj_z = orb->dist_au * sin(dec_helio);

    double dx = obj_x - fmeta->earth_pos[0];
    double dy = obj_y - fmeta->earth_pos[1];
    double dz = obj_z - fmeta->earth_pos[2];

    double dist_geo = sqrt(dx*dx + dy*dy + dz*dz);
    double ra_geo = atan2(dy, dx);
    double dec_geo = asin(dz / dist_geo);

    double scale_rad = hdr->pixel_scale_arcsec * ARCSEC2RAD;
    double dra = (ra_geo - hdr->ra_center * DEG2RAD) * cos(hdr->dec_center * DEG2RAD);
    double ddec = (dec_geo - hdr->dec_center * DEG2RAD);

    *out_x = (float)((hdr->width * 0.5) - (dra / scale_rad));
    *out_y = (float)((hdr->height * 0.5) + (ddec / scale_rad));
}

static Candidate evaluate_single_orbit(
    const CubeHeader *hdr,
    const FrameMeta *meta,
    const float *cube,
    const OrbitHypothesis *orb
) {
    Candidate cand = {0};
    cand.orbit = *orb;

    double weighted_sum = 0.0;
    double weight_sum = 0.0;
    int valid = 0;
    size_t frame_stride = (size_t)hdr->width * hdr->height;
    double mjd0 = meta[0].mjd;

    for (uint32_t f = 0; f < hdr->n_frames; f++) {
        float px, py;
        project_orbit_to_pixel(hdr, &meta[f], mjd0, orb, &px, &py);

        const float *img = cube + f * frame_stride;
        float val = sample_bilinear(img, hdr->width, hdr->height, px, py);

        if (!isnan(val)) {
            double sigma = meta[f].sky_rms;
            if (sigma > 1e-6 && fabs((double)val) <= 5.0 * sigma) {
                double inv_var = 1.0 / (sigma * sigma);
                weighted_sum += (double)val * inv_var;
                weight_sum += inv_var;
                valid++;
            }
        }
    }

    cand.valid_frames = valid;
    if (valid >= (int)(hdr->n_frames * 0.70) && weight_sum > 0.0) {
        cand.total_flux = (float)(weighted_sum / weight_sum);
        cand.snr = (float)(weighted_sum / sqrt(weight_sum));
    } else {
        cand.snr = -999.0f;
    }
    return cand;
}

int run_phase_a(const CubeHeader *hdr, const FrameMeta *meta, float *cube,
                Candidate *out_candidates, int max_out, const char *checkpoint_path) {
    const int n_dist = 11;      // 250, 300, 350, ..., 750 AE
    const int n_vra = 41;       // -2.5 tot +1.5 "/jaar
    const int n_vdec = 31;      // -1.5 tot +1.5 "/jaar
    const int step_px = 2;      // Fijn CCD-grid (elke 2 px, max 1.4 px vanaf PSF-centrum)

    int nx = hdr->width / step_px;
    int ny = hdr->height / step_px;
    size_t total_orbits = (size_t)nx * ny * n_dist * n_vra * n_vdec;

    printf("[Fase A] Start Shift-and-Stack op alle 10 cores: %zu hypothetische banen...\n", total_orbits);

    const size_t chunk_size = 4096;
    size_t n_chunks = (total_orbits + chunk_size - 1) / chunk_size;

    Candidate *chunk_best = calloc(n_chunks, sizeof(Candidate));
    for (size_t i = 0; i < n_chunks; i++) chunk_best[i].snr = -999.0f;

    double scale_rad = hdr->pixel_scale_arcsec * ARCSEC2RAD;
    double ra_c = hdr->ra_center * DEG2RAD;
    double dec_c = hdr->dec_center * DEG2RAD;
    double cos_dec_c = cos(dec_c);

    __block _Atomic size_t completed_chunks = 0;
    dispatch_queue_t queue = dispatch_get_global_queue(QOS_CLASS_USER_INITIATED, 0);

    dispatch_apply(n_chunks, queue, ^(size_t chunk_idx) {
        size_t start = chunk_idx * chunk_size;
        size_t end = start + chunk_size;
        if (end > total_orbits) end = total_orbits;

        Candidate local_best = {0};
        local_best.snr = -999.0f;

        for (size_t idx = start; idx < end; idx++) {
            size_t rem = idx;
            int ivdec = rem % n_vdec; rem /= n_vdec;
            int ivra  = rem % n_vra;  rem /= n_vra;
            int idist = rem % n_dist; rem /= n_dist;
            int ix    = rem % nx;     rem /= nx;
            int iy    = rem;

            OrbitHypothesis orb;
            double px0 = ix * step_px;
            double py0 = iy * step_px;
            double dist_au = 250.0 + idist * 50.0;

            // Stap 1: Geocentrische richting op frame 0
            double ra_geo0 = ra_c - ((px0 - hdr->width * 0.5) * scale_rad) / cos_dec_c;
            double dec_geo0 = dec_c + ((py0 - hdr->height * 0.5) * scale_rad);

            // Stap 2: Zet om naar heliocentrische startpositie (corrigeer voor positie aarde op t0)
            double hx = dist_au * cos(dec_geo0) * cos(ra_geo0) + meta[0].earth_pos[0];
            double hy = dist_au * cos(dec_geo0) * sin(ra_geo0) + meta[0].earth_pos[1];
            double hz = dist_au * sin(dec_geo0) + meta[0].earth_pos[2];
            double hdist = sqrt(hx*hx + hy*hy + hz*hz);

            orb.ra0 = atan2(hy, hx);
            orb.dec0 = asin(hz / hdist);
            orb.dist_au = dist_au;
            orb.vra_arcsec_yr = -2.5 + ivra * 0.1;
            orb.vdec_arcsec_yr = -1.5 + ivdec * 0.1;
            orb.ecc_factor = 0.0;

            Candidate c = evaluate_single_orbit(hdr, meta, cube, &orb);
            if (c.snr > local_best.snr) {
                local_best = c;
            }
        }
        chunk_best[chunk_idx] = local_best;

        size_t done = atomic_fetch_add(&completed_chunks, 1) + 1;
        if (done % 1000 == 0 || done == n_chunks) {
            printf("  -> Voortgang: %.1f%% (%zu / %zu chunks)\n",
                   100.0 * (double)done / (double)n_chunks, done, n_chunks);
            fflush(stdout);
        }
    });

    int count = 0;
    for (size_t i = 0; i < n_chunks && count < max_out; i++) {
        if (chunk_best[i].snr > 5.2f) {
            out_candidates[count++] = chunk_best[i];
        }
    }

    FILE *fp = fopen(checkpoint_path, "wb");
    if (fp) {
        fwrite(&count, sizeof(int), 1, fp);
        fwrite(out_candidates, sizeof(Candidate), count, fp);
        fclose(fp);
    }

    free(chunk_best);
    printf("[Fase A] Klaar. %d kandidaten boven SNR 5.2 gevonden.\n", count);
    return count;
}
