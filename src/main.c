#include "hunter.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
#include <math.h>
#include <time.h>

static int cmp_candidates(const void *a, const void *b) {
    float sa = ((const Candidate *)a)->snr;
    float sb = ((const Candidate *)b)->snr;
    return (sb > sa) - (sb < sa);
}

static void inject_synthetic_planet(const CubeHeader *hdr, const FrameMeta *meta, float *cube) {
    double scale_rad = hdr->pixel_scale_arcsec * (M_PI / (180.0 * 3600.0));
    double ra_c = hdr->ra_center * (M_PI / 180.0);
    double dec_c = hdr->dec_center * (M_PI / 180.0);
    double r_au = 450.0;
    double vra = -1.2;
    double vdec = 0.4;
    double mjd0 = meta[0].mjd;
    size_t stride = (size_t)hdr->width * hdr->height;

    // Start op frame 0 op exact een grid-punt: pixel (256, 256)
    double start_px = 516.0;
    double start_py = 516.0;
    double ra_geo0 = ra_c - ((start_px - hdr->width * 0.5) * scale_rad) / cos(dec_c);
    double dec_geo0 = dec_c + ((start_py - hdr->height * 0.5) * scale_rad);

    // Zet om naar heliocentrische startpositie op t0
    double hx = r_au * cos(dec_geo0) * cos(ra_geo0) + meta[0].earth_pos[0];
    double hy = r_au * cos(dec_geo0) * sin(ra_geo0) + meta[0].earth_pos[1];
    double hz = r_au * sin(dec_geo0) + meta[0].earth_pos[2];
    double hdist = sqrt(hx*hx + hy*hy + hz*hz);

    double ra0 = atan2(hy, hx);
    double dec0 = asin(hz / hdist);

    int injected_frames = 0;
    for (uint32_t f = 0; f < hdr->n_frames; f++) {
        double dt = (meta[f].mjd - mjd0) / 365.25;
        double ra_h = ra0 + vra * dt * (M_PI / (180.0 * 3600.0));
        double dec_h = dec0 + vdec * dt * (M_PI / (180.0 * 3600.0));

        double dx = r_au * cos(dec_h) * cos(ra_h) - meta[f].earth_pos[0];
        double dy = r_au * cos(dec_h) * sin(ra_h) - meta[f].earth_pos[1];
        double dz = r_au * sin(dec_h) - meta[f].earth_pos[2];

        double dist = sqrt(dx*dx + dy*dy + dz*dz);
        double ra_g = atan2(dy, dx);
        double dec_g = asin(dz / dist);

        double fpx = (hdr->width * 0.5) - ((ra_g - ra_c) * cos(dec_c) / scale_rad);
        double fpy = (hdr->height * 0.5) + ((dec_g - dec_c) / scale_rad);

        int cx = (int)round(fpx);
        int cy = (int)round(fpy);
        float peak_flux = (float)(meta[f].sky_rms * 1.6);
        float *img = cube + f * stride;

        if (cx >= 2 && cx < (int)hdr->width - 2 && cy >= 2 && cy < (int)hdr->height - 2) {
            injected_frames++;
            for (int dy_px = -2; dy_px <= 2; dy_px++) {
                for (int dx_px = -2; dx_px <= 2; dx_px++) {
                    int px = cx + dx_px;
                    int py = cy + dy_px;
                    if (!isnan(img[py * hdr->width + px])) {
                        double r2 = (px - fpx)*(px - fpx) + (py - fpy)*(py - fpy);
                        img[py * hdr->width + px] += peak_flux * (float)exp(-r2 / (2.0 * 1.4 * 1.4));
                    }
                }
            }
        }
    }
    printf("[Calibratie] Synthetische planeet op frame-0 (256, 256), r=450 AE, vra=-1.2, vdec=+0.4 actief in %d/%u frames.\n",
           injected_frames, hdr->n_frames);
}

int main(int argc, char **argv) {
    if (argc < 2) {
        fprintf(stderr, "Gebruik: %s <tile.bin> [--no-inject] [gaia_stars.bin]\n", argv[0]);
        return 1;
    }

    bool do_inject = true;
    const char *gaia_path = "data/gaia_stars.bin";
    for (int i = 2; i < argc; i++) {
        if (strcmp(argv[i], "--no-inject") == 0) do_inject = false;
        else gaia_path = argv[i];
    }

    int fd = open(argv[1], O_RDWR);
    if (fd < 0) {
        perror("Kan kubusbestand niet openen");
        return 1;
    }

    struct stat st;
    fstat(fd, &st);
    void *mapped = mmap(NULL, st.st_size, PROT_READ | PROT_WRITE, MAP_PRIVATE, fd, 0);
    if (mapped == MAP_FAILED) {
        perror("mmap mislukt");
        close(fd);
        return 1;
    }

    CubeHeader *hdr = (CubeHeader *)mapped;
    if (hdr->magic != 0x50394854) {
        fprintf(stderr, "Ongeldige magic header in %s\n", argv[1]);
        munmap(mapped, st.st_size);
        close(fd);
        return 1;
    }

    FrameMeta *meta = (FrameMeta *)((uint8_t *)mapped + sizeof(CubeHeader));
    float *cube = (float *)((uint8_t *)meta + hdr->n_frames * sizeof(FrameMeta));

    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);

    printf("=== Planet Nine Hunter | %s | RA=%.4f Dec=%.4f | Frames=%u ===\n",
           argv[1], hdr->ra_center, hdr->dec_center, hdr->n_frames);

    if (do_inject) {
        inject_synthetic_planet(hdr, meta, cube);
    }

    Candidate *candidates = calloc(MAX_CANDIDATES, sizeof(Candidate));
    int n_found = run_phase_a(hdr, meta, cube, candidates, MAX_CANDIDATES, "data/checkpoint_phase_a.bin");

    double *gaia_ra = NULL, *gaia_dec = NULL;
    int n_gaia = 0;
    FILE *gf = fopen(gaia_path, "rb");
    if (gf) {
        if (fread(&n_gaia, sizeof(int), 1, gf) == 1 && n_gaia > 0) {
            gaia_ra = malloc((size_t)n_gaia * sizeof(double));
            gaia_dec = malloc((size_t)n_gaia * sizeof(double));
            fread(gaia_ra, sizeof(double), n_gaia, gf);
            fread(gaia_dec, sizeof(double), n_gaia, gf);
        }
        fclose(gf);
    }

    run_phase_b(hdr, meta, candidates, n_found, gaia_ra, gaia_dec, n_gaia);
    qsort(candidates, n_found, sizeof(Candidate), cmp_candidates);

    clock_gettime(CLOCK_MONOTONIC, &t1);
    double elapsed = (t1.tv_sec - t0.tv_sec) + (t1.tv_nsec - t0.tv_nsec) * 1e-9;

    bool write_header = (access("data/master_discoveries.csv", F_OK) != 0);
    FILE *csv = fopen("data/master_discoveries.csv", "a");
    if (csv) {
        if (write_header) {
            fprintf(csv, "tile_file,snr,bound_orbit,r_au,a_au,ecc,vra_arcsec_yr,vdec_arcsec_yr,ra_deg,dec_deg,valid_frames,min_gaia_arcsec\n");
        }
        for (int i = 0; i < n_found && i < 20; i++) {
            fprintf(csv, "%s,%.2f,%d,%.0f,%.1f,%.3f,%.2f,%.2f,%.5f,%.5f,%d,%.2f\n",
                    argv[1], candidates[i].snr, candidates[i].bound_orbit ? 1 : 0,
                    candidates[i].orbit.dist_au, candidates[i].semi_major_axis_au,
                    candidates[i].eccentricity, candidates[i].orbit.vra_arcsec_yr,
                    candidates[i].orbit.vdec_arcsec_yr,
                    candidates[i].orbit.ra0 * 180.0 / M_PI,
                    candidates[i].orbit.dec0 * 180.0 / M_PI,
                    candidates[i].valid_frames, candidates[i].min_gaia_dist_arcsec);
        }
        fclose(csv);
    }

    printf("Tegel klaar in %.1f sec | %d kandidaten gelogd in data/master_discoveries.csv\n", elapsed, n_found);

    free(gaia_ra);
    free(gaia_dec);
    free(candidates);
    munmap(mapped, st.st_size);
    close(fd);
    return 0;
}
