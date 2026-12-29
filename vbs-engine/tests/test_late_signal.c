/*
 * The filter's common signal set must not be frozen by an incomplete first epoch.
 *
 * It was built from the first epoch only. When vbsd joins a base's stream in the middle of its
 * burst of MSM messages, that epoch lacks the constellations already sent, and the filter then
 * ignored them for as long as the session lived.
 *
 * Two stations 30 km apart observe an invented constellation without noise. The filter and the
 * ambiguity cascade are run on complete epochs, then on the same epochs with a hole in the
 * first ones, and the two runs must end up alike. A signal seen in one epoch only must not
 * disturb the others.
 */
#include <math.h>
#include <stdio.h>
#include <string.h>

#include "vbs/vbs_ambres.h"
#include "vbs/vbs_netekf.h"

#define NSAT	24			/* 12 GPS, 12 Galileo; 10 of each in view */
#define NEPOCH	200

static nav_t nav;			/* empty: no FDMA satellite here */
static eph_t eph[NSAT];
static double xyz[2][3];
static gtime_t t0;
static int nfail;

static void check(int ok, const char *what) {
	printf("  %-66s %s\n", what, ok ? "ok" : "FAIL");
	if (!ok)
		nfail++;
}

static void setup(void) {
	double pos[3] = {45.5 * D2R, 3.0 * D2R, 200.0};
	int i;

	t0 = gpst2time(2400, 100000.0);
	pos2ecef(pos, xyz[0]);
	pos[0] += 30.0 / 6371.0;
	pos2ecef(pos, xyz[1]);
	for (i = 0; i < NSAT; i++) {
		eph_t *e = &eph[i];
		int g = i < NSAT / 2, k = i % (NSAT / 2);

		e->sat = satno(g ? SYS_GPS : SYS_GAL, k + 1);
		e->week = 2400;
		e->toes = 100000.0;
		e->toe = e->toc = e->ttr = t0;
		e->A = g ? 26560e3 : 29600e3;
		e->i0 = 55.0 * D2R;
		/* spread over the sky above the stations */
		e->OMG0 = (g ? 10.0 : 25.0) * D2R + (k % 4) * 30.0 * D2R - 1.2;
		e->M0 = (k / 4) * 35.0 * D2R + (k % 4) * 11.0 * D2R + 0.3;
		e->OMGd = -8e-9;
	}
}

/* What one station observes at `t`: every satellite above 15 degrees, on three bands. */
static int observe(int sta, gtime_t t, obsd_t *obs, double *rs) {
	static const uint8_t code[2][3] = {{CODE_L1C, CODE_L2W, CODE_L5Q}, {CODE_L1C, CODE_L5Q, CODE_L7Q}};
	double pos[3], e[3], azel[2], sat[6], sat2[3], dts, var, r;
	int i, k, n = 0;

	ecef2pos(xyz[sta], pos);
	memset(rs, 0, sizeof *rs * MAXSAT * 6);
	for (i = 0; i < NSAT; i++) {
		int gal = i >= NSAT / 2;

		r = 2.3e7;
		for (k = 0; k < 4; k++) {
			eph2pos(timeadd(t, -r / CLIGHT), &eph[i], sat, &dts, &var);
			r = geodist(sat, xyz[sta], e);
		}
		eph2pos(timeadd(t, -r / CLIGHT + 1e-3), &eph[i], sat2, &dts, &var);
		for (k = 0; k < 3; k++)
			sat[3 + k] = (sat2[k] - sat[k]) / 1e-3;
		if (satazel(pos, e, azel) < 15.0 * D2R)
			continue;
		memcpy(rs + (eph[i].sat - 1) * 6, sat, sizeof sat);
		memset(&obs[n], 0, sizeof obs[n]);
		obs[n].time = t;
		obs[n].sat = eph[i].sat;
		r += tropmodel(t, pos, azel, 0.7);
		for (k = 0; k < 3; k++) {
			obs[n].code[k] = code[gal][k];
			obs[n].P[k] = r;
			obs[n].L[k] = r * vbs_signal_band_freq(gal ? SYS_GAL : SYS_GPS,
			    vbs_signal_band(code[gal][k])) / CLIGHT + 100.0 * i +
			    sta * (7.0 * i + 10.0 * k);
		}
		n++;
	}
	return n;
}

/* A hole: GPS (sys) or one band of it is missing from station `sta` before epoch `until`. */
struct hole {
	int sta, sys, band, until;
	int once;			/* the opposite: present in that single epoch */
};

struct result {
	int gps, gal;			/* bands in the common set */
	int ngps, ngal;			/* satellites corrected at the last epoch */
	double worst;			/* largest correction: the truth is zero */
	int shrank;			/* the set lost a signal at some epoch */
};

static void run(const struct hole *h, struct result *r) {
	static double rs[2][MAXSAT * 6];
	static long arc[MAXSAT];
	static obsd_t obs[2][MAXOBS];
	static struct vbs_ambres_stats ar;
	struct vbs_corr corr[MAXOBS];
	struct vbs_netekf *ekf = vbs_netekf_new(xyz[0], xyz[1], NULL);
	int ep, i, j, k, m, n[2], last = 0;

	memset(r, 0, sizeof *r);
	for (i = 0; i < MAXSAT; i++)
		arc[i] = 1;
	for (ep = 0; ep < NEPOCH; ep++) {
		for (i = 0; i < 2; i++) {
			n[i] = observe(i, timeadd(t0, ep), obs[i], rs[i]);
			if (h == NULL || h->sta != i || (h->once ? ep == h->until : ep >= h->until))
				continue;
			for (j = k = 0; j < n[i]; j++) {
				obsd_t o = obs[i][j];

				if (satsys(o.sat, NULL) == h->sys) {
					if (h->band == 0)
						continue;
					for (m = 0; m < 3; m++)
						if (vbs_signal_band(o.code[m]) == h->band)
							o.code[m] = CODE_NONE;
				}
				obs[i][k++] = o;
			}
			n[i] = k;
		}
		vbs_netekf_epoch(ekf, timeadd(t0, ep), obs[0], n[0], rs[0], NULL, obs[1], n[1], &nav, arc, arc);
		vbs_ambres_resolve(ekf, NULL, SYS_GPS | SYS_GAL, &ar, NULL, 0, NULL);
		if (vbs_netekf_sigset(ekf)->n < last)
			r->shrank = 1;
		last = vbs_netekf_sigset(ekf)->n;
	}
	r->gps = vbs_sigset_nbands(vbs_netekf_sigset(ekf), SYS_GPS);
	r->gal = vbs_sigset_nbands(vbs_netekf_sigset(ekf), SYS_GAL);
	k = vbs_netekf_corrections(ekf, corr, MAXOBS, 0.3);
	for (i = 0; i < k; i++) {
		if (!corr[i].valid)
			continue;
		if (satsys(corr[i].sat, NULL) == SYS_GPS)
			r->ngps++;
		else
			r->ngal++;
		r->worst = fmax(r->worst, fabs(corr[i].dI));
	}
	printf("  bands G%d E%d, satellites corrected G%d E%d, worst dI %.4f m\n", r->gps, r->gal,
	    r->ngps, r->ngal, r->worst);
	vbs_netekf_free(ekf);
}

int main(void) {
	static const struct hole first = {0, SYS_GPS, 0, 1, 0}, aux = {1, SYS_GPS, 0, 1, 0},
	    late = {0, SYS_GPS, 5, 100, 0}, once = {0, SYS_GPS, 5, 100, 1};
	struct result ref, r;

	setup();
	printf("=== complete epochs ===\n");
	run(NULL, &ref);
	check(ref.gps == 3 && ref.gal == 3 && ref.ngps >= 3 && ref.ngal >= 3,
	    "three bands and several satellites on both constellations");
	printf("=== GPS missing from the master's first epoch ===\n");
	run(&first, &r);
	check(r.gps == 3 && r.gal == 3, "GPS joins the common set at the next epoch");
	check(r.ngps == ref.ngps && r.ngal == ref.ngal, "and is corrected like on complete epochs");
	check(r.worst < ref.worst + 0.005, "just as accurately");
	printf("=== GPS missing from the auxiliary's first epoch ===\n");
	run(&aux, &r);
	check(r.gps == 3 && r.ngps == ref.ngps, "the same at the other end");
	printf("=== L5 of GPS starting after 100 epochs ===\n");
	run(&late, &r);
	check(r.gps == 3 && !r.shrank, "a band that appears later joins the set");
	check(r.ngps == ref.ngps && r.worst < ref.worst + 0.005, "without disturbing the corrections");
	printf("=== L5 of GPS in a single epoch ===\n");
	run(&once, &r);
	check(r.gps == 3 && !r.shrank, "a band seen once stays in the set, it does not come and go");
	check(r.ngps == ref.ngps && r.ngal == ref.ngal && r.worst < ref.worst + 0.005,
	    "and the satellites are corrected as before");

	printf("%s: %d failure(s)\n", nfail ? "FAILED" : "PASSED", nfail);
	return nfail != 0;
}
