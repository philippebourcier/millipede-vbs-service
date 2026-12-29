/*
 * vbsd without a network, for the tests of its housekeeping: included by a test, not compiled
 * by itself.
 *
 * tools/vbsd.c is included whole, so a test calls the server's own functions. The clock is a
 * variable, so minutes of outage take no time and no result depends on the machine. No feed is
 * ever pumped, so nothing connects: the bases' epochs are handed to the feeds as RTCM bytes, on
 * the same path a socket would take. All positions and observations are invented.
 */
#include <stdio.h>
#include <sys/time.h>

static double clk = 1.8e9;		/* the simulated clock, Unix seconds */

static int sim_time(struct timeval *tv) {
	tv->tv_sec = (time_t)clk;
	tv->tv_usec = (suseconds_t)((clk - (double)tv->tv_sec) * 1e6);
	return 0;
}

#define gettimeofday(tv, tz)	sim_time(tv)
#define main			vbsd_main
#include "../../tools/vbsd.c"
#undef main
#undef gettimeofday

#define MAXB	300

static struct daemon D;
static struct vbs_basecache_entry entry[MAXB];	/* what server() starts from */
static int silent[MAXB];		/* the base sends nothing */
static int first_s[MAXB];		/* seconds from opening its feed to its first epoch */
static unsigned char frame[1200];	/* one epoch: one GPS satellite */
static int nframe, nfail;

static void check(int ok, const char *what) {
	printf("  %-66s %s\n", what, ok ? "ok" : "FAIL");
	if (!ok)
		nfail++;
}

/* Base `i`, a UM980 named B<i>, `km` from a point (degrees) on azimuth `az` (degrees). */
static void base(int i, double lat, double lon, double km, double az) {
	struct vbs_basecache_entry *e = &entry[i];
	double la = lat + km / 111.2 * cos(az * D2R);
	double pos[3] = {la * D2R, (lon + km / 111.2 / cos(la * D2R) * sin(az * D2R)) * D2R, 200.0};

	memset(e, 0, sizeof *e);
	snprintf(e->mp, sizeof e->mp, "B%d", i);
	snprintf(e->rec, sizeof e->rec, "UNICORE UM980");
	snprintf(e->frame, sizeof e->frame, "F1");
	pos2ecef(pos, e->xyz);
	ecef2pos(e->xyz, e->llh);
	e->gps_bands = 3;
	e->family = VBS_FAM_UM980;
	e->live = 1;
	silent[i] = 0;
	first_s[i] = 1;
}

/* Start the server on the first `n` bases, with vbsd's default timings. */
static void server(int n) {
	static rtcm_t r;
	int i;

	memset(&D, 0, sizeof D);
	D.caster_host = "127.0.0.1";
	D.caster_port = 1;
	D.coords_max_m = 5.0;
	D.hysteresis_m = 300.0;
	D.stale_s = 30.0;
	D.idle_s = 120.0;
	D.feed_idle_s = 60.0;
	D.connect_grace_s = 20.0;
	D.check_bands = 1;
	D.bc.n = n;
	D.bc.e = (struct vbs_basecache_entry *)malloc(n * sizeof *entry);
	memcpy(D.bc.e, entry, n * sizeof *entry);
	D.pb = (struct vbs_policy_base *)calloc(n, sizeof *D.pb);
	vbs_basecache_policy_view(&D.bc, 0, D.pb);
	vbs_feed_nav_init(&D.nav);
	for (i = 0; i < MAXCLIENTS; i++)
		D.cl[i].fd = -1;

	init_rtcm(&r);
	r.time = gpst2time(2400, 100000.0);
	r.obs.n = 1;
	r.obs.data[0].time = r.time;
	r.obs.data[0].sat = satno(SYS_GPS, 1);
	r.obs.data[0].code[0] = CODE_L1C;
	r.obs.data[0].P[0] = 2.2e7;
	r.obs.data[0].L[0] = 2.2e7 * FREQ1 / CLIGHT;
	if (gen_rtcm3(&r, 1077, 0, 0))
		memcpy(frame, r.buff, nframe = r.nbyte);
	free_rtcm(&r);
}

static void server_end(void) {
	int i;

	for (i = 0; i < MAXCLIENTS; i++)
		client_close(&D, &D.cl[i], "end of test");
	for (i = 0; i < MAXSESSIONS; i++)
		session_free(&D, &D.sess[i], clk);
	for (i = 0; i < D.nfeeds; i++)
		vbs_feed_close(D.feeds[i].feed);
	vbs_feed_nav_free(&D.nav);
	vbs_basecache_free(&D.bc);
	free(D.pb);
}

/* Let `n` seconds pass: the open feeds deliver, then the housekeeping of that second runs. */
static void seconds(int n) {
	int i;

	for (; n > 0; n--) {
		clk += 1.0;
		for (i = 0; i < D.nfeeds; i++) {
			struct feedref *f = &D.feeds[i];
			struct dispatch dp = {&D, f, clk};
			struct vbs_feed_sink fs = {on_epoch, on_message, &dp};

			if (f->feed != NULL && !silent[f->cache_idx] && clk - f->opened >= first_s[f->cache_idx])
				vbs_feed_input(f->feed, frame, nframe, clk, &fs);
		}
		housekeeping(&D, clk);
	}
}

/* A rover asks for a position: its client (fd < 0 once vbsd has closed it), or NULL for a 404. */
static struct client *rover(double lat, double lon) {
	struct client *c = D.cl;
	int fd[2];

	while (c->fd >= 0)
		c++;
	if (socketpair(AF_UNIX, SOCK_STREAM, 0, fd) < 0)
		return NULL;
	close(fd[1]);			/* what the server writes is not read here */
	memset(c, 0, sizeof *c);
	c->fd = fd[0];
	c->connected = clk;
	c->lat = lat;
	c->lon = lon;
	D.ncl = MAXCLIENTS;
	return client_place(&D, c, clk, 1) == 1 ? c : NULL;
}
