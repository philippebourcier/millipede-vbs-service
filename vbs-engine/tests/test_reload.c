/*
 * SIGHUP must take effect on what is already running (SPEC §4, §5.1).
 *
 * After a reload, a base gone from the files stayed in the running tiles and was even chosen
 * for new ones, because its stream was still healthy; a corrected coordinate reached new tiles
 * only. A reload that changes nothing must still change nothing: no rover dropped, no tile
 * re-formed.
 */
#include "vbs/vbs_session.h"

/* No satellite is simulated, so no session converges by itself: the test says when one has. */
static int synthesis;
#define vbs_session_converged(s)	(synthesis || vbs_session_converged(s))

#include "helpers/vbsd_sim.c"

static char cache[] = "/tmp/vbsd_reload_cache_XXXXXX", coords[] = "/tmp/vbsd_reload_coords_XXXXXX";
static struct vbs_tile T;

/*
 * Write both files from the first `n` entries and reload. Base `skip` (-1: none) is left out of
 * the coordinates, and of the cache too when `both`; base 1 is moved up by `up` metres.
 */
static void write_and_reload(int n, int skip, int both, double up) {
	FILE *fc = fopen(cache, "w"), *fd = fopen(coords, "w");
	const char *cs = "", *ds = "";
	int i;

	fprintf(fc, "{\"generated\": \"test\", \"bases\": [");
	fprintf(fd, "{\"sources\": {");
	for (i = 0; i < n; i++) {
		const struct vbs_basecache_entry *e = &entry[i];
		double k = i == 1 ? 1.0 + up / 6.37e6 : 1.0;

		if (i != skip || !both) {
			fprintf(fc, "%s\n{\"mp\":\"%s\",\"rec\":\"%s\",\"frame\":\"F1\",\"gps_bands\":\"125\","
			    "\"xyz\":[%.4f,%.4f,%.4f],\"live\":true}", cs, e->mp, e->rec,
			    e->xyz[0], e->xyz[1], e->xyz[2]);
			cs = ",";
		}
		if (i != skip) {
			fprintf(fd, "%s\n\"%s\":{\"x_m\":%.4f,\"y_m\":%.4f,\"z_m\":%.4f,\"reference_frame\":\"F1\","
			    "\"calculation_quality\":\"FINAL\"}", ds, e->mp, e->xyz[0] * k, e->xyz[1] * k,
			    e->xyz[2] * k);
			ds = ",";
		}
	}
	fprintf(fc, "\n]}\n");
	fprintf(fd, "\n}}\n");
	fclose(fc);
	fclose(fd);
	reload_cache(&D);
}

static int uses(const struct client *c, int idx) {
	int k;

	if (c == NULL || c->sess == NULL)
		return -1;
	for (k = 0; k < c->sess->nsta; k++)
		if (c->sess->cache_idx[k] == idx)
			return 1;
	return c->sess->pt != NULL && c->sess->pt->cache_idx == idx;
}

/* Every open feed gets a 1005, for the station messages a change of pass-through base sends. */
static void send_1005(void) {
	static rtcm_t r;
	struct dispatch dp = {&D, NULL, clk};
	struct vbs_feed_sink fs = {on_epoch, on_message, &dp};
	int i;

	init_rtcm(&r);
	memcpy(r.sta.pos, entry[0].xyz, sizeof r.sta.pos);
	gen_rtcm3(&r, 1005, 0, 0);
	for (i = 0; i < D.nfeeds; i++)
		if ((dp.fr = &D.feeds[i])->feed != NULL)
			vbs_feed_input(D.feeds[i].feed, r.buff, r.nbyte, clk, &fs);
	free_rtcm(&r);
}

static struct client *start(void) {
	struct client *c;

	server(6);
	D.cache_path = cache;
	D.coords_path = coords;
	write_and_reload(6, -1, 0, 0.0);
	c = rover(T.clat, T.clon);
	seconds(60);
	return c;
}

int main(void) {
	struct client *c;
	int i, k;

	close(mkstemp(cache));
	close(mkstemp(coords));
	vbs_tile_from_llh(45.5, 3.0, &T);
	for (i = 0; i < 6; i++)
		base(i, T.clat, T.clon, 25.0 + 8.0 * i, 60.0 * i);

	for (k = 0; k < 2; k++) {
		printf("=== the master removed from %s ===\n", k ? "the coordinates only" : "both files");
		c = start();
		check(c != NULL && c->sess->master == 0 && uses(c, 0) == 1, "B0 is the master of the running tile");
		write_and_reload(6, 0, !k, 0.0);
		seconds(1);
		check(c != NULL && c->fd >= 0, "the rover is not dropped");
		check(uses(c, 0) == 0, "the running tile no longer uses B0, nor relays it");
		client_close(&D, c, "leaves");
		seconds(125);
		c = rover(T.clat, T.clon);
		check(c != NULL && uses(c, 0) == 0, "a new session does not choose it either");
		write_and_reload(6, -1, 0, 0.0);
		client_close(&D, c, "leaves");
		seconds(125);
		c = rover(T.clat, T.clon);
		check(uses(c, 0) == 1, "back in the files: used again");
		server_end();
	}

	base(6, T.clat, T.clon, 24.0, 30.0);
	strcpy(entry[6].rec, "UBL-F9P");
	entry[6].family = VBS_FAM_F9P;
	for (k = 0; k < 2; k++) {
		char got[2048];
		int fd[2], n;

		printf("=== a base relayed but outside the cluster removed, %s ===\n",
		    k ? "during the synthesis" : "during the pass-through");
		c = start();
		write_and_reload(7, -1, 0, 0.0);
		client_close(&D, c, "leaves");
		seconds(200);
		c = rover(T.clat, T.clon);
		seconds(10);
		check(c != NULL && c->sess->pt->cache_idx == 6, "the nearest base, of another family, is relayed");
		send_1005();
		if (c == NULL || socketpair(AF_UNIX, SOCK_STREAM, 0, fd) < 0)
			return 1;
		close(c->fd);
		c->fd = fd[0];		/* a socket the test can read */
		synthesis = k;
		write_and_reload(7, 6, 1, 0.0);
		seconds(1);
		check(c->fd >= 0 && uses(c, 6) == 0, "once removed it is not relayed any more");
		check(c->fd >= 0 && c->sess->rebuilds == 0, "and the cluster, which never used it, is kept");
		n = (int)recv(fd[1], got, sizeof got, MSG_DONTWAIT);
		check(k ? n <= 0 : n > 0, k ? "no physical base's 1005 is mixed into the synthesis" :
		    "the rover gets the new base's 1005");
		synthesis = 0;
		server_end();
		close(fd[1]);
	}

	printf("=== a coordinate corrected ===\n");
	c = start();
	write_and_reload(6, -1, 0, 0.0);
	seconds(5);
	check(c != NULL && c->sess->rebuilds == 0, "nothing changed: the tile is kept");
	write_and_reload(6, -1, 0, 0.008);
	seconds(5);
	check(c != NULL && c->sess->rebuilds == 0, "8 mm: the tile is kept");
	write_and_reload(6, -1, 0, 0.050);
	seconds(60);
	check(c != NULL && c->fd >= 0 && c->sess->rebuilds == 1, "50 mm: re-formed once, rover still there");
	server_end();

	printf("=== an unreadable cache, then an emptied one ===\n");
	c = start();
	fclose(fopen(cache, "w"));
	reload_cache(&D);
	seconds(5);
	check(c != NULL && c->fd >= 0 && c->sess->rebuilds == 0, "unreadable: the current cache is kept");
	write_and_reload(0, -1, 0, 0.0);
	seconds(1);
	check(c != NULL && c->fd >= 0 && c->sess->rebuilds == 0, "no base in it: kept as well");
	server_end();

	unlink(cache);
	unlink(coords);
	printf("%s: %d failure(s)\n", nfail ? "FAILED" : "PASSED", nfail);
	return nfail != 0;
}
