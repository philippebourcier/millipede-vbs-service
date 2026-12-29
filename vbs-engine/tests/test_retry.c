/*
 * A base marked down must come back into use when it delivers again.
 *
 * vbsd marked a silent base down, closed its feed a minute after the last session left it, and
 * never opened it again: only a restart brought it back. The retry must also be gentle. A caster
 * that is away for a day must not be hammered, and a base that blinks must not cost a tile more
 * than its own losses.
 */
#include "helpers/vbsd_sim.c"

static struct vbs_tile T;		/* the tile of every test, its bases around its centre */
static int nopen, burst;		/* feeds opened since the last reset, and the most in one second */

static void network(void) {
	int i;

	vbs_tile_from_llh(45.5, 3.0, &T);
	for (i = 0; i < 6; i++)
		base(i, T.clat, T.clon, 25.0 + 8.0 * i, 60.0 * i);
}

/* seconds(), counting the feeds opened; returns the most open at once */
static int watch(int n) {
	int i, k, now, most = 0;

	for (; n > 0; n--) {
		seconds(1);
		for (i = k = now = 0; i < D.nfeeds; i++)
			if (D.feeds[i].feed != NULL) {
				k++;
				now += D.feeds[i].opened == clk;
			}
		nopen += now;
		if (now > burst)
			burst = now;
		if (k > most)
			most = k;
	}
	return most;
}

static int uses(const struct tilesess *ts, int idx) {
	int k;

	for (k = 0; k < ts->nsta; k++)
		if (ts->cache_idx[k] == idx)
			return 1;
	return 0;
}

int main(void) {
	struct client *c;
	int i, k, n, most;

	printf("=== one base silent for 150 s ===\n");
	network();
	server(6);
	c = rover(T.clat, T.clon);
	check(c != NULL && uses(c->sess, 0), "a tile is served, base B0 in it");
	seconds(60);
	silent[0] = 1;
	seconds(150);
	check(c != NULL && c->fd >= 0 && !uses(c->sess, 0), "B0 silent: the tile goes on without it");
	silent[0] = 0;
	seconds(300);
	check(D.bc.e[0].stream_ok > 0, "B0 is back in the live view within 5 minutes");
	check(c != NULL && c->fd >= 0 && c->sess->rebuilds == 1, "and the running tile was not disturbed");
	client_close(&D, c, "leaves");
	seconds(300);
	c = rover(T.clat, T.clon);
	check(c != NULL && uses(c->sess, 0), "the tile's next session uses B0 again");
	server_end();

	printf("=== the whole caster silent for 5 minutes ===\n");
	network();
	server(6);
	rover(T.clat, T.clon);
	seconds(60);
	for (i = 0; i < 6; i++)
		silent[i] = 1;
	seconds(300);
	check(rover(T.clat, T.clon) == NULL, "during the outage the position is refused");
	for (i = 0; i < 6; i++)
		silent[i] = 0;
	seconds(600);
	check(rover(T.clat, T.clon) != NULL, "10 minutes after the caster is back, it is served");
	server_end();

	printf("=== the whole caster silent for a day ===\n");
	network();
	server(6);
	rover(T.clat, T.clon);
	seconds(60);
	for (i = 0; i < 6; i++)
		silent[i] = 1;
	seconds(300);
	nopen = 0;
	watch(86400);
	printf("  %d feeds opened in a day for 6 bases\n", nopen);
	check(nopen > 0 && nopen <= 6 * 24 * 6, "each base is tried, at most every 10 minutes");
	for (i = 0; i < 6; i++)
		silent[i] = 0;
	seconds(700);
	check(rover(T.clat, T.clon) != NULL, "and the service still returns by itself");
	server_end();

	printf("=== down again after a real return ===\n");
	network();
	server(6);
	c = rover(T.clat, T.clon);
	seconds(60);
	silent[0] = 1;
	seconds(7200);
	silent[0] = 0;
	seconds(700);
	client_close(&D, c, "leaves");
	seconds(200);
	c = rover(T.clat, T.clon);
	seconds(60);
	check(c != NULL && uses(c->sess, 0), "after two hours away, B0 is back in the tile");
	silent[0] = 1;
	seconds(150);
	check(D.bc.e[0].stream_ok < 0, "it goes down a second time");
	silent[0] = 0;
	seconds(200);
	check(D.bc.e[0].stream_ok > 0, "and the delay starts from one minute again");
	server_end();

	printf("=== a base the cache no longer calls live ===\n");
	network();
	server(6);
	rover(T.clat, T.clon);
	seconds(60);
	silent[0] = 1;
	seconds(40);
	D.bc.e[0].live = 0;
	seconds(60);
	nopen = 0;
	watch(3600);
	check(D.bc.e[0].stream_ok < 0 && nopen == 0, "is not tried again");
	server_end();

	printf("=== many bases down at once ===\n");
	vbs_tile_from_llh(45.5, 3.0, &T);
	for (i = 0; i < MAXB; i++)
		base(i, T.clat, T.clon, 25.0 + i, 7.0 * i);
	server(MAXB);
	for (i = 0; i < MAXB; i += 4) {	/* every base tried and failing, its feed closed */
		silent[i] = silent[i + 1] = silent[i + 2] = silent[i + 3] = 1;
		for (k = 0; k < 4; k++)
			feed_put(feed_get(&D, i + k, clk), clk);
		seconds(90);
	}
	burst = 0;
	most = watch(3600);
	printf("  at most %d feeds open at once for %d bases down\n", most, MAXB);
	check(most <= 25, "the retries are spread out and leave the feed table free");
	check(burst == 1, "never more than one base opened in a second");
	for (i = 0; i < MAXB; i++)
		silent[i] = 0;
	seconds(1300);
	for (i = n = 0; i < MAXB; i++)
		n += D.bc.e[i].stream_ok > 0;
	printf("  %d of %d bases back\n", n, MAXB);
	check(n == MAXB, "every one of them comes back");
	server_end();

	for (k = 0; k < 2; k++) {
		int off = k ? 150 : 40, on = k ? 60 : 80;

		printf("=== a base that blinks: %d s silent, %d s delivering, for 2 hours ===\n", off, on);
		network();
		server(6);
		c = rover(T.clat, T.clon);
		seconds(60);
		nopen = 0;
		for (i = 0; i < 7200; i += off + on) {
			silent[0] = 1;
			watch(off);
			silent[0] = 0;
			watch(on);
		}
		check(c != NULL && c->fd >= 0, "the rover stays connected");
		printf("  tile re-formed %ld time(s), %d feeds opened\n",
		    c != NULL ? c->sess->rebuilds : -1, nopen);
		check(c != NULL && c->sess->rebuilds == 1, "the tile is re-formed once, not at every blink");
		check(nopen <= 7200 / 80 + 1, "and the caster sees no more than one retry a minute");
		server_end();
	}

	printf("%s: %d failure(s)\n", nfail ? "FAILED" : "PASSED", nfail);
	return nfail != 0;
}
