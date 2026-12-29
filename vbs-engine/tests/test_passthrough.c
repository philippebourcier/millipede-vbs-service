/*
 * Until its tile converges, a rover must be relayed the nearest live base (SPEC §2.2).
 *
 * The choice preferred the nearest feed already open, at any distance, and kept it as long as
 * it delivered. With one tile served 400 km away, a rover on a new tile was relayed a base from
 * over there for the whole convergence, while the bases around it were delivering.
 */
#include "helpers/vbsd_sim.c"

static struct vbs_tile A, B;

/* Two groups of five bases; first_s: how long those of the second take to deliver. */
static void network(double lat_b, int delay_b) {
	int i;

	vbs_tile_from_llh(48.0, 2.0, &A);
	vbs_tile_from_llh(lat_b, 5.0, &B);
	for (i = 0; i < 5; i++) {
		base(i, A.clat, A.clon, 25.0 + 8.0 * i, 72.0 * i);
		base(5 + i, B.clat, B.clon, 25.0 + 8.0 * i, 72.0 * i);
		first_s[5 + i] = delay_b;
	}
}

static double pt_km(const struct client *c) {
	return c == NULL || c->sess == NULL || c->sess->pt == NULL ? -1.0 :
	    dist_m(c->sess->xyz, D.bc.e[c->sess->pt->cache_idx].xyz) / 1000.0;
}

int main(void) {
	struct client *a, *c;
	int i, changes = 0;
	struct feedref *last;

	printf("=== another tile already served, 400 km away ===\n");
	network(44.5, 6);
	server(10);
	a = rover(A.clat, A.clon);
	seconds(60);
	check(pt_km(a) < 26.0, "the first rover is relayed its nearest base");
	c = rover(B.clat, B.clon);
	printf("  second rover: relayed a base at %.0f km\n", pt_km(c));
	check(c != NULL && pt_km(c) < 120.0, "the second one is never relayed a base out of its reach");
	seconds(5);
	check(pt_km(c) < 120.0, "nor while its own bases are still opening");
	seconds(10);
	printf("  15 s later: %.0f km\n", pt_km(c));
	check(pt_km(c) < 26.0, "and is relayed its nearest base once that one delivers");
	server_end();

	printf("=== a neighbouring tile already served, its bases within reach ===\n");
	network(47.6, 6);
	for (i = 0; i < 5; i++)		/* close enough for one group to serve both tiles */
		base(i, B.clat, B.clon, 60.0 + 5.0 * i, 72.0 * i);
	server(10);
	for (i = 0; i < 5; i++)
		feed_get(&D, i, clk);		/* in use elsewhere */
	seconds(60);
	c = rover(B.clat, B.clon);
	printf("  at first: %.0f km\n", pt_km(c));
	check(pt_km(c) > 59.0 && pt_km(c) < 61.0, "a base already delivering within reach serves at once");
	seconds(10);
	printf("  10 s later: %.0f km\n", pt_km(c));
	check(pt_km(c) < 26.0, "then the nearest takes over");

	printf("=== the nearest base blinks: 40 s silent, 40 s delivering ===\n");
	seconds(20);
	last = c != NULL ? c->sess->pt : NULL;
	for (i = 0; i < 1200; i++) {
		silent[5] = i % 80 < 40;
		seconds(1);
		if (c != NULL && c->fd >= 0 && c->sess->pt != last) {
			last = c->sess->pt;
			changes++;
		}
	}
	printf("  relayed base changed %d time(s) in 20 minutes\n", changes);
	check(c != NULL && c->fd >= 0 && changes == 1, "the rover changes base once, not at every blink");
	server_end();

	printf("=== the nearest base never answers ===\n");
	network(44.5, 1);
	silent[5] = 1;
	server(10);
	rover(A.clat, A.clon);
	seconds(60);
	c = rover(B.clat, B.clon);
	seconds(10);
	printf("  relayed a base at %.0f km\n", pt_km(c));
	check(pt_km(c) > 32.0 && pt_km(c) < 34.0, "the next nearest is relayed instead");
	server_end();

	printf("%s: %d failure(s)\n", nfail ? "FAILED" : "PASSED", nfail);
	return nfail != 0;
}
