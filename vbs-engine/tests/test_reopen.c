/*
 * A rover coming back to a tile that was closed must be served like the first time.
 *
 * A feed opened again was judged on the epochs of its previous opening: they were minutes old,
 * so the first housekeeping marked every base down, without the connect grace, and the rover
 * was closed within a second of its 200 OK. The grace must apply to every opening, and still
 * end: a base that is really gone is marked down as before.
 */
#include "helpers/vbsd_sim.c"

int main(void) {
	struct vbs_tile t;
	struct client *c;
	int i;

	vbs_tile_from_llh(45.5, 3.0, &t);
	for (i = 0; i < 5; i++) {
		base(i, t.clat, t.clon, 25.0 + 8.0 * i, 72.0 * i);
		first_s[i] = 4;		/* connecting and waiting for an epoch takes a moment */
	}

	printf("=== back after the tile and its feeds were closed ===\n");
	server(5);
	c = rover(t.clat, t.clon);
	check(c != NULL, "first visit: served");
	seconds(60);
	check(c != NULL && c->fd >= 0 && c->sess->nsta == 5, "with all five bases");
	client_close(&D, c, "leaves");
	seconds(400);
	for (i = 0; i < D.nfeeds && D.feeds[i].feed == NULL; i++)
		;
	check(i == D.nfeeds, "400 s later every feed is closed");
	c = rover(t.clat, t.clon);
	check(c != NULL, "second visit: served");
	seconds(3);
	check(c != NULL && c->fd >= 0, "still connected while the feeds are opening");
	seconds(60);
	check(c != NULL && c->fd >= 0 && c->sess->nsta == 5 && c->sess->rebuilds == 0,
	    "and a minute later, on the same five bases");

	printf("=== back while one base is gone ===\n");
	client_close(&D, c, "leaves");
	seconds(400);
	silent[0] = 1;
	c = rover(t.clat, t.clon);
	seconds(18);
	check(D.bc.e[0].stream_ok >= 0, "the silent base has its connect grace");
	seconds(6);
	check(D.bc.e[0].stream_ok < 0, "and is marked down when it ends");
	check(c != NULL && c->fd >= 0 && c->sess->nsta == 4, "the tile goes on with the other four");
	server_end();

	printf("=== a base that stops while in use ===\n");
	silent[0] = 0;
	server(5);
	c = rover(t.clat, t.clon);
	seconds(60);
	silent[0] = 1;
	seconds(29);
	check(D.bc.e[0].stream_ok > 0, "29 s of silence: kept");
	seconds(3);
	check(D.bc.e[0].stream_ok < 0, "past --stale-s: marked down at once, no second grace");
	server_end();

	printf("=== the clock set back by an hour while a base is in use ===\n");
	silent[0] = 0;
	server(5);
	c = rover(t.clat, t.clon);
	seconds(60);
	clk -= 3600.0;
	for (i = 0; i < 5; i++)
		first_s[i] = -3600;	/* these feeds are open already: they go on delivering */
	seconds(10);
	silent[0] = 1;
	seconds(32);
	check(D.bc.e[0].stream_ok < 0, "a base that stops afterwards is still marked down at --stale-s");
	server_end();

	printf("%s: %d failure(s)\n", nfail ? "FAILED" : "PASSED", nfail);
	return nfail != 0;
}
