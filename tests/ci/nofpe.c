/*
 * CI helper, not part of the library.
 *
 * The XFOIL package in Debian/Ubuntu is built with gfortran floating point
 * exception trapping enabled, and aborts with SIGFPE during ordinary
 * analyses. Preloading this library (LD_PRELOAD) turns the trapping off,
 * so the integration tests can run against the packaged XFOIL.
 *
 * Build: gcc -shared -fPIC -o nofpe.so nofpe.c
 */
void _gfortran_set_fpe(int val) { (void)val; }
void _gfortran_set_options(int num, const int options[]) { (void)num; (void)options; }
