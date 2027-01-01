/* Double-precision check of k-means centroids. Reads the input (id, then 34 features per line; non-numeric tokens count as 0, like the application), reassigns every point to
   the nearest of each given centroid set, and recomputes the cluster means in double precision. A set passes when every coordinate of its centroids is within
   0.01 + 1e-5*|mean| of that mean (the printed centroids have two decimals).  usage: kmeans_ref input set0.txt [set1.txt ...]   (K lines of F numbers per set) */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define K 5
#define F 34
#define MAXS 8
static double C[MAXS][K][F], S[MAXS][K][F]; static long N[MAXS][K];
int main(int argc, char **argv) {
  int ns = argc - 2; if (ns < 1 || ns > MAXS) return 3;
  for (int s = 0; s < ns; s++) { FILE *f = fopen(argv[2 + s], "r"); if (!f) return 3; for (int k = 0; k < K; k++) for (int j = 0; j < F; j++) if (fscanf(f, "%lf", &C[s][k][j]) != 1) return 3; fclose(f); }
  FILE *in = fopen(argv[1], "r"); if (!in) return 3; char tok[256]; double x[F]; long n = 0;
  while (fscanf(in, "%255s", tok) == 1) { for (int j = 0; j < F; j++) { if (fscanf(in, "%255s", tok) != 1) return 2; x[j] = atof(tok); } n++;
    for (int s = 0; s < ns; s++) { int best = 0; double bd = 1e300; for (int k = 0; k < K; k++) { double d = 0; for (int j = 0; j < F; j++) { double t = x[j] - C[s][k][j]; d += t * t; } if (d < bd) { bd = d; best = k; } }
      N[s][best]++; for (int j = 0; j < F; j++) S[s][best][j] += x[j]; } }
  printf("points %ld\n", n);
  for (int s = 0; s < ns; s++) { double mx = 0, ex = -1e300;
    for (int k = 0; k < K; k++) for (int j = 0; j < F; j++) { double m = N[s][k] ? S[s][k][j] / N[s][k] : 0, d = fabs(m - C[s][k][j]); if (d > mx) mx = d; double e = d - (0.01 + 1e-5 * fabs(m)); if (e > ex) ex = e; }
    printf("set %d: max |mean - centroid| %.4f, max excess over tolerance %.4f -> %s\n", s, mx, ex, ex <= 0 ? "PASS" : "FAIL"); }
  return 0; }
