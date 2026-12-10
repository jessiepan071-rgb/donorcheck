/* fqsample: random spot sample from a streamed FASTQ (sorted uploads; plan notes/donoraudit_2026-11-04.md, 'Sorted-upload pass').
   Usage: fastq-dump --stdout --split-spot --defline-seq '@$si.$ri' --defline-qual '+' [-N a -X b] RUN | fqsample K SEED F1 F2 A.fq B.fq
   Keeps read K of each spot (deflines '@spot.read'). Each spot's uniform number is the splitmix64 hash of SEED and the spot number,
   so the selection does not depend on how the run is split into parallel ranges:
   u < F1 -> A (first-pass equivalent), F1 <= u < F1+F2 -> B (disjoint confirmation set), else dropped. Prints spots seen/kept. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
static uint64_t s;
static double u01(uint64_t spot) { uint64_t z = s ^ (spot * 0x9E3779B97F4A7C15ULL); z += 0x9E3779B97F4A7C15ULL; z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; z ^= z >> 31; return (z >> 11) * (1.0 / 9007199254740992.0); }
int main(int c, char **v) {
  if (c != 7) { fprintf(stderr, "usage: fqsample K SEED F1 F2 A.fq B.fq\n"); return 2; }
  long k = atol(v[1]); s = strtoull(v[2], 0, 10); double f1 = atof(v[3]), f2 = atof(v[4]);
  FILE *a = fopen(v[5], "w"), *b = fopen(v[6], "w"); if (!a || !b) return 3;
  static char h[1 << 16], q[1 << 20], p[1 << 16], r[1 << 20]; long seen = 0, na = 0, nb = 0;
  setvbuf(stdin, 0, _IOFBF, 1 << 24);
  while (fgets(h, sizeof h, stdin) && fgets(q, sizeof q, stdin) && fgets(p, sizeof p, stdin) && fgets(r, sizeof r, stdin)) {
    char *d = strrchr(h, '.'); if (!d || atol(d + 1) != k) continue;
    seen++; double x = u01(strtoull(h + 1, 0, 10)); FILE *o = x < f1 ? a : (x < f1 + f2 ? b : 0);
    if (!o) continue; if (o == a) na++; else nb++;
    fputs(h, o); fputs(q, o); fputs(p, o); fputs(r, o);
  }
  fclose(a); fclose(b); printf("spots %ld first %ld confirm %ld\n", seen, na, nb); return 0;
}
