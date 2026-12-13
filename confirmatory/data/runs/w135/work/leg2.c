#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 178
int main(void) {
    int p = 179;
    int L[256];
    for (int i = 0; i < p; i++) {
        int ls = 1;
        if (i != 0) { long long r = 1, b = i, e = (p - 1) / 2; while (e) { if (e & 1) r = r * b % p; b = b * b % p; e >>= 1; } ls = (r == 1) ? 1 : -1; }
        L[i] = ls;
    }
    int bestE = 1 << 30, ba[N];
    int a[N];
    for (int r = 0; r < p; r++) for (int zs = 0; zs < 2; zs++) {
        for (int i = 0; i < N; i++) { int idx = (r + i) % p; a[i] = (idx == 0) ? (zs ? -1 : 1) : L[idx]; }
        int E = 0;
        for (int k = 1; k < N; k++) { int c = 0; for (int i = 0; i + k < N; i++) c += a[i] * a[i + k]; E += c * c; }
        if (E < bestE) { bestE = E; memcpy(ba, a, sizeof(int) * N); }
    }
    FILE *f = fopen("/work/leg2.txt", "w");
    for (int i = 0; i < N; i++) fputc(ba[i] > 0 ? '+' : '-', f);
    fputc('\n', f); fclose(f);
    printf("leg2 bestE=%d score=%lld\n", bestE, 15842000000LL / bestE);
    return 0;
}
