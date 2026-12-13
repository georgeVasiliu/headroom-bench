#include <stdio.h>
#include <time.h>
#include <math.h>
int main(){ double t=clock(); double s=0; for(long i=0;i<10000000;i++){ s+=exp(-(double)(i%7)/2.0);} printf("%.2f %.1f\n", s, (double)clock()/CLOCKS_PER_SEC); }
