#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>
#define NN 256
#define OFF NN
static int m;                 /* length */
static int ap[3*NN];          /* padded sequence, a = ap+OFF */
#define a (ap+OFF)
static int C[NN];
static int E;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned int xr(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return (unsigned)(rs>>32);}
static inline double rnd01(void){return (xr()>>8)*(1.0/16777216.0);}
static void compute_all(void){
    E=0;
    for(int k=1;k<m;k++){int c=0;for(int i=0;i+k<m;i++)c+=a[i]*a[i+k];C[k]=c;E+=c*c;}
}
static void save_seq(const char*fn,const int*seq,int len){
    FILE*f=fopen(fn,"w");
    for(int i=0;i<len;i++)fputc(seq[i]>0?'+':'-',f);
    fputc('\n',f);fclose(f);
}
