#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

#define N 178
#define MAXE 20000

static uint64_t rs=88172645463325252ULL;
static inline uint64_t rnd(void){uint64_t x=rs;x^=x<<13;x^=x>>7;x^=x<<17;rs=x;return x;}

int W;
int *seqA,*seqB,*CA,*CB,*Ea,*Eb;
int head[MAXE+2], nxt[1], *bucketNext;
int *candE,*candPar,*candBit;

int main(int argc,char**argv){
  W=argc>1?atoi(argv[1]):10000;
  rs+=(uint64_t)(argc>2?atoll(argv[2]):1)*0x9E3779B97F4A7C15ULL;
  seqA=malloc(sizeof(int)*(size_t)W*N); seqB=malloc(sizeof(int)*(size_t)W*N);
  CA=malloc(sizeof(int)*(size_t)W*N); CB=malloc(sizeof(int)*(size_t)W*N);
  Ea=malloc(sizeof(int)*W); Eb=malloc(sizeof(int)*W);
  candE=malloc(sizeof(int)*(size_t)2*W); candPar=malloc(sizeof(int)*(size_t)2*W); candBit=malloc(sizeof(int)*(size_t)2*W);
  bucketNext=malloc(sizeof(int)*(size_t)2*W);
  /* level 1: single element +1 */
  seqA[0]=1; Ea[0]=0;
  int cnt=1;
  int *sq=seqA,*sq2=seqB,*cc=CA,*cc2=CB,*ee=Ea,*ee2=Eb;
  for(int L=1;L<N;L++){   /* have candidates of length L; extend to L+1 */
    int nc=0;
    for(int i=0;i<cnt;i++){
      int *s=sq+(size_t)i*N, *c=cc+(size_t)i*N;
      for(int b=-1;b<=1;b+=2){
        int e=0;
        int *c2=CB; /* unused */
        /* compute new E */
        int k;
        int base=(int)(size_t)nc;
        int *sc=s; (void)sc;
        int ee_=0;
        int tmp[1]; (void)tmp;
        /* inline: newC[k]=c[k]+s[L-k]*b ; newC[L]=s[0]*b */
        for(k=1;k<L;k++){ int v=c[k]+s[L-k]*b; ee_+=v*v; }
        { int v=s[0]*b; ee_+=v*v; }
        candE[nc]=ee_; candPar[nc]=i; candBit[nc]=b;
        (void)c2;(void)base;(void)k;
        nc++;
      }
    }
    /* bucket select top W by E */
    int tot=MAXE+2;
    for(int t=0;t<tot;t++) head[t]=-1;
    for(int t=nc-1;t>=0;t--){ int e=candE[t]; if(e>MAXE)e=MAXE; bucketNext[t]=head[e]; head[e]=t; }
    int take=0;
    for(int e=0;e<tot&&take<W;e++){
      for(int t=head[e];t!=-1&&take<W;t=bucketNext[t]){
        int par=candPar[t], b=candBit[t];
        int *ps=sq+(size_t)par*N, *pc=cc+(size_t)par*N;
        int *ns=sq2+(size_t)take*N, *nc2=cc2+(size_t)take*N;
        memcpy(ns,ps,sizeof(int)*L);
        ns[L]=b;
        for(int k=1;k<L;k++) nc2[k]=pc[k]+ps[L-k]*b;
        nc2[L]=ps[0]*b;
        ee2[take]=candE[t];
        take++;
      }
    }
    /* swap */
    int *ts=sq;sq=sq2;sq2=ts;
    int *tc=cc;cc=cc2;cc2=tc;
    int *te=ee;ee=ee2;ee2=te;
    cnt=take;
    if(L==N-1){
      int bi=0; for(int i=1;i<cnt;i++) if(ee[i]<ee[bi]) bi=i;
      fprintf(stderr,"beam W=%d best E=%d MF=%.5f\n",W,ee[bi],(double)N*N/(2.0*ee[bi]));
      FILE*f=fopen("beam_seq.txt","w");
      for(int i=0;i<N;i++) fputc(sq[(size_t)bi*N+i]>0?'+':'-',f);
      fputc('\n',f); fclose(f);
    }
  }
  return 0;
}
