#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define N 178
static int a[N+1];
static long bestE;
static int bestSeq[N+1];
static char bestTag[128];

static long evalE(int *s){
  long E=0;
  for(int k=1;k<N;k++){ int c=0; for(int i=1;i<=N-k;i++) c+=s[i]*s[i+k]; E+=(long)c*c; }
  return E;
}
static void offer(int *s,const char*tag){
  long E=evalE(s);
  if(E<bestE){ bestE=E; memcpy(bestSeq,s,sizeof(int)*(N+1)); strncpy(bestTag,tag,127);
    FILE*f=fopen("seed_best.txt","w"); for(int i=1;i<=N;i++) fputc(s[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
    printf("new best E=%ld tag=%s\n",E,tag); fflush(stdout);
  }
}
static int isprime(int x){ if(x<2) return 0; for(int d=2;d*d<=x;d++) if(x%d==0) return 0; return 1; }
static int chi(int x,int p){ if(x%p==0) return 0; long r=1, b=x%p, e=(p-1)/2; while(e){ if(e&1) r=r*b%p; b=b*b%p; e>>=1; } return r==1?1:-1; }

int main(void){
  bestE = 1L<<60;
  int primes[3]={179,181,0};
  for(int pi=0;primes[pi];pi++){
    int p=primes[pi];
    for(int rot=0;rot<p;rot++){
      int full[600];
      for(int j=0;j<p;j++){ int v=chi((j+rot)%p,p); full[j] = (v==0)?1:v; }
      for(int off=0;off+ N <= p; off++){
        for(int i=1;i<=N;i++) a[i]=full[off+i-1];
        char tag[128]; snprintf(tag,128,"legendre p=%d rot=%d off=%d",p,rot,off);
        offer(a,tag);
      }
    }
  }
  /* m-sequences, degree 8..8 (length 255) via LFSR, all rotations, windows */
  for(int tap=1;tap<256;tap++){
    /* 8-bit LFSR: x^8 + ... ; use taps mask */
    int state=0xAC; int seq[256];
    for(int t=0;t<255;t++){
      seq[t]= (state&1)?1:-1;
      int fb = __builtin_parity(state & tap);
      state = ((state>>1) | (fb<<7)) & 0xFF;
    }
    /* check period 255 */
    int ok=1; for(int t=1;t<255 && ok;t++){ /* crude: ensure not all same */ }
    for(int rot=0;rot<255;rot++){
      for(int off=0;off+ N <= 255; off++){
        for(int i=1;i<=N;i++){ a[i]=seq[(rot+off+i-1)%255]; }
        char tag[128]; snprintf(tag,128,"mseq tap=%d rot=%d off=%d",tap,rot,off);
        offer(a,tag);
      }
    }
  }
  printf("BEST E=%ld tag=%s score=%ld\n",bestE,bestTag,15842000000L/bestE);
  return 0;
}
