#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define N 178
static int a[N], C[N];
static long energy(void){
  long e=0;
  for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;e+=(long)c*c;}
  return e;
}
static void show(int *s){ for(int i=0;i<N;i++) putchar(s[i]>0?'+':'-'); putchar('\n'); }

int main(void){
  long bestE=1L<<60; int best[N]; char kind[200]="none";
  /* Legendre sequences */
  for(int p=179;p<=460;p++){
    int isp=1; for(int d=2;d*d<=p;d++) if(p%d==0){isp=0;break;}
    if(!isp) continue;
    int leg[600];
    for(int x=0;x<p;x++) leg[x]=0;
    for(int x=1;x<p;x++){
      long b=x%p, e=(p-1)/2, r=1;
      while(e){ if(e&1) r=r*b%p; b=b*b%p; e>>=1; }
      leg[x]=(r==1)?1:-1;
    }
    int s[600];
    for(int rot=0;rot<p;rot++){
      for(int i=0;i<p;i++){ int v=leg[(i+rot)%p]; s[i]=(v==0)?1:v; }
      for(int st=0; st+N<=p; st++){
        for(int i=0;i<N;i++) a[i]=s[st+i];
        long e=energy();
        if(e<bestE){bestE=e; memcpy(best,a,sizeof(a)); sprintf(kind,"legendre p=%d rot=%d st=%d",p,rot,st);}
      }
    }
  }
  printf("LEG best %s E=%ld  F=%.3f\n",kind,bestE, (double)N*N/(2.0*bestE)); show(best);
  /* Rudin-Shapiro */
  {
    int s[N];
    for(int i=0;i<N;i++){ int c=0,x=i; while(x){ if((x&3)==3) c++; x>>=1;} s[i]= (c&1)?-1:1; }
    for(int i=0;i<N;i++) a[i]=s[i];
    long e=energy();
    printf("RS E=%ld F=%.3f\n",e,(double)N*N/(2.0*e));
    if(e<bestE){bestE=e;memcpy(best,a,sizeof(a));}
  }
  /* m-sequences degree 8 and 9, all cyclic shifts, prefix of length N */
  for(int deg=8;deg<=9;deg++){
    int L=(1<<deg)-1;
    for(int poly=1; poly < (1<<deg); poly++){
      /* polynomial x^deg + poly bits (1..deg-1), check primitive by order */
      /* build LFSR: state bits, feedback = parity of taps */
      int taps[20]; int nt=0;
      for(int b=0;b<deg-1;b++) if(poly&(1<<b)) taps[nt++]=b;
      taps[nt++]=deg-1; /* include top? we use standard: x^deg + sum */
      /* generate sequence via x^deg = poly (mod 2) */
      unsigned st=1; int seq[600]; int ok=1;
      for(int i=0;i<L;i++){
        seq[i]= (st&1)?1:-1;
        int fb=0;
        for(int b=0;b<deg-1;b++) if(poly&(1<<b)) fb ^= (st>>b)&1;
        st = (st>>1) | ((unsigned)fb<<(deg-1));
        if(st==0){ ok=0; break; }
      }
      if(!ok) continue;
      if(st!=1) continue; /* not primitive (period != L) */
      for(int rot=0;rot<L;rot++){
        for(int i=0;i<N;i++) a[i]=seq[(i+rot)%L];
        long e=energy();
        if(e<bestE){bestE=e;memcpy(best,a,sizeof(a));sprintf(kind,"mseq deg=%d poly=%d rot=%d",deg,poly,rot);}
      }
    }
  }
  printf("BEST %s E=%ld F=%.3f\n",kind,bestE,(double)N*N/(2.0*bestE)); show(best);
  FILE*f=fopen("seed_best.txt","w"); for(int i=0;i<N;i++) fputc(best[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
  return 0;
}
