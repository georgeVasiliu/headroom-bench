#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#ifndef M
#define M 179
#endif
#define N 178
#define H ((M-1)/2)   /* centre index, also number of even shifts */
#define PAD 128
static int pq[2][3*PAD];  /* parity arrays, padded */
static int C2[H+1];
static unsigned long long rs;
static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>11); }
static inline int *ptr(int j){ return pq[j&1]+PAD+(j>>1); }
static void full(int *a){ for(int j=0;j<M;j++) a[j]=*ptr(j); }
static int energyC2(void){ int a[M]; full(a); int E=0; for(int t=1;t<=H;t++){ int k=2*t,c=0; for(int i=0;i+k<M;i++) c+=a[i]*a[i+k]; C2[t]=c; E+=c*c; } return E; }
static int en(const int *a,int n){ int E=0; for(int k=1;k<n;k++){int c=0; for(int i=0;i+k<n;i++) c+=a[i]*a[i+k]; E+=c*c;} return E; }
static int fileE=1<<30; static const char *outf;
static void loadfile(void){ FILE*f=fopen(outf,"r"); if(!f) return; int n=0,ch; int t[N]; while((ch=fgetc(f))!=EOF && n<N){ if(ch=='+') t[n++]=1; else if(ch=='-') t[n++]=-1; } fclose(f); if(n==N) fileE=en(t,N); }
static void save(const int *s,int E){ if(E>=fileE) return; fileE=E; char tmp[600]; snprintf(tmp,600,"%s.tmp",outf); FILE*f=fopen(tmp,"w"); for(int i=0;i<N;i++) fputc(s[i]>0?'+':'-',f); fputc('\n',f); fclose(f); rename(tmp,outf); }
static int dbest=1<<30;
static void derive(const int *a){
  int b[N+2];
#if M==179
  for(int o=0;o<2;o++){ memcpy(b,a+o,sizeof(int)*N); int E=en(b,N); if(E<dbest) dbest=E; save(b,E); }
#else
  for(int o=0;o<4;o++){ int s=(o&1)?1:-1; if(o<2){ b[0]=s; memcpy(b+1,a,sizeof(int)*M);} else { memcpy(b,a,sizeof(int)*M); b[N-1]=s; } int E=en(b,N); if(E<dbest) dbest=E; save(b,E); }
#endif
}
int main(int argc,char**argv){
  if(argc<7){ fprintf(stderr,"args\n"); return 1; }
  rs=strtoull(argv[1],0,10)*2654435761ULL+88172645463325252ULL; double secs=atof(argv[2]); int L=atoi(argv[3]);
  int tmin=atoi(argv[4]), tex=atoi(argv[5]); outf=argv[6];
  memset(pq,0,sizeof pq); loadfile();
  int runbest=1<<30; long long iters=0,restarts=0; int tabu[H+1];
  clock_t t0=clock();
  while((double)(clock()-t0)/CLOCKS_PER_SEC<secs){
    for(int m=0;m<=H;m++){ int v=(rnd()&1)?1:-1; *ptr(H-m)=v; *ptr(H+m)=(m&1)?-v:v; }
    restarts++;
    int E=energyC2(); int wbest=E; int wb[M]; full(wb);
    for(int m=0;m<=H;m++) tabu[m]=0;
    for(int it=1; it<=L; it++){
      int bm=-1,bE=1<<30,cnt=0;
      for(int m=0;m<=H;m++){
        int *u1=ptr(H-m), *u2=ptr(H+m); int a1=2*(*u1), a2=(m?2*(*u2):0); int s=0;
        for(int t=1;t<=H;t++){ int d=C2[t]-a1*(u1[t]+u1[-t])-a2*(u2[t]+u2[-t]); s+=d*d; }
        if(m){ int d=C2[m]-a1*(u1[m]+u1[-m])-a2*(u2[m]+u2[-m]); int d2=d+a1*a2; s+=d2*d2-d*d; }
        if(tabu[m]>it && s>=wbest) continue;
        if(s<bE){bE=s;bm=m;cnt=1;} else if(s==bE){ cnt++; if(rnd()%cnt==0) bm=m; }
      }
      if(bm<0) continue;
      { int m=bm; int *u1=ptr(H-m), *u2=ptr(H+m); int a1=2*(*u1), a2=(m?2*(*u2):0);
        for(int t=1;t<=H;t++) C2[t]-=a1*(u1[t]+u1[-t])+a2*(u2[t]+u2[-t]);
        if(m) C2[m]+=a1*a2;
        *u1=-*u1; if(m) *u2=-*u2; }
      E=bE; tabu[bm]=it+tmin+(tex>0?rnd()%tex:0);
      if(E<wbest){ wbest=E; full(wb); if(wbest*100<=runbest*108) derive(wb); }
      iters++;
    }
    if(wbest<runbest) runbest=wbest;

  }
  printf("M=%d L=%d skewbest=%d (F=%.3f) derivedbest=%d fileE=%d restarts=%lld iters=%lld cpu=%.1f\n",M,L,runbest,(double)M*M/(2.0*runbest),dbest,fileE,restarts,iters,(double)(clock()-t0)/CLOCKS_PER_SEC);
  return 0;
}
