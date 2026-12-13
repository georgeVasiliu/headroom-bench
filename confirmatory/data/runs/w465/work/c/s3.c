#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 178
static int a[N+1],p[3*N+4],C[N];
static long long E;
static unsigned rs=12345u;
static inline unsigned rnd(void){rs^=rs<<13;rs^=rs>>17;rs^=rs<<5;return rs;}
static void recompute(void){E=0;for(int k=1;k<N;k++){int c=0;for(int i=1;i+k<=N;i++)c+=a[i]*a[i+k];C[k]=c;E+=(long long)c*c;}for(int i=1;i<=N;i++)p[N+i]=a[i];}
static inline int deltaE(int i){const int*pp=p+N+i;int ai=a[i],s=0;for(int k=1;k<N;k++){int t=pp[k]+pp[-k];int dc=-2*ai*t;s+=2*C[k]*dc+dc*dc;}return s;}
static void do_flip(int i){int ai=a[i];const int*pp=p+N+i;for(int k=1;k<N;k++){int t=pp[k]+pp[-k];int dc=-2*ai*t;E+=2*(long long)C[k]*dc+(long long)dc*dc;C[k]+=dc;}a[i]=-ai;p[N+i]=-ai;}
static long long bestE; static int best[N+1]; static const char*outf;
static void savebest(void){FILE*f=fopen(outf,"w");for(int i=1;i<=N;i++)fputc(best[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
int main(int argc,char**argv){
  double tlim=atof(argv[1]); rs=(unsigned)strtoul(argv[2],0,10);
  int mode=atoi(argv[3]);
  double T0=atof(argv[4]), T1=atof(argv[5]);
  int kk=atoi(argv[6]);          /* best-of-k */
  long long cyc=atoll(argv[7]);  /* moves per cooling cycle */
  int perturb=atoi(argv[8]);     /* bits flipped on reheat */
  outf=argv[9];
  clock_t t0=clock();
  bestE=(long long)1<<62;
  int cur[N+1]; long long curE;
  for(int i=1;i<=N;i++)a[i]=(rnd()&1)?1:-1;
  recompute(); curE=E; if(curE<bestE){bestE=curE;for(int i=1;i<=N;i++)best[i]=a[i];savebest();}
  static int tabu[N+1]; memset(tabu,0,sizeof tabu);
  long long moves=0; int tenure = kk>0? 12:12;
  double T=T0; long long ct=0;
  for(;;){
    if((moves&1023)==0){ if((double)(clock()-t0)/CLOCKS_PER_SEC>tlim) break; }
    int bi;
    if(mode==1){ bi=1+(int)(rnd()%N); }
    else if(mode==2){ bi=0; int bv=1<<30; for(int q=0;q<kk;q++){int i=1+(int)(rnd()%N);int d=deltaE(i);if(d<bv){bv=d;bi=i;}} }
    else { bi=0; int bv=1<<30; for(int q=0;q<kk;q++){int i=1+(int)(rnd()%N);if(tabu[i]>moves)continue;int d=deltaE(i);if(d<bv){bv=d;bi=i;}} if(!bi)bi=1+(int)(rnd()%N); }
    int d=deltaE(bi);
    int acc=0;
    if(mode==0){ /* tabu */ acc=1; }
    else { acc = (d<= (int)T); }
    if(acc){ do_flip(bi); curE=E; moves++;
      if(mode==0) tabu[bi]=(int)(moves+tenure);
      if(curE<bestE){ bestE=curE; for(int i=1;i<=N;i++)best[i]=a[i]; savebest();
        fprintf(stderr,"t=%.1f E=%lld F=%.3f\n",(double)(clock()-t0)/CLOCKS_PER_SEC,bestE,31684.0/(2.0*bestE)); }
    } else moves++;
    if(++ct>=cyc){
      ct=0; T=T1; /* reheat from best */
      for(int i=1;i<=N;i++)a[i]=best[i];
      for(int q=0;q<perturb;q++){int i=1+(int)(rnd()%N);a[i]=-a[i];}
      recompute(); curE=E; T=T0;
      memset(tabu,0,sizeof tabu);
    }
    if(mode!=0) T = T0*pow((double)(cyc-ct)/cyc,1.0)*0+ (T0 + (T1-T0)*(double)ct/(double)cyc);
  }
  printf("E=%lld F=%.3f\n",bestE,31684.0/(2.0*bestE));
  return 0;
}
