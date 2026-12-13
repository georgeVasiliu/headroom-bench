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

static long long gbestE; static int gbest[N+1]; static const char *outf;
static void savebest(void){FILE*f=fopen(outf,"w");for(int i=1;i<=N;i++)fputc(gbest[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}

/* tabu local search from s (in place). returns energy; writes best seq into s */
static int tabu[N+1];
static long long localsearch(int *s, int maxmoves, int stag, int tmin, int tmax){
  for(int i=1;i<=N;i++){a[i]=s[i];tabu[i]=0;}
  recompute();
  long long curE=E, locBest=E, lastImp=0;
  int locS[N+1]; for(int i=1;i<=N;i++) locS[i]=a[i];
  for(int it=1;it<=maxmoves;it++){
    int bi=-1,bv=1<<30;
    for(int i=1;i<=N;i++){
      int d=deltaE(i);
      if(tabu[i]>it && curE+d>=locBest) continue;
      if(d<bv){bv=d;bi=i;}
    }
    if(bi<0) bi=1+(int)(rnd()%N);
    do_flip(bi); curE=E;
    tabu[bi]=it+tmin+(int)(rnd()%(unsigned)(tmax-tmin+1));
    if(curE<locBest){locBest=curE;lastImp=it;for(int i=1;i<=N;i++)locS[i]=a[i];}
    if(it-lastImp>stag) break;
  }
  for(int i=1;i<=N;i++) s[i]=locS[i];
  return (int)locBest;
}

int main(int argc,char**argv){
  double tlim=atof(argv[1]); rs=(unsigned)strtoul(argv[2],0,10);
  int P=atoi(argv[3]); int stag=atoi(argv[4]); int tmin=atoi(argv[5]); int tmax=atoi(argv[6]);
  int maxmv=atoi(argv[7]); int mut=atoi(argv[8]);
  outf=argv[9];
  clock_t t0=clock();
  gbestE=(long long)1<<62;
  static int pop[256][N+1]; static long long popE[256];
  for(int m=0;m<P;m++){
    for(int i=1;i<=N;i++) pop[m][i]=(rnd()&1)?1:-1;
    popE[m]=localsearch(pop[m],maxmv,stag,tmin,tmax);
    if(popE[m]<gbestE){gbestE=popE[m];for(int i=1;i<=N;i++)gbest[i]=pop[m][i];savebest();
      fprintf(stderr,"init m=%d E=%lld F=%.3f\n",m,gbestE,31684.0/(2.0*gbestE));}
  }
  long long kids=0;
  int child[N+1];
  while(1){
    if((kids&63)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tlim) break;
    int x=(int)(rnd()%(unsigned)P), y=(int)(rnd()%(unsigned)P);
    while(y==x) y=(int)(rnd()%(unsigned)P);
    for(int i=1;i<=N;i++) child[i]= (rnd()&1)? pop[x][i] : pop[y][i];
    /* canonicalize: first bit + */
    if(child[1]<0) for(int i=1;i<=N;i++) child[i]=-child[i];
    for(int q=0;q<mut;q++){int i=1+(int)(rnd()%N);child[i]=-child[i];}
    long long e=localsearch(child,maxmv,stag,tmin,tmax);
    kids++;
    if(e<gbestE){gbestE=e;for(int i=1;i<=N;i++)gbest[i]=child[i];savebest();
      fprintf(stderr,"kid=%lld E=%lld F=%.3f t=%.1f\n",kids,gbestE,31684.0/(2.0*gbestE),(double)(clock()-t0)/CLOCKS_PER_SEC);}
    /* replace worst if better and no duplicate */
    int worst=0; for(int m=1;m<P;m++) if(popE[m]>popE[worst]) worst=m;
    if(e<popE[worst]){
      int dup=0;
      for(int m=0;m<P;m++){ if(popE[m]!=e) continue; int same=1;
        for(int i=1;i<=N;i++) if(pop[m][i]!=child[i]){same=0;break;} if(same){dup=1;break;} }
      if(!dup){ popE[worst]=e; for(int i=1;i<=N;i++) pop[worst][i]=child[i]; }
    }
    if((kids%2000)==0){ /* occasional refresh of worst individual */
      int worst2=0; for(int m=1;m<P;m++) if(popE[m]>popE[worst2]) worst2=m;
      if(popE[worst2]>gbestE+ gbestE/3){ for(int i=1;i<=N;i++)pop[worst2][i]=(rnd()&1)?1:-1;
        popE[worst2]=localsearch(pop[worst2],maxmv,stag,tmin,tmax);}
    }
  }
  printf("E=%lld F=%.3f kids=%lld\n",gbestE,31684.0/(2.0*gbestE),kids);
  return 0;
}
