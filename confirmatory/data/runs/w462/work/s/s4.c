#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 178
static signed char a[N];
static int C[N];
static long E;
static int D[N];
static int tabu[N];
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static long recompute(void){long e=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;e+=(long)c*c;}return e;}
static inline void deltas(int *D){
  for(int j=0;j<N;j++){
    int m = j < N-1-j ? j : N-1-j;
    int g=0,c2=0,k;
    for(k=1;k<=m;k++){ int x=a[j-k], y=a[j+k]; g += C[k]*(x+y); c2 += (x==y); }
    if(j>m){ for(k=m+1;k<=j;k++) g += C[k]*a[j-k]; }
    else   { for(k=m+1;k<N-j;k++) g += C[k]*a[j+k]; }
    D[j] = -4*a[j]*g + 16*c2 + 4*(j>m? 2*j-(N-1) : (N-1)-2*j);
  }
}
static inline void apply(int j,int dj){int aj=a[j];for(int k=1;k<N;k++){int s=0;if(j-k>=0)s+=a[j-k];if(j+k<N)s+=a[j+k];C[k]+=-2*aj*s;}a[j]=-aj;E+=dj;}
static long pair_delta(int j,int l){
  int aj=a[j],al=a[l],K=l-j; long d=0;
  for(int k=1;k<N;k++){
    int sj=0,sl=0;
    if(j-k>=0)sj+=a[j-k]; if(j+k<N)sj+=a[j+k];
    if(l-k>=0)sl+=a[l-k]; if(l+k<N)sl+=a[l+k];
    int dC=-2*(aj*sj+al*sl); if(k==K)dC+=4*aj*al;
    d += 2L*C[k]*dC + (long)dC*dC;
  }
  return d;
}
static void apply_pair(int j,int l,long d){
  int aj=a[j],al=a[l],K=l-j;
  for(int k=1;k<N;k++){
    int sj=0,sl=0;
    if(j-k>=0)sj+=a[j-k]; if(j+k<N)sj+=a[j+k];
    if(l-k>=0)sl+=a[l-k]; if(l+k<N)sl+=a[l+k];
    int dC=-2*(aj*sj+al*sl); if(k==K)dC+=4*aj*al;
    C[k]+=dC;
  }
  a[j]=-aj;a[l]=-al;E+=d;
}
static signed char best_a[N]; static long bestE;
static void save(void){
  FILE*f=fopen("/work/solution.txt","w"); for(int i=0;i<N;i++)fputc(best_a[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
  f=fopen("/work/s/best.txt","w"); for(int i=0;i<N;i++)fputc(best_a[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
}
static void loadseed(const char*p){
  FILE*f=fopen(p,"r"); int i=0,c;
  if(!f) return;
  while((c=fgetc(f))!=EOF && i<N){ if(c=='+')a[i++]=1; else if(c=='-')a[i++]=-1; }
  fclose(f);
  if(i!=N){ for(int j=0;j<N;j++)a[j]=(rnd()&1)?1:-1; }
}
int main(int argc,char**argv){
  double tlim = argc>1? atof(argv[1]):10.0;
  long seed = argc>2? atol(argv[2]):1;
  int tmin = argc>3? atoi(argv[3]):8;
  int trange = argc>4? atoi(argv[4]):8;
  long stallmax = argc>5? atol(argv[5]):6000;
  int use2 = argc>6? atoi(argv[6]):1;
  const char*seedfile = argc>7? argv[7]:"";
  rs=(unsigned long long)seed*88172645463325252ULL+12345ULL; if(!rs)rs=1;
  bestE=1L<<50;
  int first=1;
  clock_t t0=clock(); long total=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tlim){
    if(first && seedfile[0]){
      loadseed(seedfile);
      E=recompute();
      if(E<bestE){bestE=E;memcpy(best_a,a,sizeof a);save();printf("seed E=%ld\n",E);fflush(stdout);}
    } else if(first){
      for(int i=0;i<N;i++)a[i]=(rnd()&1)?1:-1; E=recompute();
      if(E<bestE){bestE=E;memcpy(best_a,a,sizeof a);save();}
    } else {
      memcpy(a,best_a,sizeof a);
      int f=3+(int)(rnd()%10);
      for(int i=0;i<f;i++)a[rnd()%N]=-a[rnd()%N];
      E=recompute();
    }
    first=0;
    memset(tabu,0,sizeof tabu);
    long iter=0,stall=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlim){
      iter++;total++;
      deltas(D);
      int bd=1<<29,bj=-1;
      for(int j=0;j<N;j++){int d=D[j]; if(tabu[j]>iter && E+d>=bestE)continue;
        if(d<bd||(d==bd&&(rnd()&1))){bd=d;bj=j;}}
      if(bj<0){for(int j=0;j<N;j++)if(D[j]<bd){bd=D[j];bj=j;}}
      apply(bj,D[bj]);
      tabu[bj]=iter+tmin+(int)(rnd()%trange);
      if(E<bestE){bestE=E;memcpy(best_a,a,sizeof a);save();stall=0;
        printf("E=%ld tot=%ld\n",E,total);fflush(stdout);}
      else stall++;
      if(stall>stallmax){
        memcpy(a,best_a,sizeof a); E=bestE; recompute();
        int found=0;
        if(use2){
          long bp=0; int pi=-1,pl=-1;
          for(int j=0;j<N;j++)for(int l=j+1;l<N;l++){long d=pair_delta(j,l); if(d<bp){bp=d;pi=j;pl=l;}}
          if(pi>=0){ apply_pair(pi,pl,bp); found=1;
            if(E<bestE){bestE=E;memcpy(best_a,a,sizeof a);save();printf("E=%ld (2f) tot=%ld\n",E,total);fflush(stdout);}
            memset(tabu,0,sizeof tabu); tabu[pi]=iter+30; tabu[pl]=iter+30;
          }
        }
        if(!found){ memcpy(a,best_a,sizeof a); int f=2+(int)(rnd()%7); for(int i=0;i<f;i++)a[rnd()%N]=-a[rnd()%N]; E=recompute(); memset(tabu,0,sizeof tabu); }
        stall=0;
      }
    }
  }
  printf("BEST E=%ld score=%lld total=%ld\n",bestE,(long long)(15842000000LL/bestE),total);
  return 0;
}
