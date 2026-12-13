#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 650
static int x[N+1];
static int off[N+2], len_[N+1];
static int S[4400], T[4400];
static int E;
static int ndiv[N+1][24], ndc[N+1];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static int best_x[N+1]; static int bestE=1<<30;
static void init(){
  int p=0;
  for(int d=1;d<=N;d++){ off[d]=p; len_[d]=N/d; p+=len_[d]; }
  E=0;
  for(int d=1;d<=N;d++){int o=off[d],L=len_[d],s=0;
    for(int m=1;m<=L;m++){s+=x[m*d];S[o+m-1]=s;}
    int t=0; for(int k=L;k>=1;k--){t+=S[o+k-1];T[o+k-1]=t;}
    for(int m=1;m<=L;m++)E+=S[o+m-1]*S[o+m-1];
  }
}
static inline int delta(int i){
  int c=-2*x[i]; int dd=0;
  int *dv=ndiv[i], nc=ndc[i];
  for(int j=0;j<nc;j++){int d=dv[j];int k0=i/d;int L=len_[d];int o=off[d];
    dd += 2*c*T[o+k0-1] + c*c*(L-k0+1);}
  return dd;
}
static inline void flip(int i){
  int c=-2*x[i];
  int *dv=ndiv[i], nc=ndc[i];
  for(int j=0;j<nc;j++){int d=dv[j];int k0=i/d;int L=len_[d];int o=off[d];
    E += 2*c*T[o+k0-1] + c*c*(L-k0+1);
    for(int m=k0;m<=L;m++)S[o+m-1]+=c;
    int cc=c*(L-k0+1);
    for(int k=1;k<=k0;k++)T[o+k-1]+=cc;
    for(int k=k0+1;k<=L;k++)T[o+k-1]+=c*(L-k+1);
  }
  x[i]=-x[i];
}
static void save(const char*path,int *v){
  FILE*f=fopen(path,"w"); for(int i=1;i<=N;i++) fputc(v[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
}
static int perm[N+1];
static void descend(int plateau){
  int improved=1,pass=0;
  while(improved && pass<400){
    improved=0; pass++;
    for(int i=1;i<=N;i++){int j=1+(int)(rnd()%N);int t=perm[i];perm[i]=perm[j];perm[j]=t;}
    for(int t=1;t<=N;t++){int i=perm[t]; int d=delta(i); if(d<0 || (plateau && d==0 && (rnd()&1))){flip(i);improved=1;}}
  }
}
static void load(const char*p){FILE*f=fopen(p,"r");if(!f)return;int ch,i=1;while((ch=fgetc(f))!=EOF&&i<=N){if(ch=='+')x[i++]=1;else if(ch=='-')x[i++]=-1;}fclose(f);}
static void kick_target(){
  // find max |S(d,m)|
  int bd=1,bm=1,bs=0;
  for(int d=1;d<=N;d++){int o=off[d],L=len_[d];for(int m=1;m<=L;m++){int v=S[o+m-1];if(v<0)v=-v;if(v>bs){bs=v;bd=d;bm=m;}}}
  int k=1+(int)(rnd()%3);
  for(int t=0;t<k;t++){int j=1+(int)(rnd()%bm); flip(j*bd);}
}
int main(int argc,char**argv){
  int seed=argc>1?atoi(argv[1]):1; double secs=argc>2?atof(argv[2]):10.0;
  int mode=argc>3?atoi(argv[3]):0; const char*out=argc>4?argv[4]:"f.txt";
  rs^=seed*0x9E3779B97F4A7C15ULL;
  for(int i=1;i<=N;i++){ndc[i]=0;for(int d=1;d<=i;d++)if(i%d==0)ndiv[i][ndc[i]++]=d;perm[i]=i;}
  if(argc>5)load(argv[5]); else for(int i=1;i<=N;i++)x[i]=(rnd()&1)?1:-1;
  init(); descend(1);
  bestE=E; memcpy(best_x,x,sizeof(x)); save(out,x);
  clock_t t0=clock(); long long iters=0, stall=0; int lastb=bestE;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < secs){
    if(mode==1 || (mode==2 && (rnd()&1))) kick_target();
    else {int k=1+(int)(rnd()%3);for(int t=0;t<k;t++)flip(1+(int)(rnd()%N));}
    descend(1); iters++;
    if(E<=bestE){ if(E<bestE){bestE=E;memcpy(best_x,x,sizeof(x));save(out,x);} }
    else {memcpy(x,best_x,sizeof(x)); init();}
    stall++;
    if(stall>4000){ // diversify: restart from best with bigger kick
      memcpy(x,best_x,sizeof(x)); init();
      int k=4+(int)(rnd()%10); for(int t=0;t<k;t++)flip(1+(int)(rnd()%N));
      stall=0;
    }
  }
  printf("seed %d mode %d bestE %d score %lld iters %lld\n",seed,mode,bestE,1000000000LL/bestE,iters);
  save(out,best_x);
  return 0;
}
