#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 650
static int npair;
static int S[5000];
static int x[N+1];
static int *pj_start[N+1], *pj_list[N+1];
static int cj[N+1];
static int pid[700][700]; /* pid[d][m] */
static long long E;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned long long)n);}

static void build(){
  npair=0;
  for(int d=1;d<=N;d++)for(int m=1;m*d<=N;m++){pid[d][m]=npair++;}
  for(int j=1;j<=N;j++){
    int cnt=0;
    for(int d=1;d<=j;d++) if(j%d==0){ int lo=j/d; for(int m=lo;m*d<=N;m++) cnt++; }
    cj[j]=cnt;
    pj_list[j]=malloc(sizeof(int)*cnt);
    int k=0;
    for(int d=1;d<=j;d++) if(j%d==0){ int lo=j/d; for(int m=lo;m*d<=N;m++) pj_list[j][k++]=pid[d][m]; }
  }
}
static void loadS(){
  for(int d=1;d<=N;d++){int t=0;for(int m=1;m*d<=N;m++){t+=x[m*d];S[pid[d][m]]=t;}}
  E=0;for(int p=0;p<npair;p++)E+=(long long)S[p]*S[p];
}
static void save(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
/* one sweep; returns number of flips */
static int sweep(){
  static int perm[N+1];
  for(int i=1;i<=N;i++)perm[i]=i;
  for(int i=N;i>1;i--){int k=rndi(i)+1;int t=perm[i];perm[i]=perm[k];perm[k]=t;}
  int flips=0;
  for(int ii=1;ii<=N;ii++){
    int j=perm[ii];
    int *L=pj_list[j];int c=cj[j];
    long long T=0;for(int k=0;k<c;k++)T+=S[L[k]];
    long long delta=4LL*c-4LL*x[j]*T;
    if(delta<0){
      E+=delta; x[j]=-x[j]; int add=2*x[j];
      for(int k=0;k<c;k++)S[L[k]]+=add;
      flips++;
    }
  }
  return flips;
}
int main(int argc,char**argv){
  build();
  const char*initf=argc>1?argv[1]:"";
  if(strlen(initf)>0){
    FILE*f=fopen(initf,"r");int i=1;int ch;
    while((ch=fgetc(f))!=EOF && i<=N){ if(ch=='+'){x[i++]=1;} else if(ch=='-'){x[i++]=-1;} }
    fclose(f);
  } else { for(int i=1;i<=N;i++)x[i]=(rndi(2)?1:-1); }
  if(argc>2) rs=strtoull(argv[2],0,10)*2654435761ULL+12345;
  for(int i=0;i<200;i++) rnd();
  loadS();
  long long best=E; save("best.txt");
  int iters = argc>3?atoi(argv[3]):200000;
  for(int it=0;it<iters;it++){
    while(sweep()>0);
    if(E<best){best=E;save("best.txt");fprintf(stderr,"it %d best %lld\n",it,best);}
    /* kick */
    int k = 2 + rndi(1+ (it%3==0?30:8));
    for(int t=0;t<k;t++){
      int j=rndi(N)+1;
      int *L=pj_list[j];int c=cj[j];
      long long T=0;for(int q=0;q<c;q++)T+=S[L[q]];
      E += 4LL*c-4LL*x[j]*T; x[j]=-x[j]; int add=2*x[j];
      for(int q=0;q<c;q++)S[L[q]]+=add;
    }
  }
  printf("%lld\n",best);
  return 0;
}
