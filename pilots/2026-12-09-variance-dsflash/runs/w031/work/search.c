#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

#define N 23

static int M[N][N];
static long double Inv[N][N];
static long double logdet;
static int bestM[N][N];
static long double bestlog = -1e18;

static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(void){ return (double)(rnd()>>11)*(1.0/9007199254740992.0); }

static void factor(void){
  long double LU[N][N];
  int perm[N];
  for(int i=0;i<N;i++){for(int j=0;j<N;j++)LU[i][j]=(long double)M[i][j]; perm[i]=i;}
  long double ld=0;
  for(int k=0;k<N;k++){
    int p=k; long double mx=fabsl(LU[k][k]);
    for(int i=k+1;i<N;i++){ if(fabsl(LU[i][k])>mx){mx=fabsl(LU[i][k]);p=i;} }
    if(p!=k){ for(int j=0;j<N;j++){long double t=LU[k][j];LU[k][j]=LU[p][j];LU[p][j]=t;} int t=perm[k];perm[k]=perm[p];perm[p]=t; }
    if(mx<1e-30L){ ld=-1e30L; }
    else ld+=logl(mx);
    long double piv=LU[k][k];
    if(piv==0) piv=1e-30L;
    for(int i=k+1;i<N;i++){ long double f=LU[i][k]/piv; LU[i][k]=f; for(int j=k+1;j<N;j++) LU[i][j]-=f*LU[k][j]; }
  }
  logdet=ld;
  long double z[N];
  for(int j=0;j<N;j++){
    for(int i=0;i<N;i++) z[i]=0;
    z[perm[j]]=1.0L;
    for(int i=0;i<N;i++){ long double s=z[i]; for(int k=0;k<i;k++) s-=LU[i][k]*z[k]; z[i]=s; }
    for(int i=N-1;i>=0;i--){ long double s=z[i]; for(int k=i+1;k<N;k++) s-=LU[i][k]*z[k]; z[i]= (LU[i][i]==0?0.0L:s/LU[i][i]); }
    for(int i=0;i<N;i++) Inv[i][j]=z[i];
  }
}

/* apply flip of M[i][j] (i!=j), updating inverse */
static int apply_flip(int i,int j){
  long double m=(long double)M[i][j];
  long double d=1.0L-2.0L*m*Inv[j][i];
  if(fabsl(d)<1e-12L) return 0;
  long double col[N],row[N];
  for(int a=0;a<N;a++) col[a]=Inv[a][i];
  for(int b=0;b<N;b++) row[b]=Inv[j][b];
  long double c=2.0L*m/d;
  for(int a=0;a<N;a++){ long double ca=c*col[a];
    for(int b=0;b<N;b++) Inv[a][b]+= ca*row[b]; }
  M[i][j]=-M[i][j];
  logdet+=logl(fabsl(d));
  return 1;
}

static void randomize(void){
  for(int i=0;i<N;i++){ M[i][i]=0; for(int j=0;j<N;j++) if(i!=j) M[i][j]= (rnd()&1)?1:-1; }
}

static void save(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<N;i++){ for(int j=0;j<N;j++){ if(j)fputc(' ',f); fputs(M[i][j]>0?"1":"-1",f);} fputc('\n',f);} 
  fclose(f);
}

static int load(const char*path){
  FILE*f=fopen(path,"r"); if(!f) return 0;
  for(int i=0;i<N;i++) for(int j=0;j<N;j++) if(fscanf(f,"%d",&M[i][j])!=1){fclose(f);return 0;}
  fclose(f); return 1;
}

int main(int argc,char**argv){
  rs = 88172645463325252ULL ^ (unsigned long long)time(NULL);
  if(argc>1 && argv[1][0]=='l'){ if(load(argv[2])) { factor(); } }
  int iters_budget = (argc>3)? atoi(argv[3]) : 100000000;
  long it=0;
  while(it<iters_budget){
    if(!(argc>1 && argv[1][0]=='l')) randomize();
    factor();
    int stall=0;
    while(stall<200000 && it<iters_budget){
      /* steepest ascent */
      long double bd=1e-9L; int bi=-1,bj=-1;
      for(int i=0;i<N;i++) for(int j=0;j<N;j++) if(i!=j){
        long double d=1.0L-2.0L*(long double)M[i][j]*Inv[j][i];
        if(fabsl(d)<1e-9L) continue;
        long double dl=logl(fabsl(d));
        if(dl>bd){ bd=dl; bi=i; bj=j; }
      }
      if(bi>=0){
        apply_flip(bi,bj); stall=0; it++;
        if(logdet>bestlog){ bestlog=logdet; memcpy(bestM,M,sizeof(M)); save("best.txt"); }
      } else {
        /* perturb */
        int k=1+(int)(urand()*6);
        for(int t=0;t<k;t++){
          int i=rnd()%N, j=rnd()%N; if(i==j) continue;
          apply_flip(i,j);
        }
        factor();
        stall++;
        if(logdet>bestlog){ bestlog=logdet; memcpy(bestM,M,sizeof(M)); save("best.txt"); }
      }
    }
    if(argc>1 && argv[1][0]=='l') break;
  }
  fprintf(stderr,"bestlog=%Lf exp=%Lg\n",bestlog,expl(bestlog));
  memcpy(M,bestM,sizeof(M));
  save("best.txt");
  return 0;
}
