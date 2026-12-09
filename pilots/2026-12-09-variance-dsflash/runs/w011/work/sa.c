#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define R 31
#define K 16
#define NT 560
#define NP 27

static int M[R][K];
static unsigned char cnt[NT][NP];
static int score;

static int tr[NT][3];
static int cl_t[K][105], cl_w[K][105], cl_c1[K][105], cl_w1[K][105], cl_c2[K][105], cl_w2[K][105], cl_n[K];

static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
static inline int rnd(int n){return (int)(xr()%(unsigned long long)n);}
static inline double rndd(){return (xr()>>11)*(1.0/9007199254740992.0);}

static void setup(void){
  int t=0;
  for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++){tr[t][0]=i;tr[t][1]=j;tr[t][2]=l;t++;}
  for(int c=0;c<K;c++){
    int n=0;
    for(int tt=0;tt<NT;tt++){
      int pos=-1;
      for(int q=0;q<3;q++) if(tr[tt][q]==c) pos=q;
      if(pos<0) continue;
      int oc[2],w[2],m=0;
      for(int q=0;q<3;q++) if(q!=pos){oc[m]=tr[tt][q];w[m]=(q==0?9:(q==1?3:1));m++;}
      cl_t[c][n]=tt; cl_w[c][n]=(pos==0?9:(pos==1?3:1));
      cl_c1[c][n]=oc[0]; cl_w1[c][n]=w[0];
      cl_c2[c][n]=oc[1]; cl_w2[c][n]=w[1];
      n++;
    }
    cl_n[c]=n;
  }
}

static void fullscore(void){
  memset(cnt,0,sizeof(cnt));
  for(int r=0;r<R;r++)for(int tt=0;tt<NT;tt++){
    int p=9*M[r][tr[tt][0]]+3*M[r][tr[tt][1]]+M[r][tr[tt][2]];
    cnt[tt][p]++;
  }
  score=0;
  for(int tt=0;tt<NT;tt++)for(int p=0;p<NP;p++) if(cnt[tt][p]) score++;
}

static void writeout(const char*path){
  FILE*f=fopen(path,"w");
  for(int r=0;r<R;r++){for(int c=0;c<K;c++){fprintf(f,"%d",M[r][c]); if(c<K-1)fputc(' ',f);} fputc('\n',f);}
  fclose(f);
}

int main(int argc,char**argv){
  double timelimit = argc>1?atof(argv[1]):10.0;
  const char*outpath = argc>2?argv[2]:"best.txt";
  int seed = argc>3?atoi(argv[3]):12345;
  rngstate = 88172645463325252ULL ^ ((unsigned long long)seed*2654435761ULL+12345ULL);
  setup();
  int best=0;
  clock_t t0=clock();
  // init random
  for(int r=0;r<R;r++)for(int c=0;c<K;c++)M[r][c]=rnd(3);
  fullscore();
  best=score;
  writeout(outpath);
  // simulated annealing
  double T0=1.2,T1=0.08;
  long long moves=0;
  double T=T0;
  long long sinceImp=0;
  while(1){
    if((moves&1023)==0){
      double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
      if(el>timelimit) break;
    }
    moves++;
    int r=rnd(R), c=rnd(K);
    int old=M[r][c];
    int nv=rnd(2); if(nv>=old) nv++;
    int n=cl_n[c];
    int delta=0;
    int po[105],pn[105];
    for(int k=0;k<n;k++){
      int tt=cl_t[c][k];
      int rest=cl_w1[c][k]*M[r][cl_c1[c][k]]+cl_w2[c][k]*M[r][cl_c2[c][k]];
      int a=cl_w[c][k]*old+rest, b=cl_w[c][k]*nv+rest;
      po[k]=a; pn[k]=b;
      if(a!=b){
        if(cnt[tt][a]==1) delta--;
        if(cnt[tt][b]==0) delta++;
      }
    }
    if(delta>=0 || rndd()<exp(delta/T)){
      M[r][c]=nv;
      for(int k=0;k<n;k++){
        int tt=cl_t[c][k];
        if(po[k]!=pn[k]){cnt[tt][po[k]]--;cnt[tt][pn[k]]++;}
      }
      score+=delta;
      if(score>best){best=score;writeout(outpath);sinceImp=0;}
    }
    sinceImp++;
    // cooling cycles
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    double frac=el/timelimit;
    T=T0*pow(T1/T0,frac);
    if(sinceImp>20000000){ // reheat
      T=T0*0.5; sinceImp=0;
    }
  }
  fprintf(stderr,"best=%d moves=%lld\n",best,moves);
  writeout(outpath);
  return 0;
}
