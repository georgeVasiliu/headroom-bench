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
static unsigned char key[R][NT]; // 9*a+3*b+c for triple t in row r
static int score;

static int tr[NT][3];
static int cl_t[K][105], cl_w[K][105], cl_n[K];

static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
static inline int rnd(int n){return (int)(xr()%(unsigned long long)n);}
static inline double rndd(){return (xr()>>11)*(1.0/9007199254740992.0);}

static double accTab[64]; // for delta = -d, d in 1..63
static double curT=0;
static void setT(double T){
  curT=T;
  for(int d=0;d<64;d++) accTab[d]=exp(-d/T);
}

static void setup(void){
  int t=0;
  for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++){tr[t][0]=i;tr[t][1]=j;tr[t][2]=l;t++;}
  for(int c=0;c<K;c++){
    int n=0;
    for(int tt=0;tt<NT;tt++){
      int pos=-1;
      for(int q=0;q<3;q++) if(tr[tt][q]==c) pos=q;
      if(pos<0) continue;
      cl_t[c][n]=tt; cl_w[c][n]=(pos==0?9:(pos==1?3:1));
      n++;
    }
    cl_n[c]=n;
  }
}

static void fullscore(void){
  memset(cnt,0,sizeof(cnt));
  for(int r=0;r<R;r++)for(int tt=0;tt<NT;tt++){
    int p=9*M[r][tr[tt][0]]+3*M[r][tr[tt][1]]+M[r][tr[tt][2]];
    key[r][tt]=p;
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

static int bestScore; static int bestM[R][K];

int main(int argc,char**argv){
  double timelimit = argc>1?atof(argv[1]):10.0;
  const char*outpath = argc>2?argv[2]:"best.txt";
  int seed = argc>3?atoi(argv[3]):12345;
  const char*initpath = argc>4?argv[4]:"";
  rngstate = 88172645463325252ULL ^ ((unsigned long long)seed*2654435761ULL+12345ULL);
  setup();
  clock_t t0=clock();
  if(initpath[0]){
    FILE*f=fopen(initpath,"r");
    for(int r=0;r<R;r++)for(int c=0;c<K;c++) if(fscanf(f,"%d",&M[r][c])!=1){fprintf(stderr,"bad init\n");exit(1);}
    fclose(f);
  } else {
    for(int r=0;r<R;r++)for(int c=0;c<K;c++)M[r][c]=rnd(3);
  }
  fullscore();
  bestScore=score; memcpy(bestM,M,sizeof(M));
  writeout(outpath);
  double T0=0.9,T1=0.05;
  setT(T0);
  long long moves=0;
  long long sinceImp=0;
  double lastTset=-1;
  while(1){
    if((moves&255)==0){
      double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
      if(el>timelimit) break;
      double frac=el/timelimit;
      double T=T0*pow(T1/T0,frac);
      if(fabs(T-lastTset)>0.02*lastTset+1e-9){ setT(T); lastTset=T; }
    }
    moves++;
    int r=rnd(R), c=rnd(K);
    int old=M[r][c];
    int nv=rnd(2); if(nv>=old) nv++;
    int n=cl_n[c];
    int delta=0;
    unsigned char *kr=key[r];
    for(int k=0;k<n;k++){
      int tt=cl_t[c][k];
      int a=kr[tt];
      int b=a+cl_w[c][k]*(nv-old);
      if(cnt[tt][a]==1) delta--;
      if(cnt[tt][b]==0) delta++;
    }
    int accept;
    if(delta>=0) accept=1; else { int d=-delta; accept = (d<64)? (rndd()<accTab[d]) : 0; }
    if(accept){
      M[r][c]=nv;
      for(int k=0;k<n;k++){
        int tt=cl_t[c][k];
        int a=kr[tt];
        int b=a+cl_w[c][k]*(nv-old);
        cnt[tt][a]--; cnt[tt][b]++;
        kr[tt]=b;
      }
      score+=delta;
      if(score>bestScore){bestScore=score;memcpy(bestM,M,sizeof(M));writeout(outpath);sinceImp=0;}
    }
    sinceImp++;
    if(sinceImp>30000000){ // reheat
      setT(T0*0.6); lastTset=T0*0.6; sinceImp=0;
    }
  }
  memcpy(M,bestM,sizeof(M));
  writeout(outpath);
  fprintf(stderr,"best=%d moves=%lld rate=%.2fM/s\n",bestScore,moves,moves/1e6/((double)(clock()-t0)/CLOCKS_PER_SEC));
  return 0;
}
