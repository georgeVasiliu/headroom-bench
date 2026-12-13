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
static unsigned char key[R][NT];
static unsigned char cov[NT];
static int score;
static int tr[NT][3];
static int cl_t[K][105], cl_w[K][105], cl_n[K];
static unsigned short aff[NT][300]; static int affn[NT];
static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
static inline int rnd(int n){return (int)(xr()%(unsigned long long)n);}
static inline double rndd(){return (xr()>>11)*(1.0/9007199254740992.0);}
static double accTab[128];
static void setT(double T){for(int d=0;d<128;d++)accTab[d]=exp(-d/T);}
static void setup(void){
  int t=0;
  for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++){tr[t][0]=i;tr[t][1]=j;tr[t][2]=l;t++;}
  for(int c=0;c<K;c++){int n=0;
    for(int tt=0;tt<NT;tt++){int pos=-1;for(int q=0;q<3;q++)if(tr[tt][q]==c)pos=q;
      if(pos<0)continue;cl_t[c][n]=tt;cl_w[c][n]=(pos==0?9:(pos==1?3:1));n++;}
    cl_n[c]=n;}
  for(int s=0;s<NT;s++){int n=0;
    for(int u=0;u<NT;u++){int sh=0;
      for(int a=0;a<3;a++)for(int b=0;b<3;b++)if(tr[s][a]==tr[u][b])sh=1;
      if(sh)aff[s][n++]=u;}
    affn[s]=n;}
}
static void fullscore(void){
  memset(cnt,0,sizeof(cnt));
  for(int r=0;r<R;r++)for(int tt=0;tt<NT;tt++){
    int p=9*M[r][tr[tt][0]]+3*M[r][tr[tt][1]]+M[r][tr[tt][2]];
    key[r][tt]=p;cnt[tt][p]++;}
  score=0;
  for(int tt=0;tt<NT;tt++){int c=0;for(int p=0;p<NP;p++)if(cnt[tt][p])c++;cov[tt]=c;score+=c;}
}
static void writeout(const char*path){
  FILE*f=fopen(path,"w");
  for(int r=0;r<R;r++){for(int c=0;c<K;c++){fprintf(f,"%d",M[r][c]);if(c<K-1)fputc(' ',f);}fputc('\n',f);}
  fclose(f);}
static int bestScore; static int bestM[R][K];

int main(int argc,char**argv){
  double timelimit=argc>1?atof(argv[1]):10.0;
  const char*outpath=argc>2?argv[2]:"best.txt";
  int seed=argc>3?atoi(argv[3]):1;
  const char*initpath=argc>4?argv[4]:"";
  double T0=argc>5?atof(argv[5]):0.7, T1=argc>6?atof(argv[6]):0.05;
  rngstate=88172645463325252ULL^((unsigned long long)seed*2654435761ULL+12345ULL);
  setup();
  clock_t t0=clock();
  if(initpath[0]){FILE*f=fopen(initpath,"r");for(int r=0;r<R;r++)for(int c=0;c<K;c++)if(fscanf(f,"%d",&M[r][c])!=1){fprintf(stderr,"bad\n");return 1;}fclose(f);}
  else{for(int r=0;r<R;r++)for(int c=0;c<K;c++)M[r][c]=rnd(3);}
  fullscore();bestScore=score;memcpy(bestM,M,sizeof(M));writeout(outpath);
  fprintf(stderr,"init %d\n",score);
  long long moves=0;
  double cycleLen=timelimit/5.0; if(cycleLen<0.4)cycleLen=0.4;
  while(1){
    clock_t cs=clock(); setT(T0); long long cm=0;
    while(1){
      if((cm&127)==0){
        double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>timelimit)goto done;
        double cel=(double)(clock()-cs)/CLOCKS_PER_SEC; if(cel>cycleLen)break;
        setT(T0*pow(T1/T0,cel/cycleLen));
      }
      cm++;moves++;
      if(rnd(2)==0){
        // single cell move
        int r=rnd(R),c=rnd(K);int old=M[r][c];int nv=rnd(2);if(nv>=old)nv++;
        int n=cl_n[c];int delta=0;unsigned char*kr=key[r];
        for(int k=0;k<n;k++){int tt=cl_t[c][k];int a=kr[tt];int b=a+cl_w[c][k]*(nv-old);
          if(cnt[tt][a]==1)delta--;if(cnt[tt][b]==0)delta++;}
        int acc=(delta>=0)?1:(((-delta)<128)?(rndd()<accTab[-delta]):0);
        if(acc){M[r][c]=nv;
          for(int k=0;k<n;k++){int tt=cl_t[c][k];int a=kr[tt];int b=a+cl_w[c][k]*(nv-old);
            cnt[tt][a]--;cnt[tt][b]++;kr[tt]=b;
            cov[tt]=(unsigned char)(cov[tt]-(a!=b && cnt[tt][a]==0)+(a!=b && cnt[tt][b]==1));}
          score+=delta;}
      } else {
        // pattern insertion move: pick triple (bias to deficient), pattern (bias to missing)
        int tt=rnd(NT);
        for(int q=0;q<4 && cov[tt]>=27;q++)tt=rnd(NT);
        int p=rnd(NP); for(int q=0;q<6 && cnt[tt][p]>0;q++)p=rnd(NP);
        int i=tr[tt][0],j=tr[tt][1],l=tr[tt][2];
        int vi=p/9,vj=(p/3)%3,vl=p%3;
        int r=rnd(R);
        if(M[r][i]==vi&&M[r][j]==vj&&M[r][l]==vl)continue;
        int oi=M[r][i],oj=M[r][j],ol=M[r][l];
        M[r][i]=vi;M[r][j]=vj;M[r][l]=vl;
        int n=affn[tt];int delta=0;unsigned char*kr=key[r];
        static unsigned char nk[300];
        for(int k=0;k<n;k++){int s=aff[tt][k];int a=kr[s];int b=9*M[r][tr[s][0]]+3*M[r][tr[s][1]]+M[r][tr[s][2]];nk[k]=b;
          if(a!=b){if(cnt[s][a]==1)delta--;if(cnt[s][b]==0)delta++;}}
        int acc=(delta>=0)?1:(((-delta)<128)?(rndd()<accTab[-delta]):0);
        if(acc){
          for(int k=0;k<n;k++){int s=aff[tt][k];int a=kr[s];int b=nk[k];
            if(a!=b){cnt[s][a]--;cnt[s][b]++;kr[s]=b;
              cov[s]=(unsigned char)(cov[s]-(cnt[s][a]==0)+(cnt[s][b]==1));}}
          score+=delta;
        } else {M[r][i]=oi;M[r][j]=oj;M[r][l]=ol;}
      }
      if(score>bestScore){bestScore=score;memcpy(bestM,M,sizeof(M));writeout(outpath);}
    }
    memcpy(M,bestM,sizeof(M));fullscore();
    int np=2+rnd(8);
    for(int q=0;q<np;q++){M[rnd(R)][rnd(K)]=rnd(3);}
    fullscore();
  }
done:
  memcpy(M,bestM,sizeof(M));writeout(outpath);
  fprintf(stderr,"best=%d moves=%lld rate=%.2fM/s\n",bestScore,moves,moves/1e6/((double)(clock()-t0)/CLOCKS_PER_SEC));
  return 0;
}
