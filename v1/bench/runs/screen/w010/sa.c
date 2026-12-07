#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define R 31
#define K 16
#define NT 560
static int M[R][K], B[R][K];
static int cnt[NT][27];
static int tri[K][K][K];
/* per column: 105 entries: tidx, mult of c, other col1, mult1, other col2, mult2 */
static int ent[K][105][6];
static unsigned long long s[2];
static inline unsigned long long rnd(void){
  unsigned long long s1=s[0], s0=s[1]; s[0]=s0; s1^=s1<<23;
  s[1]=s1^s0^(s1>>17)^(s0>>26); return s[1]+s0; }
static inline double urnd(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }
static int fullscore(int A[R][K]){
  int tot=0; memset(cnt,0,sizeof cnt);
  for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++){
    int t=tri[i][j][l];
    for(int r=0;r<R;r++){ int v=9*A[r][i]+3*A[r][j]+A[r][l]; if(cnt[t][v]++==0) tot++; }
  }
  return tot;
}
static int readf(const char*fn,int A[R][K]){
  FILE*f=fopen(fn,"r"); if(!f) return 0;
  for(int r=0;r<R;r++)for(int c=0;c<K;c++) if(fscanf(f,"%d",&A[r][c])!=1){fclose(f);return 0;}
  fclose(f); return 1;
}
static void writef(const char*fn,int A[R][K]){
  FILE*f=fopen(fn,"w");
  for(int r=0;r<R;r++){for(int c=0;c<K;c++)fprintf(f,c?" %d":"%d",A[r][c]);fprintf(f,"\n");}
  fclose(f);
}
int main(int argc,char**argv){
  double secs=atof(argv[1]); unsigned long long seed=strtoull(argv[2],0,10);
  double T0=atof(argv[3]), T1=atof(argv[4]); int warm=atoi(argv[5]);
  const char*fn=argv[6];
  s[0]=seed*0x9E3779B97F4A7C15ULL+1; s[1]=seed^0xDEADBEEFCAFEBABEULL; for(int i=0;i<20;i++)rnd();
  int n=0;
  for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++) tri[i][j][l]=n++;
  for(int c=0;c<K;c++){ int e=0;
    for(int a=0;a<K;a++)for(int b=a+1;b<K;b++){ if(a==c||b==c)continue;
      int x[3]={a,b,c};
      for(int p=0;p<3;p++)for(int q=p+1;q<3;q++) if(x[p]>x[q]){int t=x[p];x[p]=x[q];x[q]=t;}
      int mu[3]={9,3,1};
      ent[c][e][0]=tri[x[0]][x[1]][x[2]];
      int k=1;
      for(int p=0;p<3;p++) if(x[p]==c) ent[c][e][1]=mu[p];
      for(int p=0;p<3;p++) if(x[p]!=c){ ent[c][e][2*k]=x[p]; ent[c][e][2*k+1]=mu[p]; k++; }
      e++; }
  }
  int prev=-1, P[R][K];
  int havep=readf(fn,P); if(havep) prev=fullscore(P);
  if(warm&&havep) memcpy(M,P,sizeof M);
  else for(int r=0;r<R;r++)for(int c=0;c<K;c++) M[r][c]=rnd()%3;
  int cur=fullscore(M), best=cur; memcpy(B,M,sizeof M);
  clock_t st=clock(); double T=T0; long long it=0;
  int base[105];
  for(;;){
    if((it&4095)==0){
      double el=(double)(clock()-st)/CLOCKS_PER_SEC; if(el>=secs)break;
      T=T0*pow(T1/T0,el/secs);
    }
    it++;
    int r=rnd()%R, c=rnd()%K; int a=M[r][c]; int b=(a+1+rnd()%2)%3;
    int d=0; int *row=M[r];
    for(int e=0;e<105;e++){ int*E=ent[c][e];
      int bs=row[E[2]]*E[3]+row[E[4]]*E[5]; base[e]=bs;
      int *ct=cnt[E[0]];
      if(ct[bs+a*E[1]]==1) d--;
      if(ct[bs+b*E[1]]==0) d++;
    }
    if(d>=0 || urnd()<exp(d/T)){
      for(int e=0;e<105;e++){ int*E=ent[c][e]; int*ct=cnt[E[0]];
        ct[base[e]+a*E[1]]--; ct[base[e]+b*E[1]]++; }
      row[c]=b; cur+=d;
      if(cur>best){best=cur; memcpy(B,M,sizeof M);}
    }
  }
  int chk=fullscore(B);
  printf("iters %lld final %d best %d chk %d prev %d\n",it,cur,best,chk,prev);
  if(chk>prev){ writef(fn,B); printf("WROTE %d\n",chk);}
  return 0;
}
