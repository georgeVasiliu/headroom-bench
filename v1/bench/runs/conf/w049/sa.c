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
static int tidx[K][K][K];
static int pt[K][105], pw[K][105], pj[K][105], pwj[K][105], pl[K][105], pwl[K][105];
static unsigned long long s[2];
static inline unsigned long long rnd(void){unsigned long long s1=s[0],s0=s[1];s[0]=s0;s1^=s1<<23;s[1]=s1^s0^(s1>>17)^(s0>>26);return s[1]+s0;}
static double cpu(void){return (double)clock()/CLOCKS_PER_SEC;}
static int fullscore(int A[R][K]){
  int tot=0;
  for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++){
    int seen[27]={0};
    for(int r=0;r<R;r++){int v=9*A[r][i]+3*A[r][j]+A[r][l]; if(!seen[v]){seen[v]=1;tot++;}}
  }
  return tot;
}
static void build(void){
  memset(cnt,0,sizeof cnt);
  for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++){
    int t=tidx[i][j][l];
    for(int r=0;r<R;r++)cnt[t][9*M[r][i]+3*M[r][j]+M[r][l]]++;
  }
}
static int readsol(const char*fn,int A[R][K]){
  FILE*f=fopen(fn,"r"); if(!f)return 0;
  for(int r=0;r<R;r++)for(int c=0;c<K;c++){ if(fscanf(f,"%d",&A[r][c])!=1){fclose(f);return 0;} }
  fclose(f);return 1;
}
static void writesol(const char*fn,int A[R][K]){
  FILE*f=fopen(fn,"w");
  for(int r=0;r<R;r++){for(int c=0;c<K;c++)fprintf(f,"%d%c",A[r][c],c==K-1?'\n':' ');}
  fclose(f);
}
int main(int argc,char**argv){
  double secs=atof(argv[1]),T0=atof(argv[2]),T1=atof(argv[3]);
  unsigned long long seed=strtoull(argv[4],0,10);
  int useinit=atoi(argv[5]);
  const char*sol=argv[6];
  s[0]=seed*0x9E3779B97F4A7C15ULL+1;s[1]=seed^0xDEADBEEFCAFEBABEULL;for(int i=0;i<20;i++)rnd();
  int t=0;
  for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++)tidx[i][j][l]=t++;
  for(int c=0;c<K;c++){int n=0;
    for(int j=0;j<K;j++)for(int l=j+1;l<K;l++){ if(j==c||l==c)continue;
      int a[3]={c,j,l};int wc,wj,wl;
      if(c<j){wc=9;wj=3;wl=1;a[0]=c;a[1]=j;a[2]=l;}
      else if(c<l){wj=9;wc=3;wl=1;a[0]=j;a[1]=c;a[2]=l;}
      else{wj=9;wl=3;wc=1;a[0]=j;a[1]=l;a[2]=c;}
      pt[c][n]=tidx[a[0]][a[1]][a[2]];pw[c][n]=wc;pj[c][n]=j;pwj[c][n]=wj;pl[c][n]=l;pwl[c][n]=wl;n++;}
  }
  int S0[R][K]; int filebest=-1;
  if(readsol(sol,S0))filebest=fullscore(S0);
  if(useinit&&filebest>=0)memcpy(M,S0,sizeof M);
  else for(int r=0;r<R;r++)for(int c=0;c<K;c++)M[r][c]=rnd()%3;
  build();
  int cur=fullscore(M),best=cur;memcpy(B,M,sizeof M);
  double start=cpu(),T=T0;long long it=0;double frac=0;
  double lastrep=0;
  while(1){
    if((it&4095)==0){double e=cpu()-start;frac=e/secs;if(frac>=1)break;T=T0*pow(T1/T0,frac);
      if(e-lastrep>5){lastrep=e;fprintf(stderr,"t=%.0f T=%.3f cur=%d best=%d\n",e,T,cur,best);
        if(best>filebest){writesol(sol,B);filebest=best;}}}
    it++;
    int r=rnd()%R,c=rnd()%K;int o=M[r][c];int v=(o+1+rnd()%2)%3;int d=v-o;
    int delta=0;int *row=M[r];
    for(int n=0;n<105;n++){
      int base=row[pj[c][n]]*pwj[c][n]+row[pl[c][n]]*pwl[c][n];
      int *ct=cnt[pt[c][n]];int w=pw[c][n];
      if(ct[base+o*w]==1)delta--;
      if(ct[base+v*w]==0)delta++;
    }
    if(delta>=0||(rnd()>>11)*(1.0/9007199254740992.0)<exp(delta/T)){
      for(int n=0;n<105;n++){
        int base=row[pj[c][n]]*pwj[c][n]+row[pl[c][n]]*pwl[c][n];
        int *ct=cnt[pt[c][n]];int w=pw[c][n];
        ct[base+o*w]--;ct[base+v*w]++;
      }
      (void)d;row[c]=v;cur+=delta;
      if(cur>best){best=cur;memcpy(B,M,sizeof M);}
    }
  }
  int chk=fullscore(B);
  printf("iters=%lld final cur=%d best=%d check=%d filebest=%d\n",it,cur,best,chk,filebest);
  if(chk>filebest)writesol(sol,B);
  char fn[64];sprintf(fn,"cand_%llu.txt",seed);writesol(fn,B);
  return 0;
}
