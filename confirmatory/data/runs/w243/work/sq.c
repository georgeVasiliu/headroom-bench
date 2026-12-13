#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 20
static int L[N][N];
static int tau[N][N][N];
static int cnt[N][N];
static long long score;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned long long)n);}
static int recompute(int r,int s){
  if(r>s){int t=r;r=s;s=t;}
  int pos[N];
  for(int c=0;c<N;c++) pos[L[s][c]]=c;
  for(int c=0;c<N;c++) tau[r][s][c]=pos[L[r][c]];
  int c2=0;
  for(int c=0;c<N;c++){int t=tau[r][s][c]; if(t>c&&tau[r][s][t]==c) c2++;}
  int d=c2-cnt[r][s]; cnt[r][s]=c2; return d;
}
static void fullinit(){
  for(int r=0;r<N;r++)for(int s=r+1;s<N;s++){cnt[r][s]=-1;score+=recompute(r,s);}
}
static long long total(){long long t=0;for(int r=0;r<N;r++)for(int s=r+1;s<N;s++)t+=cnt[r][s];return t;}
static int islatin(){
  for(int r=0;r<N;r++){int m[N]={0};for(int c=0;c<N;c++){if(L[r][c]<0||L[r][c]>=N)return 0;if(m[L[r][c]]++)return 0;}}
  for(int c=0;c<N;c++){int m[N]={0};for(int r=0;r<N;r++)if(m[L[r][c]]++)return 0;}
  return 1;
}
static void readL(const char*fn){
  FILE*f=fopen(fn,"r"); for(int r=0;r<N;r++)for(int c=0;c<N;c++)if(fscanf(f,"%d",&L[r][c])!=1){fprintf(stderr,"read err\n");exit(1);} fclose(f);
}
static void writeL(const char*fn){
  FILE*f=fopen(fn,"w"); for(int r=0;r<N;r++){for(int c=0;c<N;c++)fprintf(f,c?" %d":"%d",L[r][c]);fprintf(f,"\n");} fclose(f);
}
static void dihedral(){
  int idx[2][10];
  for(int e=0;e<2;e++)for(int i=0;i<10;i++)idx[e][i]=e*10+i;
  for(int e=0;e<2;e++)for(int i=0;i<10;i++)for(int f2=0;f2<2;f2++)for(int j=0;j<10;j++){
    int ni=((i+(e==0?j:-j))%10+10)%10, ne=(e+f2)%2;
    L[idx[e][i]][idx[f2][j]]=idx[ne][ni];
  }
}
int main(int argc,char**argv){
  long long best=-1;
  const char*outf = argc>1?argv[1]:"best.txt";
  long long iters = argc>2?atoll(argv[2]):20000000;
  // build dihedral
  dihedral();
  if(!islatin()){printf("not latin\n");return 1;}
  for(int r=0;r<N;r++)for(int s=0;s<N;s++)cnt[r][s]=0;
  fullinit();
  long long cur=total();
  printf("start %lld\n",cur);
  best=cur; writeL(outf);
  double T=2.0;
  for(long long it=0; it<iters; it++){
    if(it%200000==0){ T = 2.0*(1.0 - (double)it/iters) + 0.05; }
    int r=rndi(N), s=rndi(N); if(r==s) continue;
    if(r>s){int t=r;r=s;s=t;}
    // find 2-cycle
    int c=rndi(N); int t2=tau[r][s][c];
    if(t2==c||tau[r][s][t2]!=c) continue;
    int c1=c,c2=t2;
    // flip rows r,s at cols c1,c2
    int a=L[r][c1],b=L[r][c2];
    L[r][c1]=b; L[r][c2]=a;
    int d=L[s][c1]; L[s][c1]=L[s][c2]; L[s][c2]=d;
    long long delta=0;
    for(int r3=0;r3<N;r3++){
      if(r3==r||r3==s) continue;
      delta+=recompute(r,r3); delta+=recompute(s,r3);
    }
    if(delta>=0 || (rnd()%1000000) < (unsigned long long)(1000000.0*exp((double)delta/T))){
      cur+=delta;
      if(cur>best){best=cur; writeL(outf); }
    } else {
      L[r][c1]=a; L[r][c2]=b;
      int e2=L[s][c1]; L[s][c1]=L[s][c2]; L[s][c2]=e2;
      for(int r3=0;r3<N;r3++){ if(r3==r||r3==s) continue; recompute(r,r3); recompute(s,r3);}
    }
  }
  printf("best %lld final %lld\n",best,total());
  return 0;
}
